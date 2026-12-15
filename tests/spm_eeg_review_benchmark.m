function T = spm_eeg_review_benchmark(fname, varargin)
% Time the main actions of the M/EEG reviewing tool (spm_eeg_review)
% FORMAT T = spm_eeg_review_benchmark(fname, 'name', value, ...)
% fname      - M/EEG file to review (it is never modified)
%              [default: a synthetic continuous file is created]
% Options:
% 'nrep'     - number of repetitions of each action [default: 5]
% 'flag'     - channel tab to use (1: EEG, 2: MEG, 3: MPLANAR, 4: MCOMB,
%              5: OTHER) [default: the first tab with channels]
% 'nchan'    - number of channels of the synthetic file [default: 306]
% 'duration' - duration of the synthetic file, in s [default: 300]
% 'fsample'  - sampling frequency of the synthetic file [default: 1000]
% 'nevents'  - number of events in the synthetic file [default: 500]
%
% T          - table with one row per action: median and minimum time,
%              in seconds, over the repetitions
%__________________________________________________________________________
%
% This is not a unit test. Run it by hand before and after a change to the
% reviewer, on the same file and the same machine, and compare the tables:
%   T0 = spm_eeg_review_benchmark('spmeeg_run_01.mat');
%   % ... change the code ...
%   T1 = spm_eeg_review_benchmark('spmeeg_run_01.mat');
%   [T0.action, num2cell(T0.median_s ./ T1.median_s)]   % speed-up
%
% Each action is timed until the display is drawn (drawnow). Actions that
% don't apply to the file (events, trials, source reconstructions) are
% skipped, so tables from different files can have different rows.
%__________________________________________________________________________

% Copyright (C) 2026 Department of Imaging Neuroscience


%-Options
%--------------------------------------------------------------------------
o = struct('nrep', 5, 'flag', [], 'nchan', 306, 'duration', 300,...
    'fsample', 1000, 'nevents', 500);
for i = 1:2:numel(varargin), o.(varargin{i}) = varargin{i+1}; end

spm('defaults','eeg');

%-Data: the file given, or a synthetic one deleted at the end
%--------------------------------------------------------------------------
if nargin < 1 || isempty(fname)
    tmp = tempname;
    mkdir(tmp);
    cleanup = onCleanup(@() rmdir(tmp,'s'));
    fname = make_synthetic(tmp, o);
end
D = spm_eeg_load(fname);

%-Default tab: the first one, in the reviewer's order, with channels
if isempty(o.flag)
    types  = {'EEG','MEG','MEGPLANAR','MEGCOMB'};
    o.flag = 5;
    for i = 1:numel(types)
        if ~isempty(indchantype(D, types{i})), o.flag = i; break; end
    end
end
fprintf('%s: %s, %d channels, %d samples, %d trials\n', fname, D.type,...
    D.nchannels, D.nsamples, D.ntrials);

tabs  = {'eeg','meg','megplanar','megcomb','other'};
names = {};                          % action names...
times = {};                          % ... and their times (s)
nrep  = o.nrep;

%-Opening the reviewer
%--------------------------------------------------------------------------
add('open reviewer (info tab)',     @() spm_eeg_review(D));
add('open reviewer on channel tab', @() spm_eeg_review(D, o.flag));

%-Standard display (stacked traces)
%--------------------------------------------------------------------------
spm_eeg_review(D, o.flag);
hf = spm_figure('FindWin','Graphics');
add('page forward',  @() spm_eeg_review_callbacks('visu','goOne',1));
add('page backward', @() spm_eeg_review_callbacks('visu','goOne',-1));
add('increase intensity',...
    @() spm_eeg_review_callbacks('visu','iten_sc',2));
add('widen window x2', @() widen(hf));
if strcmp(D.type, 'continuous')
    add('jump with slider', @() jump(hf));
    if ~isempty(events(D,1))
        add('go to next event',...
            @() spm_eeg_review_callbacks('select','goto',0));
    end
end
add('switch to info tab and back', @() switch_tabs(tabs{o.flag}));

%-Epoched data: trials and scalp display
%--------------------------------------------------------------------------
if ~strcmp(D.type, 'continuous') && D.ntrials > 1
    spm_eeg_review(D, o.flag);
    add('switch trial', @() switch_trial(hf, D.ntrials));
    add('switch to scalp display', @() scalp(hf));
end

%-Info tab: tables
%--------------------------------------------------------------------------
spm_eeg_review(D, 6);
add('channels table',...
    @() spm_eeg_review_callbacks('visu','main','info',1));
add('trials/events table',...
    @() spm_eeg_review_callbacks('visu','main','info',2));

%-Source tab
%--------------------------------------------------------------------------
if isfield(D, 'inv') && ~isempty(D.inv)
    add('open source tab', @() spm_eeg_review(D, 7));
end

%-Results
%--------------------------------------------------------------------------
close(hf);
T = table(names(:), cellfun(@median, times(:)), cellfun(@min, times(:)),...
    'VariableNames', {'action','median_s','min_s'});
disp(T);

%==========================================================================
    function add(name, fun)
        % Time an action nrep times, and print and store the result
        t = time_action(fun, nrep);
        names{end+1} = name;
        times{end+1} = t;
        fprintf('%-32s %8.3f s\n', name, median(t));
    end
end


%==========================================================================
% function t = time_action(fun, n)
%==========================================================================
function t = time_action(fun, n)
% Run fun n times and return the time of each run, display included
t = zeros(1, n);
for i = 1:n
    tic;
    fun();
    drawnow;
    t(i) = toc;
end
end


%==========================================================================
% Actions that need more than one call
%==========================================================================
function widen(hf)
% Double the time window, or halve it once it can't grow any more
R  = get(hf, 'UserData');
x  = get(R.PSD.handles.axes(1), 'XLim');
vb = R.PSD.handles.BUTTONS.vb3;      % 'increase width' button
if diff(x) >= R.nsamples - 1 || strcmp(get(vb,'Enable'), 'off')
    spm_eeg_review_callbacks('visu','time_w',0.5);
else
    spm_eeg_review_callbacks('visu','time_w',2);
end
end

function jump(hf)
% Move the time slider to a random position
R = get(hf, 'UserData');
s = R.PSD.handles.BUTTONS.slider_step;
v = get(s,'Min') + rand * (get(s,'Max') - get(s,'Min'));
set(s, 'Value', v);
cb = get(s, 'Callback');
cb(s, []);
end

function switch_tabs(tab)
% Go to the info tab and back to a channel tab
spm_eeg_review_callbacks('visu','main','info');
spm_eeg_review_callbacks('visu','main',tab);
end

function switch_trial(hf, n)
% Select a random trial in the list of trials
R = get(hf, 'UserData');
l = R.PSD.handles.BUTTONS.list1;
set(l, 'Value', randi(n));
set(hf, 'CurrentObject', l);
spm_eeg_review_callbacks('select','switch');
end

function scalp(~)
% Switch to the scalp display and back to the standard display
spm_eeg_review_callbacks('visu','main','scalp');
spm_eeg_review_callbacks('visu','main','standard');
end


%==========================================================================
% function f = make_synthetic(d, o)
%==========================================================================
function f = make_synthetic(d, o)
% Create a continuous MEG file of the size given in o, in folder d
% Data are written in blocks of 10 s to keep memory use low.
ns = round(o.duration * o.fsample);
nc = o.nchan;
D  = meeg(nc, ns, 1);
D  = fsample(D, o.fsample);
D  = path(D, d);
D  = fname(D, 'bench.mat');
lab = arrayfun(@(i) sprintf('MEG%04d',i), 1:nc, 'UniformOutput', false);
D  = chanlabels(D, 1:nc, lab);
D  = chantype(D, 1:nc, 'MEGMAG');
D  = type(D, 'continuous');
D  = blank(D);

%-Noise plus a 10 Hz rhythm
blk = 10 * o.fsample;
for i = 1:blk:ns
    j = i:min(i+blk-1, ns);
    D(:, j, 1) = randn(nc, numel(j)) + sin(2*pi*10*j/o.fsample);
end

%-Events at random times, with values 1 to 4
t  = sort(rand(1, o.nevents)) * o.duration;
ev = struct('type', 'trig', 'value', num2cell(randi(4, 1, o.nevents)),...
    'time', num2cell(t), 'duration', 0, 'offset', 0);
D  = events(D, 1, ev);
save(D);
f  = fullfile(D);
end
