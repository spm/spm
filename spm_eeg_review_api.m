function varargout = spm_eeg_review_api(action, varargin)
% Scripting interface of the M/EEG review tool (spm_eeg_review)
% FORMAT spm_eeg_review_api('open', D [, flag])
%   Open the reviewer on meeg object D (flag as in spm_eeg_review).
% FORMAT D = spm_eeg_review_api('data')
%   The meeg object with the edits made so far, without the reviewer's
%   own state. Nothing is saved to disk.
% FORMAT s = spm_eeg_review_api('state')
%   What the reviewer shows, as a structure with fields:
%     tab         - 'eeg','meg','megplanar','megcomb','other','info' or
%                   'source'
%     display     - 'standard' or 'scalp'
%     window      - time window of the standard display [start end] (s)
%     trials      - trials shown (epoched data)
%     badchannels - indices of the bad channels
%     badtrials   - indices of the bad trials
%     modified    - true if there are unsaved changes
% FORMAT spm_eeg_review_api('tab', name)
%   Show a tab: 'eeg','meg','megplanar','megcomb','other','info' or
%   'source'.
% FORMAT spm_eeg_review_api('display', type)
%   Use the 'standard' or the 'scalp' display of a channel tab.
% FORMAT spm_eeg_review_api('window', [t1 t2])
%   Show the time window from t1 to t2 (s), in the standard display.
% FORMAT spm_eeg_review_api('goto', t)
%   Centre the time window on time t (s), keeping its width.
% FORMAT spm_eeg_review_api('trial', i)
%   Show trial i (epoched data).
% FORMAT spm_eeg_review_api('showevent', i)
%   Show event i in a channel tab: the last channel tab shown, or the
%   first one with channels. For continuous data the window is centred on
%   the event; for epoched data trial i is shown.
% FORMAT spm_eeg_review_api('badchannels', ind, status)
%   Mark channels ind as bad (status 1) or good (status 0).
% FORMAT spm_eeg_review_api('badtrials', ind, status)
%   Mark trials ind as bad (status 1) or good (status 0).
% FORMAT spm_eeg_review_api('addevent', t, type, value [, duration])
%   Add an event at time t (s) (continuous data).
% FORMAT spm_eeg_review_api('badsegment', [t1 t2] [, channels])
%   Mark the data from t1 to t2 (s) as bad, as an 'artefact_review'
%   event, for all channels or for the channels given (any selection
%   that meeg/selectchannels accepts, e.g. 'MEG' or {'EEG001','EEG002'}).
%   SPM functions read such events through meeg/badsamples.
% FORMAT spm_eeg_review_api('filter', [hp lp notch])
%   Filter the standard display (not the file): high-pass, low-pass and
%   notch frequencies in Hz, NaN for none.
% FORMAT spm_eeg_review_api('montage', name)
%   Montage of the standard display (not the file): 'none' (as recorded)
%   or 'average' (average reference of the good channels of the tab).
% FORMAT files = spm_eeg_review_api('exportbids', base)
%   Write the events (continuous data) to <base>_events.tsv and the
%   channels, with their status, to <base>_channels.tsv, as in BIDS.
%   files is a cell array of the files written.
% FORMAT spm_eeg_review_api('importbids', file)
%   Read a BIDS _events.tsv file (replaces the events of continuous data)
%   or _channels.tsv file (sets the bad channels from its status column).
%   Channels are matched by name.
% FORMAT spm_eeg_review_api('save')
%   Save the edits to disk, as the SAVE button does.
%
% The reviewer must be open in the SPM Graphics window for every action
% but 'open'. Each action updates the display as the matching button or
% menu would, so the window always shows the result.
%__________________________________________________________________________

% Copyright (C) 2026 Department of Imaging Neuroscience


switch lower(action)

    case 'open'
        spm_eeg_review(varargin{:});

    case 'data'
        D = reviewData;
        varargout{1} = rmfield(D, 'PSD');

    case 'state'
        varargout{1} = getState(reviewData);

    case 'tab'
        selectTab(varargin{1});

    case 'display'
        D = reviewData;
        assertChannelTab(D);
        type = validatestring(varargin{1}, {'standard','scalp'});
        spm_eeg_review_callbacks('visu','main',type);

    case 'window'
        setWindow(reviewData, varargin{1});

    case 'goto'
        D = reviewData;
        w = getState(D).window;
        setWindow(D, varargin{1} + [-1 1]*diff(w)/2);

    case 'trial'
        D = reviewData;
        if ~strcmp(D.PSD.type, 'epoched')
            error('Continuous data have no trials to choose from.');
        end
        l = D.PSD.handles.BUTTONS.list1;
        set(l, 'Value', varargin{1});
        set(D.PSD.handles.hfig, 'CurrentObject', l);
        spm_eeg_review_callbacks('select','switch');

    case 'showevent'
        D = reviewData;
        i = varargin{1};
        selectTab(channelTab(D));
        if strcmp(D.PSD.type, 'continuous')
            ev = events(D, 1);
            if iscell(ev), ev = ev{1}; end
            D = reviewData;
            if D.PSD.VIZU.type ~= 1
                spm_eeg_review_callbacks('visu','main','standard');
                D = reviewData;
            end
            w = getState(D).window;
            setWindow(D, ev(i).time + [-1 1]*diff(w)/2);
        else
            spm_eeg_review_api('trial', i);
        end

    case 'badchannels'
        D = reviewData;
        D = badchannels(D, varargin{1}, varargin{2});
        set(D.PSD.handles.hfig, 'userdata', D);
        redraw(D);

    case 'badtrials'
        D = reviewData;
        if ~strcmp(D.type, 'single')
            error('Only single-trial data have bad trials.');
        end
        spm_eeg_review_callbacks('select','bad',varargin{1},varargin{2});

    case 'addevent'
        D = reviewData;
        ev = struct('type', varargin{2}, 'value', varargin{3},...
            'time', varargin{1}, 'duration', 0, 'offset', 0);
        if numel(varargin) > 3, ev.duration = varargin{4}; end
        addEvents(D, ev);

    case 'badsegment'
        D = reviewData;
        t = sort(varargin{1});
        chans = 'all';
        if numel(varargin) > 1, chans = varargin{2}; end
        if iscell(chans)
            % one event per channel, as meeg/badsamples reads one name
            ev = cellfun(@(c) struct('type', 'artefact_review',...
                'value', c, 'time', t(1), 'duration', diff(t),...
                'offset', 0), chans);
        else
            ev = struct('type', 'artefact_review', 'value', chans,...
                'time', t(1), 'duration', diff(t), 'offset', 0);
        end
        addEvents(D, ev);

    case 'filter'
        D = reviewData;
        assertStandard(D);
        f = varargin{1};
        f(end+1:3) = NaN;
        spm_eeg_review_callbacks('visu','displayFilter',f);

    case 'montage'
        D = reviewData;
        assertStandard(D);
        m = validatestring(varargin{1}, {'none','average'});
        spm_eeg_review_callbacks('visu','displayMontage',m);

    case 'exportbids'
        varargout{1} = exportBIDS(reviewData, varargin{1});

    case 'importbids'
        importBIDS(reviewData, varargin{1});

    case 'save'
        reviewData;
        spm_eeg_review_callbacks('file','save');

    otherwise
        error('Unknown action "%s".', action);
end


%==========================================================================
% function D = reviewData
%==========================================================================
function D = reviewData
% The meeg object (with the reviewer's state) of the open reviewer
hf = spm_figure('FindWin', 'Graphics');
D  = [];
if ~isempty(hf), D = get(hf, 'userdata'); end
if ~isa(D, 'meeg') || ~isfield(D, 'PSD')
    error('spm_eeg_review_api:notOpen',...
        'The M/EEG review tool is not open.');
end


%==========================================================================
% function s = getState(D)
%==========================================================================
function s = getState(D)
% Summary of what the reviewer shows
s.tab = D.PSD.VIZU.modality;
if D.PSD.VIZU.type == 1
    s.display = 'standard';
else
    s.display = 'scalp';
end
if strcmp(s.display, 'standard') && isfield(D.PSD.handles, 'axes') && ...
        isscalar(D.PSD.handles.axes) && isgraphics(D.PSD.handles.axes)
    xl = get(D.PSD.handles.axes, 'XLim');
else
    xl = D.PSD.VIZU.xlim;
end
s.window = (xl - 1)./D.fsample + D.timeonset;
if strcmp(D.PSD.type, 'epoched')
    s.trials = D.PSD.trials.current;
else
    s.trials = 1;
end
s.badchannels = badchannels(D);
s.badtrials   = badtrials(D);
d0 = history(D.PSD.D0, 1, 2, 3);
d1 = history(rmfield(D, 'PSD'), 1, 2, 3);
s.modified = ~isequaln(d0, d1);


%==========================================================================
% function selectTab(name)
%==========================================================================
function selectTab(name)
% Show a main tab, as clicking it would
names  = {'eeg','meg','megplanar','megcomb','other','info','source'};
labels = {'EEG','MEG','MPLANAR','MCOMB','OTHER','info','source'};
name = validatestring(name, names);
hf = spm_figure('FindWin', 'Graphics');
h  = findobj(hf, 'Style', 'pushbutton',...
    'String', labels{strcmp(names, name)});
if isempty(h)
    error('The reviewer has no %s tab.', name);
end
cb = get(h(1), 'Callback');
cb(h(1), []);


%==========================================================================
% function tab = channelTab(D)
%==========================================================================
function tab = channelTab(D)
% The channel tab to go back to: the last one shown, or the first one
% with channels
names  = {'eeg','meg','megplanar','megcomb','other'};
fields = {'EEG','MEG','MEGPLANAR','MEGCOMB','other'};
tab = '';
if isfield(D.PSD, 'lastChannelTab'), tab = D.PSD.lastChannelTab; end
if ~ismember(tab, names)
    has = cellfun(@(f) ~isempty(D.PSD.(f).I), fields);
    tab = names{find(has, 1)};
end


%==========================================================================
% function assertChannelTab(D)
%==========================================================================
function assertChannelTab(D)
if ~ismember(D.PSD.VIZU.modality, {'eeg','meg','megplanar','megcomb',...
    'other'})
    error('This action needs a channel tab (EEG, MEG, ...).');
end


%==========================================================================
% function assertStandard(D)
%==========================================================================
function assertStandard(D)
assertChannelTab(D);
if D.PSD.VIZU.type ~= 1
    error('This action needs the standard display.');
end


%==========================================================================
% function setWindow(D, t)
%==========================================================================
function setWindow(D, t)
% Show the time window t (s) in the standard display
assertStandard(D);
xl = round((t - D.timeonset).*D.fsample) + 1;
xl = spm_eeg_review_callbacks('visu','checkXlim',xl);
D  = get(D.PSD.handles.hfig, 'userdata');
D.PSD.VIZU.xlim = xl;
spm_eeg_review_callbacks('visu','update',D,4);


%==========================================================================
% function addEvents(D, ev)
%==========================================================================
function addEvents(D, ev)
% Add events to continuous data and draw them
if ~strcmp(D.type, 'continuous')
    error('Events can only be added to continuous data.');
end
Events = events(D, 1);
if iscell(Events), Events = Events{1}; end
if isempty(Events)
    Events = ev;
else
    for i = 1:numel(ev)
        Events(end+1).type = ev(i).type; %#ok<AGROW>
        Events(end).value    = ev(i).value;
        Events(end).time     = ev(i).time;
        Events(end).duration = ev(i).duration;
        Events(end).offset   = ev(i).offset;
    end
end
D = events(D, 1, Events);
set(D.PSD.handles.hfig, 'userdata', D);
if ismember(D.PSD.VIZU.modality, {'eeg','meg','megplanar','megcomb',...
    'other'}) ...
        && D.PSD.VIZU.type == 1
    spm_eeg_review_callbacks('visu','update',D,2);
else
    spm_eeg_review_callbacks('visu','update',D);
end


%==========================================================================
% function redraw(D)
%==========================================================================
function redraw(D)
% Redraw the current tab, e.g. after a change of channel status
switch D.PSD.VIZU.modality
    case {'eeg','meg','megplanar','megcomb','other','source'}
        spm_eeg_review_callbacks('visu','main',D.PSD.VIZU.modality);
    case 'info'
        spm_eeg_review_callbacks('visu','main','info',D.PSD.VIZU.info);
end


%==========================================================================
% function files = exportBIDS(D, base)
%==========================================================================
function files = exportBIDS(D, base)
% Events and channels as BIDS tsv files
base  = regexprep(base, '(_events|_channels)?(\.tsv)?$', '');
files = {};
if strcmp(D.type, 'continuous')
    ev = events(D, 1);
    if iscell(ev), ev = ev{1}; end
    if isempty(ev)
        ev = struct('type', {}, 'value', {}, 'time', {}, 'duration', {});
    end
    [~, k] = sort([ev.time]);
    ev  = ev(k);
    dur = {ev.duration};
    dur(cellfun(@isempty, dur)) = {0};
    t.onset      = [ev.time]';
    t.duration   = [dur{:}]';
    t.trial_type = cellfun(@valueText, {ev.type}', 'UniformOutput', false);
    t.value      = cellfun(@valueText, {ev.value}', 'UniformOutput', false);
    files{end+1} = [base '_events.tsv'];
    spm_save(files{end}, t);
end
types = {                            % SPM channel type -> BIDS type
    'MEGMAG'    'MEGMAG'
    'MEGPLANAR' 'MEGGRAD'
    'MEGGRAD'   'MEGGRAD'
    'MEG'       'MEG'
    'REF'       'MEGREF'
    'MEGCOMB'   'MISC'
    'EEG'       'EEG'
    'EOG'       'EOG'
    'ECG'       'ECG'
    'EMG'       'EMG'
    'LFP'       'SEEG'
    };
c.name   = reshape(chanlabels(D), [], 1);
c.type   = repmat({'MISC'}, D.nchannels, 1);
[i, j]   = spm_match_str(chantype(D), types(:,1));
c.type(i)= types(j, 2);
c.units  = reshape(units(D), [], 1);
c.status = repmat({'good'}, D.nchannels, 1);
c.status(badchannels(D)) = {'bad'};
files{end+1} = [base '_channels.tsv'];
spm_save(files{end}, c);

function str = valueText(v)
% Event type or value as text
if ischar(v)
    str = v;
elseif isempty(v)
    str = 'n/a';
else
    str = num2str(v);
end


%==========================================================================
% function importBIDS(D, file)
%==========================================================================
function importBIDS(D, file)
% Events or channel status from a BIDS tsv file
t = spm_load(file);
if endsWith(file, '_channels.tsv')
    [i, j] = spm_match_str(chanlabels(D), t.name);
    D = badchannels(D, i, strcmp(t.status(j), 'bad'));
    set(D.PSD.handles.hfig, 'userdata', D);
    redraw(D);
elseif endsWith(file, '_events.tsv')
    if ~strcmp(D.type, 'continuous')
        error('Events can only be read into continuous data.');
    end
    n = numel(t.onset);
    if isfield(t, 'trial_type')
        typ = cellOf(t.trial_type, n);
    else
        typ = repmat({'BIDS'}, n, 1);
    end
    if isfield(t, 'value')
        val = cellOf(t.value, n);
    else
        val = typ;
        typ = repmat({'BIDS'}, n, 1);
    end
    dur = zeros(n, 1);
    if isfield(t, 'duration'), dur = t.duration(:); end
    dur(isnan(dur)) = 0;
    ev = struct('type', typ, 'value', val, 'time', num2cell(t.onset(:)),...
        'duration', num2cell(dur), 'offset', 0);
    D = events(D, 1, ev(:)');
    set(D.PSD.handles.hfig, 'userdata', D);
    redraw(D);
else
    error('Not a BIDS _events.tsv or _channels.tsv file: %s', file);
end

function c = cellOf(x, n)
% A column read by spm_load as a cell array (n/a becomes empty)
if isnumeric(x)
    c = num2cell(x(:));
    c(cellfun(@(v) isnan(v), c)) = {[]};
else
    c = cellstr(x(:));
    c(strcmp(c, 'n/a')) = {[]};
end
c = reshape(c, n, 1);

