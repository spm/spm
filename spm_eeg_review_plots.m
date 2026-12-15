function hf = spm_eeg_review_plots(type, chan)
% Extra plots of the data shown by the M/EEG review tool, in new windows
% FORMAT hf = spm_eeg_review_plots(type [, chan])
% type - 'spectrum' : power spectrum of the data shown, one line per
%                     channel of the current tab
%        'butterfly': the data shown, all channels of the tab overlaid
%        'summary'  : variance, range or kurtosis of each trial and
%                     channel of the tab (single-trial data)
%        'erpimage' : one channel, all trials as an image (single-trial
%                     data)
% chan - position of the channel in the current tab ('erpimage' only)
%
% hf   - handle of the new window
%
% The data shown are those of the time window and trial of the standard
% display (the whole trial in the scalp display).
%
% Clicking a channel's line or bar toggles its bad status in the
% reviewer; clicking a trial's bar or row does the same for the trial.
% Bad channels and trials are drawn dotted, grey or crossed.
%
% These windows are opened from the right-click menu of the channels.
%__________________________________________________________________________

% Copyright (C) 2026 Department of Imaging Neuroscience


D    = reviewData;
VIZU = tabVIZU(D);
I    = VIZU.visuSensors(:)';
lab  = chanlabels(D, I);

switch type

    %-Power spectrum
    %----------------------------------------------------------------------
    case 'spectrum'
        [y, ~, ttl] = shownData(D, I);
        [f, P] = spectrum(y, D.fsample);
        hf = newWindow(['Power spectrum: ', ttl]);
        ax = axes('Parent', hf, 'NextPlot', 'add', 'YScale', 'log',...
            'XGrid', 'on', 'YGrid', 'on');
        h  = plot(ax, f, P);
        xlabel(ax, 'Frequency (Hz)');
        ylabel(ax, 'Power');
        xlim(ax, [f(min(2,end)) f(end)]);
        channelLines(h, D, I, lab);

    %-Butterfly plot
    %----------------------------------------------------------------------
    case 'butterfly'
        [y, t, ttl] = shownData(D, I);
        hf = newWindow(['Butterfly plot: ', ttl]);
        ax = axes('Parent', hf, 'NextPlot', 'add',...
            'XGrid', 'on', 'YGrid', 'on');
        h  = plot(ax, t, y');
        xlabel(ax, 'Time (s)');
        ylabel(ax, char(units(D, I(1))));
        axis(ax, 'tight');
        channelLines(h, D, I, lab);

    %-Trial x channel summary
    %----------------------------------------------------------------------
    case 'summary'
        assertSingle(D);
        y  = D(I, :, :);
        S  = struct(...
            'variance', permute(var(y, 0, 2), [3 1 2]),...
            'range',    permute(max(y, [], 2) - min(y, [], 2), [3 1 2]),...
            'kurtosis', permute(kurt(y), [3 1 2]));
        hf = newWindow(['Trial summary: ', upper(D.PSD.VIZU.modality)]);
        ud.S    = S;
        ud.I    = I;
        ud.lab  = lab;
        ud.ax   = [axes('Parent', hf, 'Position', [0.1 0.35 0.6 0.55]),...
            axes('Parent', hf, 'Position', [0.1 0.08 0.6 0.17]),...
            axes('Parent', hf, 'Position', [0.75 0.35 0.2 0.55])];
        ud.menu = uicontrol(hf, 'Style', 'popupmenu',...
            'String', fieldnames(S), 'Units', 'normalized',...
            'Position', [0.75 0.15 0.2 0.05], 'Tag', 'summaryMeasure',...
            'Callback', @(h,~) drawSummary(ancestor(h,'figure')));
        set(hf, 'UserData', ud);
        drawSummary(hf);

    %-ERP image
    %----------------------------------------------------------------------
    case 'erpimage'
        assertSingle(D);
        y  = permute(D(I(chan), :, :), [3 2 1]);
        t  = time(D);
        hf = newWindow(['ERP image: ', lab{chan}]);
        ax = axes('Parent', hf, 'YDir', 'reverse');
        imagesc(ax, t, 1:D.ntrials, y, 'Tag', 'erpImage',...
            'ButtonDownFcn', @clickTrial);
        xlabel(ax, 'Time (s)');
        ylabel(ax, 'Trial');
        colorbar(ax);
        set(hf, 'UserData', struct('ax', ax, 'tmax', t(end)));
        markBadTrials(hf);

    otherwise
        error('Unknown plot "%s".', type);
end


%==========================================================================
% Data
%==========================================================================
function D = reviewData
D = get(spm_figure('FindWin', 'Graphics'), 'userdata');
if ~isa(D, 'meeg') || ~isfield(D, 'PSD')
    error('spm_eeg_review_plots:notOpen',...
        'The M/EEG review tool is not open.');
end

function VIZU = tabVIZU(D)
m = D.PSD.VIZU.modality;
if ~ismember(m, {'eeg','meg','megplanar','megcomb','other'})
    error('These plots need a channel tab.');
end
if strcmp(m, 'other'), f = 'other'; else, f = upper(m); end
VIZU = D.PSD.(f).VIZU;

function [y, t, ttl] = shownData(D, I)
% Data of channels I in the time window and trial shown
if D.PSD.VIZU.type == 1 && isscalar(D.PSD.handles.axes) && ...
        isgraphics(D.PSD.handles.axes)
    xl = round(get(D.PSD.handles.axes, 'XLim'));
else
    xl = [1 D.nsamples];
end
xl = [max(xl(1), 1) min(xl(2), D.nsamples)];
s  = xl(1):xl(2);
tr = 1;
if strcmp(D.PSD.type, 'epoched'), tr = D.PSD.trials.current(1); end
y  = D(I, s, tr);
y(isnan(y)) = 0;
t  = (s - 1)./D.fsample + D.timeonset;
ttl = sprintf('%s, %.3g to %.3g s', upper(D.PSD.VIZU.modality),...
    t(1), t(end));
if strcmp(D.PSD.type, 'epoched')
    ttl = sprintf('%s, trial %d', ttl, tr);
end

function [f, P] = spectrum(y, fs)
% Power spectrum of each row of y (Hann window, mean removed)
n = size(y, 2);
w = 0.5 - 0.5*cos(2*pi*(0:n-1)/max(n-1,1));
Y = fft((y - mean(y, 2)).*w, [], 2);
k = 1:floor(n/2)+1;
P = abs(Y(:, k)').^2 ./ (fs*sum(w.^2));
P(2:end-1, :) = 2*P(2:end-1, :);
f = (k - 1)'*fs/n;

function k = kurt(y)
% Kurtosis along the second dimension (no toolbox needed)
y  = y - mean(y, 2);
k  = mean(y.^4, 2)./max(mean(y.^2, 2).^2, eps);

function assertSingle(D)
if ~strcmp(D.type, 'single')
    error('This plot needs single-trial data.');
end


%==========================================================================
% Windows and clicks
%==========================================================================
function hf = newWindow(name)
hf = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w',...
    'Tag', 'spm_eeg_review_plot');

function channelLines(h, D, I, lab)
% Lines of channels: clicking one toggles the channel's bad status
set(h, {'UserData'}, num2cell(I(:)), {'DisplayName'}, lab(:),...
    'ButtonDownFcn', @(l,~) clickChannel(l));
bad = ismember(I, badchannels(D));
set(h(bad), 'LineStyle', ':');
ax = ancestor(h(1), 'axes');
title(ax, 'Click a channel to mark it bad or good', 'FontWeight', 'normal');

function clickChannel(l)
% Toggle the bad status of the clicked channel, in the reviewer and here
D = reviewData;
c = get(l, 'UserData');
bad = ~ismember(c, badchannels(D));
spm_eeg_review_api('badchannels', c, bad);
if bad, set(l, 'LineStyle', ':'); else, set(l, 'LineStyle', '-'); end
title(ancestor(l, 'axes'), sprintf('%s marked %s',...
    char(chanlabels(D, c)), badWord(bad)), 'FontWeight', 'normal');

function clickTrial(h, evt)
% Toggle the bad status of the trial clicked in the ERP image
ax = ancestor(h, 'axes');
tr = round(evt.IntersectionPoint(2));
D  = reviewData;
if tr < 1 || tr > D.ntrials, return; end
bad = ~ismember(tr, badtrials(D));
spm_eeg_review_api('badtrials', tr, bad);
markBadTrials(ancestor(h, 'figure'));
title(ax, sprintf('Trial %d marked %s', tr, badWord(bad)),...
    'FontWeight', 'normal');

function markBadTrials(hf)
% Crosses at the right of the ERP image for bad trials
ud = get(hf, 'UserData');
delete(findobj(ud.ax, 'Tag', 'badTrialMark'));
b  = badtrials(reviewData);
hold(ud.ax, 'on');
plot(ud.ax, repmat(ud.tmax, size(b)), b, 'kx', 'MarkerSize', 10,...
    'LineWidth', 2, 'Tag', 'badTrialMark', 'HitTest', 'off');
hold(ud.ax, 'off');

function drawSummary(hf)
% Image of the measure chosen, its maximum per channel (bottom) and per
% trial (right). Clicking a bar toggles the channel or trial.
ud = get(hf, 'UserData');
names = fieldnames(ud.S);
m  = names{get(ud.menu, 'Value')};
S  = ud.S.(m);
D  = reviewData;
imagesc(ud.ax(1), S, 'HitTest', 'off');
set(ud.ax(1), 'XTick', [], 'YDir', 'reverse');
ylabel(ud.ax(1), 'Trial');
title(ud.ax(1), sprintf('%s (click a bar to mark bad or good)', m),...
    'FontWeight', 'normal');
hc = bar(ud.ax(2), max(S, [], 1), 'FaceColor', 'flat', 'Tag',...
    'channelBars',...
    'ButtonDownFcn', @(h,evt) clickBar(h, evt, 'channel'));
xlim(ud.ax(2), [0.5 numel(ud.I)+0.5]);
xlabel(ud.ax(2), 'Channel');
ht = barh(ud.ax(3), max(S, [], 2), 'FaceColor', 'flat', 'Tag',...
    'trialBars',...
    'ButtonDownFcn', @(h,evt) clickBar(h, evt, 'trial'));
set(ud.ax(3), 'YDir', 'reverse');
ylim(ud.ax(3), [0.5 size(S,1)+0.5]);
colourBars(hc, ismember(ud.I, badchannels(D)));
colourBars(ht, ismember(1:size(S,1), badtrials(D)));

function clickBar(h, evt, what)
% Toggle the channel or trial of the bar clicked
hf = ancestor(h, 'figure');
ud = get(hf, 'UserData');
p  = evt.IntersectionPoint;
D  = reviewData;
if strcmp(what, 'channel')
    i = round(p(1));
    if i < 1 || i > numel(ud.I), return; end
    bad = ~ismember(ud.I(i), badchannels(D));
    spm_eeg_review_api('badchannels', ud.I(i), bad);
    name = ud.lab{i};
else
    i = round(p(2));
    if i < 1 || i > D.ntrials, return; end
    bad = ~ismember(i, badtrials(D));
    spm_eeg_review_api('badtrials', i, bad);
    name = sprintf('Trial %d', i);
end
drawSummary(hf);
title(ud.ax(1), sprintf('%s marked %s', name, badWord(bad)),...
    'FontWeight', 'normal');

function colourBars(h, bad)
c = repmat([0 0.447 0.741], numel(bad), 1);
c(bad, :) = repmat([0.7 0.7 0.7], nnz(bad), 1);
set(h, 'CData', c);

function w = badWord(bad)
if bad, w = 'bad'; else, w = 'good'; end
