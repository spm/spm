function ud = spm_DisplayTimeSeries(y, options, xw)
% Build a GUI for 'smart' time series display
% FORMAT ud = spm_DisplayTimeSeries(y, options)
% y        - t x p data (t time samples, p channels), or p x t data with
%            options.transpose = 1 (e.g. an meeg object or a file_array)
% options  - structure of optional fields:
%   .hp            - handle of the parent figure or panel
%                    [default: a new figure]
%   .Fsample       - sampling rate of the data, in Hz [default: 1]
%   .timeOnset     - time of the first sample, in s [default: 0]
%   .events        - structure array of events, with fields .time (in
%                    samples) and .type (an integer, which sets the
%                    colour) [default: none]
%   .M             - q x p matrix premultiplied to the data before
%                    display [default: 1]
%   .bad           - q x 1 vector of bad channel flags, drawn dotted
%                    [default: zeros(q,1)]
%   .filter        - display filter, a structure with fields .fun, a
%                    function handle applied to the q x n data of a
%                    window, and .pad, the number of samples read on each
%                    side of the window to avoid edge effects
%                    [default: none]
%   .transpose     - whether y is p x t [default: 0]
%   .minY, .maxY   - limits of the main axes [default: data range]
%   .minSizeWindow - minimum width of the time window, in samples
%                    [default: min(200, t/2)]
%   .maxSizeWindow - maximum width of the time window, in samples
%                    [default: min(5000, t)]
%   .ds            - number of samples shown while dragging the window
%                    [default: 1e4; Inf for no decimation]
%   .callback      - string or function handle evaluated after the window
%                    is moved with the mouse or the slider [default: none]
%   .tag           - tag of the axes and the slider [default: '']
%   .pos1          - position of the main axes
%                    [default: [0.13 0.32 0.775 0.655]]
%   .pos2          - position of the global power axes
%                    [default: [0.13 0.12 0.775 0.15]]
%   .pos3          - position of the time slider
%                    [default: [0.10 0.02 0.84 0.05]]
%   .itw           - indices of the samples shown first
%                    [default: 1:minSizeWindow]
%   .ytick         - 'YTick' property of the main axes
%   .yticklabel    - 'YTickLabel' property of the main axes
%   .offset        - q x 1 vector of vertical offsets added to the traces
%   (.ytick, .yticklabel and .offset display labelled time series one
%   above each other)
%
% ud       - structure with the data and the handles of the graphical
%            objects, also stored as the 'UserData' of the global power
%            axes (ud.v.handles.gpa)
%
% FORMAT spm_DisplayTimeSeries('update', gpa, xw)
% Redraw the traces for the time window xw ([first last] sample), e.g.
% after a change of ud.v.M or ud.v.filter stored in the 'UserData' of the
% axes gpa.
% xw defaults to the current limits of the main axes.
%__________________________________________________________________________
%
% Only the channels used by M are read, and windows with more samples
% than can be seen are drawn as a min/max envelope, so that wide windows
% of long recordings stay fast while spikes remain visible.
%__________________________________________________________________________

% Jean Daunizeau
% Copyright (C) 2008-2026 Department of Imaging Neuroscience


%-Redraw an existing display
%--------------------------------------------------------------------------
if ischar(y) && strcmp(y, 'update')
    ud = get(options, 'UserData');
    if nargin < 3
        xw = get(ud.v.handles.axes, 'XLim');
    end
    doPlot(ud, round(xw), 1);
    return
end

if nargin < 2 || isempty(options)
    options = struct();
end

%-Options and defaults
%==========================================================================
transpose = getopt(options, 'transpose', 0);
M         = getopt(options, 'M', 1);
sz = size(y);
if transpose
    p = sz(1); nt = sz(2);
else
    nt = sz(1); p = sz(2);
end
if isscalar(M)
    nc = p;
else
    nc = size(M, 1);
end

hp            = getopt(options, 'hp', []);
if isempty(hp), hp = figure; end
Fsample       = getopt(options, 'Fsample', 1);
timeOnset     = getopt(options, 'timeOnset', 0);
events        = getopt(options, 'events', []);
bad           = getopt(options, 'bad', zeros(nc,1));
minSizeWindow = min(getopt(options, 'minSizeWindow', 200), 0.5*nt);
maxSizeWindow = min(getopt(options, 'maxSizeWindow', 5000), nt);
ds            = getopt(options, 'ds', 1e4);
callback      = getopt(options, 'callback', []);
tag           = getopt(options, 'tag', '');
pos1          = getopt(options, 'pos1', [0.13 0.32 0.775 0.655]);
pos2          = getopt(options, 'pos2', [0.13 0.12 0.775 0.15]);
pos3          = getopt(options, 'pos3', [0.10 0.02 0.84 0.05]);
itw           = getopt(options, 'itw', 1:minSizeWindow);
ytick         = getopt(options, 'ytick', []);
yticklabel    = getopt(options, 'yticklabel', []);
offset        = getopt(options, 'offset', zeros(nc,1));
offset        = offset(:);

%-Display state
%==========================================================================
ud.y               = y;
ud.callback        = callback;
ud.v.bad           = bad;
ud.v.transpose     = transpose;
ud.v.nc            = nc;
ud.v.nt            = nt;
ud.v.ds            = ds;
ud.v.M             = M;
ud.v.filter        = getopt(options, 'filter', []);
ud.v.minSizeWindow = minSizeWindow;
ud.v.maxSizeWindow = maxSizeWindow;
ud.v.offset        = offset;
ud.v.et            = events;
ud.v.handles.hp    = hp;

%-Limits of the main axes
if isfield(options, 'minY') && isfield(options, 'maxY')
    ud.v.mi = options.minY;
    ud.v.ma = options.maxY;
else
    yo = readData(ud, 1:nt) + offset;
    ud.v.mi = getopt(options, 'minY', min(yo(:)));
    ud.v.ma = getopt(options, 'maxY', max(yo(:)));
end

%-Global power, on at most 1000 samples
ud.v.ind = 1:max(1, round(nt/1000)):nt;
ud.v.y2  = sum(readData(ud, ud.v.ind).^2, 1);
mi = min(ud.v.y2);
ma = max(ud.v.y2);
if mi == 0 && ma == 0
    mi = -eps;
    ma = eps;
else
    mi = mi - mi*1e-3;
    ma = ma + ma*1e-3;
end

%-Axes
%==========================================================================
ud.v.handles.axes = axes('Parent', hp,...
    'Units', 'normalized',...
    'Position', pos1,...
    'YTick', ytick, 'YTickLabel', yticklabel,...
    'TickLength', [0.005 0.005],...
    'Tag', tag,...
    'NextPlot', 'add',...
    'SortMethod', 'childorder');
ud.v.handles.gpa  = axes('Parent', hp,...
    'Units', 'normalized',...
    'Position', pos2,...
    'Tag', tag, 'NextPlot', 'add', 'YTick', [],...
    'Box', 'off',...
    'Color', 'none',...
    'YGrid', 'off',...
    'SortMethod', 'childorder');

%-Traces, created in a single call
%--------------------------------------------------------------------------
col = lines(7);
[x, My] = windowData(ud, itw([1 end]), 1);
ud.v.handles.hp = line(ud.v.handles.axes, x, (My + offset)');
ud.v.handles.hp = ud.v.handles.hp(:)';
set(ud.v.handles.hp, {'Color'}, num2cell(col(mod((1:nc)+7,7)+1,:),2));
set(ud.v.handles.hp(logical(bad)), 'LineStyle', ':');
ud.v.handles.gpp = plot(ud.v.handles.gpa, ud.v.ind, ud.v.y2,...
    'Color', 0.5*[1 1 1]);

%-Events, as vertical lines created in a single call
%--------------------------------------------------------------------------
ud.v.handles.et = gobjects(1,0);
if ~isempty(ud.v.et)
    ne = numel(ud.v.et);
    t  = [ud.v.et.time];
    ci = mod([ud.v.et.type]+7,7)+1;
    ud.v.handles.et = line(ud.v.handles.axes,...
        [t; t], repmat([ud.v.mi; ud.v.ma], 1, ne),...
        'ButtonDownFcn', 'set(gco,''selected'',''on'')',...
        'Clipping', 'on');
    ud.v.handles.et = ud.v.handles.et(:)';
    set(ud.v.handles.et, {'Color'}, num2cell(col(ci,:),2),...
        {'UserData'}, num2cell((1:ne)'));
    for i=1:ne
        ud.v.et(i).col = ci(i);
        ud.v.et(i).hp  = ud.v.handles.et(i);
    end
end

%-Window patch and its borders, in the global power axes
%--------------------------------------------------------------------------
ud.v.handles.pa = patch('Parent', ud.v.handles.gpa,...
    'XData', [itw(1) itw(end) itw(end) itw(1)],...
    'YData', [mi mi ma ma],...
    'EdgeColor', 'none',...
    'FaceColor', [.5 .5 .5],...
    'FaceAlpha', 0.5,...
    'ButtonDownFcn', @doPatch,...
    'Interruptible', 'off');
ud.v.handles.lb = plot(ud.v.handles.gpa, [itw(1) itw(1)], [mi ma], 'k',...
    'ButtonDownFcn', @doLb,...
    'Interruptible', 'off');
ud.v.handles.rb = plot(ud.v.handles.gpa, [itw(end) itw(end)], [mi ma],...
    'k',...
    'ButtonDownFcn', @doRb,...
    'Interruptible', 'off');

%-Axes limits, and time labels (in s) of the global power axes
%--------------------------------------------------------------------------
set(ud.v.handles.gpa, 'YLim', [mi ma], 'XLim', [1 nt]);
setTimeTicks(ud.v.handles.gpa, Fsample, timeOnset);
set(ud.v.handles.axes,...
    'XLim', [itw(1) itw(end)],...
    'YLim', [ud.v.mi ud.v.ma]);

%-Time (in s) under the main axes, updated when the window changes
ax = ud.v.handles.axes;
addlistener(ax, 'XLim', 'PostSet',...
    @(~,~) setTimeTicks(ax, Fsample, timeOnset));
setTimeTicks(ax, Fsample, timeOnset);

%-Time slider
%--------------------------------------------------------------------------
ud.v.handles.hslider = uicontrol('Parent', hp,...
    'Style', 'slider',...
    'Units', 'normalized',...
    'Position', pos3,...
    'Min', max(1, minSizeWindow/2-1),...
    'Max', min(nt, nt-minSizeWindow/2+1),...
    'Value', mean([itw(1), itw(end)]),...
    'SliderStep', .1*[minSizeWindow/(nt-1) 4*minSizeWindow/(nt-1)],...
    'Callback', @doScroll,...
    'UserData', ud.v.handles.gpa,...
    'BusyAction', 'cancel',...
    'Interruptible', 'on',...
    'TooltipString', 'Scroll data',...
    'Tag', tag);

set(ud.v.handles.gpa, 'UserData', ud);


%==========================================================================
% function v = getopt(options, name, default)
%==========================================================================
function v = getopt(options, name, default)
% Value of an optional field, or its default
if isfield(options, name)
    v = options.(name);
else
    v = default;
end


%==========================================================================
% function setTimeTicks(ax, Fsample, timeOnset)
%==========================================================================
function setTimeTicks(ax, Fsample, timeOnset)
% Ticks of the x axis (in samples) at round times, labelled in seconds
xl = get(ax, 'XLim');
tl = (xl - 1)./Fsample + timeOnset;
% step of 1, 2 or 5 times a power of 10, for 4 to 10 ticks
p  = 10^floor(log10(diff(tl)/5));
st = p * [1 2 5 10];
st = st(find(diff(tl)./st <= 10, 1));
t  = (ceil(tl(1)/st):floor(tl(2)/st)) * st;
set(ax, 'XTick', (t - timeOnset).*Fsample + 1,...
    'XTickLabel', arrayfun(@(x) sprintf('%g', round(x,10)), t,...
    'UniformOutput', false));


%==========================================================================
% function My = readData(ud, ind)
%==========================================================================
function My = readData(ud, ind)
% Data of samples ind, premultiplied by M (q x numel(ind))
% Only the channels used by M are read.
M = ud.v.M;
if isscalar(M)
    chan = 1:ud.v.nc;
else
    chan = find(any(M, 1));
    M    = M(:, chan);
end
if ud.v.transpose
    y = ud.y(chan, ind);
else
    y = ud.y(ind, chan)';
end
y(isnan(y)) = 0;
My = M * double(y);


%==========================================================================
% function [x, My] = windowData(ud, xw, decim)
%==========================================================================
function [x, My] = windowData(ud, xw, decim)
% Points of the window xw to draw, as an envelope when there are many
% x  - sample of each point (1 x n)
% My - data (q x n)
maxPoints = 4000;                    % about 2 points per screen pixel
xw  = [max(1, round(xw(1))), min(ud.v.nt, round(xw(2)))];
ind = xw(1):decim:xw(2);
if isempty(ud.v.filter)
    My = readData(ud, ind);
else
    % filter the window with some data on each side, then trim
    pad = ud.v.filter.pad;
    ext = max(1, xw(1)-pad):min(ud.v.nt, xw(2)+pad);
    My  = ud.v.filter.fun(readData(ud, ext));
    My  = My(:, ind - ext(1) + 1);
end
nb  = floor(numel(ind) / (maxPoints/2));
if nb > 1
    % min and max of each bin of nb samples, so that spikes stay visible
    n  = floor(numel(ind)/nb) * nb;
    q  = size(My, 1);
    Y  = reshape(My(:, 1:n), q, nb, []);
    lo = reshape(min(Y, [], 2), q, []);
    hi = reshape(max(Y, [], 2), q, []);
    My = reshape(permute(cat(3, lo, hi), [1 3 2]), q, []);
    xb = reshape(ind(1:n), nb, []);
    x  = reshape([xb(1,:); xb(end,:)], 1, []);
else
    x  = ind;
end


%==========================================================================
% Callbacks
%==========================================================================

%==========================================================================
function doScroll(src, ~)
% Move the window to the slider position
gpa = get(src, 'UserData');
ud  = get(gpa, 'UserData');
sw  = diff(get(ud.v.handles.axes, 'XLim'));
xl  = get(src, 'Value') + [-sw/2, +sw/2];
if xl(1) >= 1 && xl(2) <= ud.v.nt
    doPlot(ud, round(xl), 1);
end
runCallback(ud);

%==========================================================================
function doPatch(src, ~)
% Start dragging the window patch
startDrag(src, @doPatch, @movePatch, 'fleur');

%==========================================================================
function doLb(src, ~)
% Start dragging the left border of the window
startDrag(src, @doLb, @moveLb, 'left');

%==========================================================================
function doRb(src, ~)
% Start dragging the right border of the window
startDrag(src, @doRb, @moveRb, 'right');

%==========================================================================
function startDrag(src, down, move, pointer)
% Follow the mouse until the button is released
gpa = ancestor(src, 'axes');
set(ancestor(src, 'figure'),...
    'WindowButtonDownFcn', down,...
    'WindowButtonUpFcn', {@stopDrag, gpa},...
    'WindowButtonMotionFcn', {move, gpa},...
    'Pointer', pointer);

%==========================================================================
function stopDrag(hf, ~, gpa)
% Stop dragging, and draw the window at full resolution
set(hf, 'WindowButtonMotionFcn', [],...
    'WindowButtonDownFcn', [],...
    'WindowButtonUpFcn', [],...
    'Pointer', 'arrow');
ud = get(gpa, 'UserData');
doPlot(ud, round(get(ud.v.handles.axes, 'XLim')), 1);
runCallback(ud);

%==========================================================================
function movePatch(~, ~, gpa)
% Drag the window
cp = get(gpa, 'CurrentPoint');
ud = get(gpa, 'UserData');
sw = diff(get(ud.v.handles.axes, 'XLim'));
xl = cp(1) + [-sw/2, +sw/2];
if xl(2) > ud.v.nt
    xl = [ud.v.nt-sw, ud.v.nt];
elseif xl(1) < 1
    xl = [1, sw+1];
end
doPlot(ud, round(xl), max(1, round(sw/ud.v.ds)));

%==========================================================================
function moveLb(~, ~, gpa)
% Drag the left border of the window
cp = get(gpa, 'CurrentPoint');
cp = max(cp(1), 1);
ud = get(gpa, 'UserData');
xw = get(ud.v.handles.pa, 'XData');
if cp <= xw(2) - ud.v.minSizeWindow && xw(2) - cp <= ud.v.maxSizeWindow
    xl = [round(cp) xw(2)];
    doPlot(ud, xl, max(1, round(diff(xl)/ud.v.ds)));
end

%==========================================================================
function moveRb(~, ~, gpa)
% Drag the right border of the window
cp = get(gpa, 'CurrentPoint');
ud = get(gpa, 'UserData');
cp = min(cp(1), ud.v.ind(end));
xw = get(ud.v.handles.pa, 'XData');
if xw(1) <= cp - ud.v.minSizeWindow && cp - xw(1) <= ud.v.maxSizeWindow
    xl = [xw(1) round(cp)];
    doPlot(ud, xl, max(1, round(diff(xl)/ud.v.ds)));
end

%==========================================================================
function runCallback(ud)
% Evaluate the callback given in the options, if any
% A string callback can refer to ud, as in earlier versions.
if isempty(ud.callback), return; end
if ischar(ud.callback)
    eval(ud.callback);
else
    feval(ud.callback);
end

%==========================================================================
function doPlot(ud, xw, decim)
% Draw the traces of the window xw, and move the patch and the slider
v = ud.v;
[x, My] = windowData(ud, xw, decim);
set(v.handles.hp, {'XData','YData'},...
    [repmat({x}, v.nc, 1), num2cell(My + v.offset, 2)]);
set(v.handles.axes, 'YLim', [v.mi v.ma], 'XLim', xw);
set(v.handles.pa, 'XData', [xw, fliplr(xw)]);
set(v.handles.lb, 'XData', [xw(1) xw(1)]);
set(v.handles.rb, 'XData', [xw(2) xw(2)]);
sw = diff(xw);
set(v.handles.hslider,...
    'Value', mean(xw),...
    'Min', max(1, sw/2-1),...
    'Max', max(v.nt, v.nt-sw/2+1),...
    'SliderStep', .1*[sw/(v.nt-1) 4*sw/(v.nt-1)]);
