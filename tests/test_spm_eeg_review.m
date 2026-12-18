classdef test_spm_eeg_review < matlab.unittest.TestCase
% Unit Tests for spm_eeg_review (M/EEG reviewing tool)
%
% The reviewer is opened in the SPM Graphics window on small synthetic
% datasets (continuous, epoched, evoked, time-frequency, with and without
% source reconstructions) and driven by running the callbacks of its
% controls, as a mouse click would. Interactive dialogs and functions that
% need the mouse (ginput, inputdlg, listdlg, msgbox, uiputfile, gco,
% gcbo) are replaced by stubs during the tests.
%
% Tests tagged 'RealData' use files from the SPM tests data repository
% (tests/data) and are skipped when it is not available.
%__________________________________________________________________________

% Copyright (C) 2026 Department of Imaging Neuroscience


properties (Constant)
    StubKey = 'test_spm_eeg_review';
end

properties
    TmpDir
    StubDir
end

properties (TestParameter)
    modality = struct(...
        'eeg',       struct('tab','EEG',     'n',8),...
        'meg',       struct('tab','MEG',     'n',6),...
        'megplanar', struct('tab','MPLANAR', 'n',4),...
        'megcomb',   struct('tab','MCOMB',   'n',2),...
        'other',     struct('tab','OTHER',   'n',3));
    flag = struct('eeg',1,'meg',2,'megplanar',3,'megcomb',4,...
        'other',5,'info',6,'source',7);
end


methods (TestClassSetup)
    function setupSPM(testCase)
        testCase.assumeFalse(strcmp(spm_check_version,'octave'),...
            'The M/EEG reviewing tool is not supported on Octave.');
        spm('defaults','eeg');
    end

    function setupStubs(testCase)
        testCase.StubDir = tempname;
        mkdir(testCase.StubDir);
        test_spm_eeg_review.writeStubs(testCase.StubDir);
        addpath(testCase.StubDir);
        testCase.addTeardown(@() rmpath(testCase.StubDir));
        testCase.addTeardown(@() rmdir(testCase.StubDir,'s'));
    end
end

methods (TestMethodSetup)
    function setupTest(testCase)
        import matlab.unittest.fixtures.TemporaryFolderFixture
        fx = testCase.applyFixture(TemporaryFolderFixture);
        testCase.TmpDir = fx.Folder;
        setappdata(groot, testCase.StubKey, test_spm_eeg_review.emptyStub);
        % ask about unsaved changes on closing, although MATLAB runs
        % with -batch (the questdlg stub answers)
        setappdata(groot, 'spm_eeg_review_prompt', true);
        testCase.addTeardown(@() rmappdata(groot, 'spm_eeg_review_prompt'));
        close all force
        testCase.addTeardown(@() close('all','force'));
        testCase.addTeardown(@() rmappdata(groot, testCase.StubKey));
    end
end


%==========================================================================
methods (Test)

%-Opening the reviewer
%--------------------------------------------------------------------------

function test_open_defaults_to_info(testCase)
% Opening without a flag shows the info tab with the file name.
D = testCase.makeData('continuous');
spm_eeg_review(D);
f = testCase.fig;
R = testCase.state;
testCase.verifyClass(R, 'meeg');
testCase.verifyEqual(R.PSD.VIZU.modality, 'info');
txt = testCase.infoText;
testCase.verifyTrue(any(contains(txt, fullfile(D))),...
    'The info text should show the file name.');
testCase.verifyNotEmpty(findobj(f,'String','SAVE'));
end

function test_open_with_flag(testCase, flag)
% Each flag (1-7) opens the matching tab.
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D, flag);
names = fieldnames(testCase.flag);
R = testCase.state;
testCase.verifyEqual(R.PSD.VIZU.modality, names{flag});
end

function test_open_does_not_modify_file(testCase)
% Opening and browsing never writes to the file.
D = testCase.makeData('evoked');
info0 = dir(fullfile(D));
spm_eeg_review(D, 1);
testCase.selectTab('MEG');
testCase.selectTab('info');
info1 = dir(fullfile(D));
testCase.verifyEqual(info1.datenum, info0.datenum);
testCase.verifyEqual(testCase.saveColour, testCase.unmodifiedColour);
end

function test_reopen_replaces_display(testCase)
% Reviewing a second time replaces, not duplicates, the display.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
spm_eeg_review(D, 2);
testCase.verifyNumElements(findobj(testCase.fig,'String','SAVE'), 1);
testCase.verifyNumElements(testCase.traces, 6);
end

%-Channel tabs (standard display)
%--------------------------------------------------------------------------

function test_channel_tab_continuous(testCase, modality)
% Each channel tab shows one trace per channel of that type,
% labelled with the channel names (continuous data).
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab(modality.tab);
[h, chan] = testCase.traces;
testCase.verifyNumElements(h, modality.n);
ax = testCase.traceAxes;
testCase.verifyEqual(cellstr(get(ax,'YTickLabel'))', chanlabels(D, chan));
end

function test_channel_tab_epoched(testCase, modality)
% Same for epoched data.
D = testCase.makeData('single');
spm_eeg_review(D);
testCase.selectTab(modality.tab);
testCase.verifyNumElements(testCase.traces, modality.n);
end

function test_channel_tab_without_channels(testCase)
% A tab with no channels of its type shows a message.
D = testCase.makeData('continuous', 'types', 'noMEG');
spm_eeg_review(D);
testCase.selectTab('MEG');
testCase.verifyNotEmpty(findobj(testCase.fig, 'String',...
    'No channel of this type in the SPM data file !'));
testCase.selectTab('EEG');
testCase.verifyNumElements(testCase.traces, 8);
end

function test_traces_show_data(testCase)
% Each trace follows the data of its own channel.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
for i = 1:numel(h)
    x = get(h(i),'XData');
    y = get(h(i),'YData');
    d = D(chan(i), round(x), 1);
    c = corrcoef(y, d);
    testCase.verifyGreaterThan(c(1,2), 0.999,...
        sprintf('Trace of channel %d does not match the data.', chan(i)));
end
end

function test_traces_are_ordered_and_offset(testCase)
% Traces are stacked one above the other.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.traces;
m = arrayfun(@(x) mean(get(x,'YData')), h);
testCase.verifyTrue(all(diff(m) > 0) || all(diff(m) < 0),...
    'Channels should be stacked with increasing vertical offsets.');
end

function test_bad_channel_drawn_dotted(testCase)
% Bad channels are drawn with a dotted line.
D = testCase.makeData('continuous', 'badchannels', 2);
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
testCase.verifyEqual(get(h(chan==2),'LineStyle'), ':');
testCase.verifyEqual(get(h(chan==1),'LineStyle'), '-');
end

%-Navigation in continuous data
%--------------------------------------------------------------------------

function test_page_forward_and_backward(testCase)
% Paging moves the window by its own width and back.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
x0 = testCase.xlim;
testCase.click(testCase.button('Go one page forward'));
x1 = testCase.xlim;
testCase.verifyEqual(diff(x1), diff(x0), 'AbsTol', 1);
testCase.verifyEqual(x1(1), x0(2), 'AbsTol', 1);
testCase.click(testCase.button('Go one page backward'));
testCase.verifyEqual(testCase.xlim, x0, 'AbsTol', 1);
end

function test_page_backward_disabled_at_start(testCase)
% Paging back is disabled at the start of the file.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.verifyEqual(testCase.isEnabled('Go one page backward'), false);
testCase.verifyEqual(testCase.isEnabled('Go one page forward'), true);
end

function test_page_forward_stops_at_end(testCase)
% Paging forward stops at the end of the file.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
for i = 1:20
    testCase.click(testCase.button('Go one page forward'));
end
x = testCase.xlim;
testCase.verifyLessThanOrEqual(x(2), D.nsamples);
testCase.verifyEqual(x(2), D.nsamples, 'AbsTol', 1);
testCase.verifyEqual(testCase.isEnabled('Go one page forward'), false);
end

function test_widen_and_narrow_window(testCase)
% Widening doubles and narrowing halves the window, about
% its centre.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.click(testCase.button('Go one page forward'));
wider    = testCase.button('Increase width of the plotted time window');
narrower = testCase.button('Decrease width of the plotted time window');
x0 = testCase.xlim;
testCase.click(wider);
x1 = testCase.xlim;
testCase.verifyEqual(diff(x1), 2*diff(x0), 'RelTol', 0.02);
testCase.verifyEqual(mean(x1), mean(x0), 'AbsTol', 2);
testCase.click(narrower);
testCase.verifyEqual(diff(testCase.xlim), diff(x0), 'RelTol', 0.02);
end

function test_narrow_window_respects_minimum(testCase)
% Narrowing never goes below 200 samples (known bug B4).
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
narrower = testCase.button('Decrease width of the plotted time window');
for i = 1:5
    testCase.click(narrower);
end
testCase.verifyGreaterThanOrEqual(diff(testCase.xlim), 199,...
    'The display window should not shrink below 200 samples.');
end

function test_widen_window_to_whole_file(testCase)
% Widening repeatedly ends with the whole file on screen.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
for i = 1:6
    b = testCase.button('Increase width of the plotted time window');
    if strcmp(get(b,'Enable'),'on'), testCase.click(b); end
end
testCase.verifyEqual(testCase.xlim, [1 D.nsamples], 'AbsTol', 1);
end

function test_wide_window_drawn_as_envelope(testCase)
% A window with more samples than can be seen is drawn as a min/max
% envelope, which keeps the extremes of the data.
D = testCase.makeData('continuous', 'nsamples', 20000);
spm_eeg_review(D, 1);
for i = 1:8
    b = testCase.button('Increase width of the plotted time window');
    if strcmp(get(b,'Enable'),'on'), testCase.click(b); end
end
xl = round(testCase.xlim);
testCase.assertGreaterThan(diff(xl), 8000);
[h, chan] = testCase.traces;
y1 = get(h(1), 'YData');
y2 = get(h(2), 'YData');
testCase.verifyLessThanOrEqual(numel(y1), 4000);
d1 = D(chan(1), xl(1):xl(2), 1);
d2 = D(chan(2), xl(1):xl(2), 1);
% traces are offset and scaled: compare the ratio of their ranges
testCase.verifyEqual(range(y1)/range(y2), range(d1)/range(d2),...
    'RelTol', 1e-6);
end

function test_scroll_slider(testCase)
% Moving the slider centres the window on the new position.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
s = testCase.slider;
w = diff(testCase.xlim);
set(s, 'Value', 2500);
testCase.click(s);
testCase.verifyEqual(mean(testCase.xlim), 2500, 'AbsTol', 2);
testCase.verifyEqual(diff(testCase.xlim), w, 'AbsTol', 2);
h = testCase.traces;
x = get(h(1),'XData');
testCase.verifyEqual([x(1) x(end)], testCase.xlim, 'AbsTol', 1);
end

function test_intensity_scaling(testCase)
% Contrast buttons multiply and divide amplitudes by 2.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.traces;
y0 = get(h(1),'YData');
testCase.click(testCase.button('Increase contrast (intensity rescaling)'));
h = testCase.traces;
y1 = get(h(1),'YData');
testCase.verifyEqual(std(y1), 2*std(y0), 'RelTol', 1e-6);
testCase.click(testCase.button('Decrease contrast (intensity rescaling)'));
testCase.click(testCase.button('Decrease contrast (intensity rescaling)'));
h = testCase.traces;
testCase.verifyEqual(std(get(h(1),'YData')), std(y0)/2, 'RelTol', 1e-6);
end

function test_intensity_scaling_kept_after_scrolling(testCase)
% The contrast is kept when paging.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.click(testCase.button('Increase contrast (intensity rescaling)'));
h = testCase.traces;
r0 = std(get(h(1),'YData')) / std(D(1, round(get(h(1),'XData')), 1));
testCase.click(testCase.button('Go one page forward'));
h = testCase.traces;
r1 = std(get(h(1),'YData')) / std(D(1, round(get(h(1),'XData')), 1));
testCase.verifyEqual(r1, r0, 'RelTol', 1e-6);
end

function test_time_axis_in_seconds(testCase)
% The x axis of the traces shows the time in seconds, and follows the
% window.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
for page = 1:2
    ax = testCase.traceAxes;
    x  = get(ax, 'XTick');
    t  = str2double(get(ax, 'XTickLabel'));
    testCase.assertNotEmpty(x);
    testCase.verifyEqual(t(:), (x(:) - 1)/D.fsample + D.timeonset,...
        'AbsTol', 1e-9);
    xl = testCase.xlim;
    testCase.verifyTrue(all(x >= xl(1) & x <= xl(2)));
    testCase.click(testCase.button('Go one page forward'));
end
end

function test_keyboard_navigation(testCase)
% Arrow keys page through time and change the scale.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
x0 = testCase.xlim;
testCase.pressKey('rightarrow');
testCase.verifyEqual(testCase.xlim, x0 + diff(x0), 'AbsTol', 1);
testCase.pressKey('leftarrow');
testCase.verifyEqual(testCase.xlim, x0, 'AbsTol', 1);
testCase.pressKey('leftarrow');              % already at the start
testCase.verifyEqual(testCase.xlim, x0, 'AbsTol', 1);
h  = testCase.traces;
y0 = get(h(1), 'YData');
testCase.pressKey('uparrow');
y1 = get(h(1), 'YData');
testCase.verifyEqual(range(y1), 2*range(y0), 'RelTol', 1e-6);
testCase.pressKey('downarrow');
testCase.verifyEqual(range(get(h(1),'YData')), range(y0), 'RelTol', 1e-6);
end

function test_keyboard_changes_trial(testCase)
% Page Down and Page Up select the next and previous trial.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
l = testCase.trialList;
testCase.pressKey('pagedown');
testCase.verifyEqual(get(l, 'Value'), 2);
testCase.verifyEqual(testCase.state.PSD.trials.current, 2);
testCase.pressKey('pageup');
testCase.pressKey('pageup');                 % already the first trial
testCase.verifyEqual(get(l, 'Value'), 1);
end

function test_mouse_wheel_scrolls(testCase)
% The mouse wheel moves the window by a quarter of its width.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.click(testCase.button('Go one page forward'));
x0 = testCase.xlim;
cb = get(testCase.fig, 'WindowScrollWheelFcn');
cb(testCase.fig, struct('VerticalScrollCount', 1));
drawnow;
testCase.verifyEqual(testCase.xlim, x0 + diff(x0)/4, 'AbsTol', 1);
cb(testCase.fig, struct('VerticalScrollCount', -1));
drawnow;
testCase.verifyEqual(testCase.xlim, x0, 'AbsTol', 1);
end

function test_unsaved_changes_in_title(testCase)
% The window title says when there are unsaved changes.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
name = get(testCase.fig, 'Name');
testCase.verifyFalse(contains(name, 'unsaved'));
h = testCase.traces;
testCase.clickMenu(h(1), 'bad: 0');
testCase.verifyTrue(contains(get(testCase.fig,'Name'), 'unsaved changes'));
testCase.click(findobj(testCase.fig, 'String', 'SAVE'));
testCase.verifyEqual(get(testCase.fig, 'Name'), name);
end

function test_no_unsaved_changes_with_nan(testCase)
% A file holding NaN values (here in its inversion) is not reported as
% changed when it is only opened: NaN is not equal to itself.
D = testCase.makeData('single', 'inv', 1);
D.inv{1}.inverse.R2 = NaN;
save(D);
spm_eeg_review(D, 7);
testCase.verifyFalse(contains(get(testCase.fig, 'Name'), 'unsaved'));
testCase.verifyFalse(spm_eeg_review_api('state').modified);
end

function test_zoom_toggle(testCase)
% The zoom button switches zoom mode on and off.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
b = testCase.button('Zoom in (mouse box)');
z = zoom(testCase.fig);
set(b, 'Value', 1);
testCase.click(b);
testCase.verifyEqual(char(z.Enable), 'on');
set(b, 'Value', 0);
testCase.click(b);
testCase.verifyEqual(char(z.Enable), 'off');
end

function test_global_power_overview(testCase)
% The overview patch shows, and follows, the displayed window.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
p = findobj(testCase.fig, 'Type', 'patch');
testCase.verifyNotEmpty(p,...
    'The overview should show the displayed window.');
x = get(p(1),'XData');
testCase.verifyEqual([min(x) max(x)], testCase.xlim, 'AbsTol', 1);
testCase.click(testCase.button('Go one page forward'));
x = get(p(1),'XData');
testCase.verifyEqual([min(x) max(x)], testCase.xlim, 'AbsTol', 1);
end

%-Events in continuous data
%--------------------------------------------------------------------------

function test_events_are_drawn(testCase)
% Each event is drawn as a vertical line at its time.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
ev = events(D, 1);
h = testCase.eventLines;
testCase.verifyNumElements(h, numel(ev));
x = sort(arrayfun(@(e) mean(get(e,'XData')), h));
testCase.verifyEqual(x(:), sort([ev.time])'*D.fsample, 'AbsTol', 1);
end

function test_event_colours_by_type_and_value(testCase)
% Events with the same type and value share a colour.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.eventLines;
ev = events(D, 1);
x = arrayfun(@(e) mean(get(e,'XData')), h);
c = cell2mat(get(h, 'Color'));
v = zeros(size(x));
for i = 1:numel(h)
    [~, j] = min(abs([ev.time]*D.fsample - x(i)));
    v(i) = ev(j).value;
end
testCase.verifyEqual(size(unique(c(v==1,:),'rows'),1), 1);
testCase.verifyEqual(size(unique(c(v==2,:),'rows'),1), 1);
testCase.verifyNotEqual(unique(c(v==1,:),'rows'), unique(c(v==2,:),'rows'));
end

function test_many_events_drawn_in_window_only(testCase)
% With many events, only those inside the time window are drawn, and the
% drawn events follow the window.
D = testCase.makeData('continuous', 'nevents', 600);
spm_eeg_review(D, 1);
t = sort([events(D,1).time]) * D.fsample;
for page = 1:2
    xl = testCase.xlim;
    testCase.verifyEqual(sort(testCase.eventSamples),...
        t(t >= xl(1) & t <= xl(2)), 'AbsTol', 1e-6);
    testCase.verifyLessThan(numel(testCase.eventLines), 100);
    testCase.click(testCase.button('Go one page forward'));
end
h = testCase.eventLines;
testCase.clickMenu(h(1), 'Delete event');
testCase.verifyNumElements(events(testCase.state, 1), 599);
end

function test_events_with_string_values(testCase)
% Events with text or empty values are drawn too.
D = testCase.makeData('continuous', 'eventvalues', 'mixed');
spm_eeg_review(D, 1);
testCase.verifyNumElements(testCase.eventLines, numel(events(D,1)));
end

function test_goto_next_event(testCase)
% The go-to buttons centre the window on the next and
% previous event.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
ev = events(D, 1);
t = sort([ev.time]) * D.fsample;
here = get(testCase.slider, 'Value');
testCase.click(testCase.button('Go to closest selected event (forward)'));
nxt = t(find(t > here + 1, 1));
testCase.verifyEqual(mean(testCase.xlim), nxt, 'AbsTol', 2);
testCase.click(testCase.button('Go to closest selected event (forward)'));
nxt2 = t(find(t > nxt + 1, 1));
testCase.verifyEqual(mean(testCase.xlim), nxt2, 'AbsTol', 2);
testCase.click(testCase.button('Go to closest selected event (backward)'));
testCase.verifyEqual(mean(testCase.xlim), nxt, 'AbsTol', 2);
end

function test_add_event(testCase)
% Adding an event (one click) creates a "Manual" event there.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
n0 = numel(events(D, 1));
testCase.setStub('ginput', [300 0]);
testCase.click(testCase.addEventButton);
ev = events(testCase.state, 1);
testCase.verifyNumElements(ev, n0 + 1);
i = strcmp({ev.type}, 'Manual');
testCase.verifyEqual(nnz(i), 1);
testCase.verifyEqual(ev(i).time, 300/D.fsample, 'AbsTol', 1/D.fsample);
testCase.verifyNumElements(testCase.eventLines, n0 + 1);
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
end

function test_add_event_to_file_without_events(testCase)
% Adding the first event enables the go-to buttons.
D = testCase.makeData('continuous', 'events', false);
spm_eeg_review(D, 1);
b = testCase.button('Go to closest selected event (forward)');
testCase.verifyEqual(get(b,'Enable'), 'off');
testCase.setStub('ginput', [100 0]);
testCase.click(testCase.addEventButton);
testCase.verifyNumElements(events(testCase.state, 1), 1);
testCase.verifyEqual(get(b,'Enable'), 'on');
end

function test_delete_event(testCase)
% Deleting an event from its menu removes it and its line.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
n0 = numel(events(D, 1));
h = testCase.eventLines;
testCase.clickMenu(h(1), 'Delete event');
testCase.verifyNumElements(events(testCase.state, 1), n0 - 1);
testCase.verifyNumElements(testCase.eventLines, n0 - 1);
end

function test_edit_event_properties(testCase)
% Editing an event changes it and redraws one line for it
% (known bug B6).
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.eventLines;
testCase.setStub('inputdlg', {'edited'; '7'; '3.3'; '0.5'});
testCase.clickMenu(h(1), 'Edit event properties');
ev = events(testCase.state, 1);
i = strcmp({ev.type}, 'edited');
testCase.verifyEqual(nnz(i), 1);
testCase.verifyEqual(ev(i).value, 7);
testCase.verifyEqual(ev(i).time, 3.3, 'AbsTol', 1e-6);
testCase.verifyEqual(ev(i).duration, 0.5, 'AbsTol', 1e-6);
testCase.verifyNumElements(testCase.eventLines, numel(ev));
end

function test_edit_event_cancelled(testCase)
% Cancelling the edit dialog leaves the events unchanged.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.eventLines;
testCase.setStub('inputdlg', {});
testCase.clickMenu(h(1), 'Edit event properties');
testCase.verifyEqual(events(testCase.state, 1), events(D, 1));
end

function test_goto_same_type_event(testCase)
% "Go to iso-type event" centres on the next event with the
% same value (known bug B5).
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.click(...
    testCase.button('Decrease width of the plotted time window'));
ev = events(D, 1);
h = testCase.eventLines;
k = get(h, 'UserData'); k = [k{:}];
e1 = h(k == 1);
testCase.clickMenu(e1, 'forward');
t = [ev([ev.value] == ev(1).value).time] * D.fsample;
nxt = min(t(t > ev(1).time*D.fsample));
testCase.verifyEqual(mean(testCase.xlim), nxt, 'AbsTol', 2);
end

function test_click_selects_event(testCase)
% Clicking an event line selects it.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.eventLines;
testCase.click(h(2), 'Property', 'ButtonDownFcn');
testCase.verifyEqual(char(get(h(2),'Selected')), 'on');
end

%-Bad channels
%--------------------------------------------------------------------------

function test_toggle_bad_channel_standard(testCase)
% The channel menu marks a channel bad and good again;
% the SAVE button shows unsaved changes.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
testCase.clickMenu(h(3), 'bad: 0');
R = testCase.state;
testCase.verifyTrue(logical(badchannels(R, chan(3))));
[h, chan] = testCase.traces;
testCase.verifyEqual(get(h(chan==chan(3)),'LineStyle'), ':');
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
testCase.clickMenu(h(3), 'bad: 1');
testCase.verifyFalse(logical(badchannels(testCase.state, chan(3))));
testCase.verifyEqual(testCase.saveColour, testCase.unmodifiedColour);
end

function test_bad_channel_kept_after_scrolling(testCase)
% A channel marked bad stays dotted after paging.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
testCase.clickMenu(h(2), 'bad: 0');
testCase.click(testCase.button('Go one page forward'));
[h, c2] = testCase.traces;
testCase.verifyEqual(get(h(c2==chan(2)),'LineStyle'), ':');
end

function test_bad_channel_kept_after_switching_tabs(testCase)
% ... and after switching tabs.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
testCase.clickMenu(h(2), 'bad: 0');
testCase.selectTab('MEG');
testCase.selectTab('EEG');
[h, c2] = testCase.traces;
testCase.verifyEqual(get(h(c2==chan(2)),'LineStyle'), ':');
end

%-Epoched data
%--------------------------------------------------------------------------

function test_trial_list(testCase)
% The trial list shows every trial with its condition and status.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
l = testCase.trialList;
str = cellstr(get(l,'String'));
testCase.verifyNumElements(str, D.ntrials);
testCase.verifyTrue(contains(str{3}, '(bad)'));
testCase.verifyTrue(contains(str{1}, '(not bad)'));
testCase.verifyTrue(contains(str{2}, char(conditions(D,2))));
end

function test_switch_trial(testCase)
% Choosing a trial in the list shows that trial's data.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
l = testCase.trialList;
set(l, 'Value', 4);
testCase.click(l);
testCase.verifyEqual(testCase.state.PSD.trials.current, 4);
[h, chan] = testCase.traces;
x = round(get(h(1),'XData'));
c = corrcoef(get(h(1),'YData'), D(chan(1), x, 4));
testCase.verifyGreaterThan(c(1,2), 0.999);
end

function test_toggle_bad_trial(testCase)
% The bad-trial button marks the trial bad and good again.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
b = testCase.button('declare as bad');
testCase.click(b);
R = testCase.state;
testCase.verifyEqual(badtrials(R), [1 3]);
str = cellstr(get(testCase.trialList,'String'));
testCase.verifyTrue(contains(str{1}, '(bad)'));
testCase.verifyEqual(get(b,'TooltipString'), 'declare as not bad');
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
testCase.click(b);
testCase.verifyEqual(badtrials(testCase.state), 3);
testCase.verifyEqual(testCase.saveColour, testCase.unmodifiedColour);
end

function test_bad_trial_button_follows_trial(testCase)
% The bad-trial button reflects the selected trial.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
l = testCase.trialList;
set(l, 'Value', 3);
testCase.click(l);
testCase.verifyNotEmpty(testCase.button('declare as not bad'));
end

function test_page_navigation_epoched(testCase)
% Paging also works within long epochs.
D = testCase.makeData('single', 'nsamples', 1001);
spm_eeg_review(D, 1);
x0 = testCase.xlim;
testCase.click(testCase.button('Go one page forward'));
x1 = testCase.xlim;
testCase.verifyEqual(x1(1), x0(2), 'AbsTol', 1);
end

function test_evoked_trial_labels(testCase)
% Averages are labelled with their number of events and
% cannot be declared bad.
D = testCase.makeData('evoked');
spm_eeg_review(D, 1);
str = cellstr(get(testCase.trialList,'String'));
testCase.verifyNumElements(str, D.ntrials);
testCase.verifyTrue(contains(str{1}, 'average of 5 events'));
testCase.verifyEmpty(testCase.button('declare as bad'),...
    'Averages cannot be declared bad.');
end

%-Scalp display
%--------------------------------------------------------------------------

function test_switch_to_scalp_display(testCase)
% The radio buttons switch between standard and scalp
% displays.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
testCase.click(testCase.radio('scalp'));
ax = testCase.scalpAxes;
testCase.verifyNumElements(ax, 8);
testCase.verifyEqual(testCase.state.PSD.VIZU.type, 2);
testCase.click(testCase.radio('standard'));
testCase.verifyNumElements(testCase.traces, 8);
testCase.verifyEqual(testCase.state.PSD.VIZU.type, 1);
end

function test_scalp_display_multiple_trials(testCase)
% Several selected trials are overlaid in the scalp
% display.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
testCase.click(testCase.radio('scalp'));
l = testCase.trialList;
set(l, 'Value', [1 2 4]);
testCase.click(l);
ax = testCase.scalpAxes;
testCase.verifyNumElements(findobj(ax(1),'Type','line'), 3);
end

function test_scalp_display_shows_data(testCase)
% Each scalp-display axes shows its own channel's data.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
testCase.click(testCase.radio('scalp'));
ax = testCase.scalpAxes;
I = indchantype(D, 'EEG');
for i = 1:numel(ax)
    k = get(ax(i),'UserData');
    y = get(findobj(ax(i),'Type','line'),'YData');
    c = corrcoef(y, D(I(k), :, 1));
    testCase.verifyGreaterThan(c(1,2), 0.999);
end
end

function test_toggle_bad_channel_scalp(testCase)
% A channel marked bad in the scalp display is greyed.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
testCase.click(testCase.radio('scalp'));
ax = testCase.scalpAxes;
k = get(ax(1),'UserData');
I = indchantype(D, 'EEG');
testCase.clickMenu(ax(1), 'bad: 0');
testCase.verifyTrue(logical(badchannels(testCase.state, I(k))));
testCase.verifyEqual(get(ax(1),'Color'), 0.75*[1 1 1], 'AbsTol', 1e-6);
end

function test_scalp_display_continuous_refused(testCase)
% Continuous data offers no scalp display.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.verifyEmpty(testCase.radio('scalp'),...
    'The scalp display is only offered for epoched data.');
end

function test_scalp_interpolation(testCase)
% The scalp interpolation button opens a topography.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
nf = numel(findall(groot,'Type','figure'));
testCase.click(testCase.button('scalp interpolation (image scalp data)'));
testCase.verifyEmpty(testCase.stub.msgbox);
testCase.verifyGreaterThan(numel(findall(groot,'Type','figure')), nf);
end

function test_scalp_interpolation_follows_click(testCase)
% Clicking in the traces sets the time of the scalp interpolation
% window, and moves the marker line there.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
old = findall(groot, 'Type', 'figure');
testCase.click(testCase.button('scalp interpolation (image scalp data)'));
f  = setdiff(findall(groot, 'Type', 'figure'), old);
testCase.assertNumElements(f, 1);
sl = findobj(f, 'Style', 'slider');
im = findobj(f, 'Type', 'image');
c0 = get(im, 'CData');
h  = testCase.traces;
testCase.click(h(3), 'Property', 'ButtonDownFcn',...
    'EventData', struct('IntersectionPoint', [80.4 0 0]));
testCase.verifyEqual(get(sl, 'Value'), 80);
tx = findobj(f, 'Style', 'text');
testCase.verifyTrue(startsWith(get(tx, 'String'),...
    num2str(1000*((80-1)/D.fsample + D.timeonset))));
testCase.verifyNotEqual(get(im, 'CData'), c0);
hl = testCase.state.PSD.handles.hli;
testCase.verifyEqual(get(hl, 'XData'), [80 80]);
end

function test_single_channel_plot(testCase)
% The channel menu in the scalp display opens a plot of
% that channel.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
testCase.click(testCase.radio('scalp'));
ax = testCase.scalpAxes;
nf = numel(findall(groot,'Type','figure'));
testCase.clickMenu(ax(1), 'channel ');
testCase.verifyGreaterThan(numel(findall(groot,'Type','figure')), nf);
end

%-Time-frequency data
%--------------------------------------------------------------------------

function test_tf_opens_in_scalp_display(testCase)
% Time-frequency data opens in the scalp display only.
D = testCase.makeData('tf');
spm_eeg_review(D, 1);
testCase.verifyEqual(testCase.state.PSD.VIZU.type, 2,...
    'Time-frequency data can only be shown in the scalp display.');
testCase.verifyEmpty(testCase.radio('standard'));
end

function test_tf_scalp_images(testCase)
% Time-frequency data is shown as one image per channel.
D = testCase.makeData('tf');
spm_eeg_review(D, 6);
R = testCase.state;
testCase.verifyEqual(R.PSD.VIZU.type, 2);
testCase.selectTab('EEG');
im = findobj(testCase.fig, 'Type', 'image');
testCase.verifyNumElements(im, 8);
testCase.verifyEqual(size(get(im(1),'CData')), [D.nfrequencies D.nsamples]);
end

function test_tf_info(testCase)
% The info text says the data are time-frequency.
D = testCase.makeData('tf');
spm_eeg_review(D);
txt = testCase.infoText;
testCase.verifyTrue(any(contains(txt, 'time-frequency')));
end

%-Info tab
%--------------------------------------------------------------------------

function test_info_text(testCase)
% The info text gives the channel, event and trial counts.
D = testCase.makeData('continuous', 'badchannels', [2 9]);
spm_eeg_review(D);
txt = testCase.infoText;
testCase.verifyTrue(any(contains(txt,...
    'Number of channels: 23 (2 bad channels)')));
testCase.verifyTrue(any(contains(txt, 'Number of events: 10')));
testCase.verifyTrue(any(contains(txt, 'Time sampling frequency: 250 Hz')));
D = testCase.makeData('single', 'name', 'epo');
spm_eeg_review(D);
txt = testCase.infoText;
testCase.verifyTrue(any(contains(txt,...
    'Number of trials: 12 (1 bad trials)')));
end

function test_info_channels_table(testCase)
% The channels table lists label, type, bad, position and
% units of every channel.
D = testCase.makeData('continuous', 'badchannels', 2);
spm_eeg_review(D);
testCase.selectTab('channels');
t = testCase.table;
data = get(t, 'Data');
testCase.verifySize(data, [D.nchannels 5]);
testCase.verifyEqual(data(:,1)', chanlabels(D));
testCase.verifyEqual(data(:,2)', chantype(D));
testCase.verifyEqual(data{2,3}, 'yes');
testCase.verifyEqual(data{1,3}, 'no');
testCase.verifyEqual(data{1,4}, 'yes', 'EEG sensors have positions.');
testCase.verifyEqual(data{end,4}, 'no');
testCase.verifyEqual(data(:,5)', units(D));
end

function test_info_channels_edit(testCase)
% Edits in the channels table are applied on "update",
% including moving a channel to another tab by changing its type.
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab('channels');
t = testCase.table;
data = get(t, 'Data');
data{2,1} = 'NEWLABEL';
data{1,3} = 'yes';
data{8,2} = 'EOG';
data{3,5} = 'mV';
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
R = testCase.state;
testCase.verifyEqual(char(chanlabels(R,2)), 'NEWLABEL');
testCase.verifyTrue(logical(badchannels(R,1)));
testCase.verifyEqual(char(chantype(R,8)), 'EOG');
testCase.verifyEqual(char(units(R,3)), 'mV');
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
testCase.selectTab('EEG');
testCase.verifyNumElements(testCase.traces, 7);
testCase.selectTab('OTHER');
testCase.verifyNumElements(testCase.traces, 4);
end

function test_info_events_table(testCase)
% The events table lists the events of continuous data.
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab('trials');
data = get(testCase.table, 'Data');
ev = events(D, 1);
testCase.verifySize(data, [numel(ev) 7]);
testCase.verifyEqual(data(:,2)', {ev.type});
testCase.verifyEqual(str2double(data(:,5))', [ev.time], 'AbsTol', 1e-3);
end

function test_info_events_edit(testCase)
% Edits in the events table are applied (known bug B1).
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab('trials');
t = testCase.table;
data = get(t, 'Data');
data{2,2} = 'renamed';
data{2,3} = '9';
data{2,5} = '4.25';
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
ev = events(testCase.state, 1);
testCase.verifyTrue(all(cellfun(@ischar, {ev.type})),...
    'Event types should stay character arrays.');
i = find(strcmp({ev.type}, 'renamed'));
testCase.verifyNumElements(i, 1);
testCase.verifyEqual(ev(i).value, 9);
testCase.verifyEqual(ev(i).time, 4.25, 'AbsTol', 1e-6);
end

function test_info_events_delete(testCase)
% Clearing a row deletes that event (known bug B1).
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab('trials');
t = testCase.table;
data = get(t, 'Data');
data(3,:) = {''};
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
testCase.verifyNumElements(events(testCase.state, 1),...
    numel(events(D,1)) - 1);
end

function test_info_no_events(testCase)
% A message is shown when there are no events.
D = testCase.makeData('continuous', 'events', false);
spm_eeg_review(D);
testCase.selectTab('trials');
testCase.verifyTrue(testCase.hasText(...
    'There is no event in this data file !'));
end

function test_info_trials_table(testCase)
% The trials table lists condition, event and status of each
% trial.
D = testCase.makeData('single');
spm_eeg_review(D);
testCase.selectTab('trials');
data = get(testCase.table, 'Data');
testCase.verifySize(data, [D.ntrials 7]);
testCase.verifyEqual(data(:,1)', conditions(D));
testCase.verifyEqual(data{3,6}, 'yes');
testCase.verifyEqual(data{1,6}, 'no');
testCase.verifyEqual(data{1,2}, 'trig');
end

function test_info_trials_edit(testCase)
% Condition and bad-trial edits are applied (known bug B2).
D = testCase.makeData('single');
spm_eeg_review(D);
testCase.selectTab('trials');
t = testCase.table;
data = get(t, 'Data');
data{2,1} = 'condX';
data{5,6} = 'yes';
data{3,6} = 'no';
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
R = testCase.state;
testCase.verifyEqual(char(conditions(R,2)), 'condX');
testCase.verifyEqual(badtrials(R), 5);
testCase.selectTab('EEG');
str = cellstr(get(testCase.trialList,'String'));
testCase.verifyTrue(contains(str{2}, 'condX'));
testCase.verifyTrue(contains(str{5}, '(bad)'));
end

function test_info_evoked_table(testCase)
% The table for averages shows replications and accepts a
% new condition label.
D = testCase.makeData('evoked');
spm_eeg_review(D);
testCase.selectTab('trials');
t = testCase.table;
data = get(t, 'Data');
testCase.verifySize(data, [D.ntrials 3]);
testCase.verifyEqual(data{1,2}, '5');
data{1,1} = 'avgX';
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
testCase.verifyEqual(char(conditions(testCase.state,1)), 'avgX');
end

function test_info_inv_table(testCase)
% The inversions table lists each imaging inversion.
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D);
testCase.selectTab('inv');
data = get(testCase.table, 'Data');
testCase.verifySize(data, [2 12]);
testCase.verifyEqual(strtrim(data{1,1}), 'inv A');
testCase.verifyEqual(data{1,4}, 'Imaging');
end

function test_info_inv_rename_and_delete(testCase)
% Inversions can be renamed and deleted (known bug B3).
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D);
testCase.selectTab('inv');
t = testCase.table;
data = get(t, 'Data');
data{1,1} = 'renamed';
data(2,:) = {''};
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
R = testCase.state;
testCase.verifyNumElements(R.inv, 1);
testCase.verifyEqual(R.inv{1}.comment{1}, 'renamed');
end

function test_info_no_inv(testCase)
% A message is shown when there is no inversion.
D = testCase.makeData('single');
spm_eeg_review(D);
testCase.selectTab('inv');
testCase.verifyNotEmpty(findobj(testCase.fig,'String',...
    'There is no source reconstruction in this data file !'));
end

function test_info_history(testCase)
% The history table shows the processing steps, read-only.
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab('history');
testCase.verifyNotEmpty(findobj(testCase.fig,'String',...
    'The history of this file is not available !'));
D = testCase.makeData('continuous', 'history', true, 'name', 'hist');
spm_eeg_review(D);
testCase.selectTab('history');
data = get(testCase.table, 'Data');
testCase.verifyEqual(size(data,1), 2);
testCase.verifyFalse(any(get(testCase.table,'ColumnEditable')));
end

function test_save_history_script(testCase)
% The history can be saved as a MATLAB script.
D = testCase.makeData('continuous', 'history', true);
spm_eeg_review(D);
testCase.selectTab('history');
testCase.setStub('uiputfile', {'hist_script.m', testCase.TmpDir});
testCase.click(testCase.button('Save history as MATLAB script'));
f = fullfile(testCase.TmpDir, 'hist_script.m');
testCase.verifyTrue(exist(f, 'file') > 0);
end

function test_show_sensor_positions(testCase)
% The sensors button opens a 3D view of sensor positions.
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.selectTab('channels');
nf = numel(findall(groot,'Type','figure'));
testCase.click(testCase.button('Show sensors 3D positions'));
testCase.verifyGreaterThan(numel(findall(groot,'Type','figure')), nf);
end

function test_show_coregistered_sensor_positions(testCase)
% The 3D view shows the coregistered EEG sensors of the last inversion,
% also when they are stored in the format of older SPM versions ('pnt'
% instead of 'chanpos').
for format = {'pnt', 'chanpos'}
    D   = testCase.makeData('single', 'inv', 1, 'name', format{1});
    lab = D.chanlabels(D.indchantype('EEG'));
    pos = [(1:8)' 10*(1:8)' 100*ones(8,1)];
    sens = struct(format{1}, pos, 'label', {lab(:)}, 'unit', 'mm');
    D.inv{1}.datareg = struct('modality', 'EEG', 'toMNI', eye(4),...
        'sensors', sens);
    save(D);
    spm_eeg_review(D);
    testCase.selectTab('channels');
    testCase.click(testCase.button('Show sensors 3D positions'));
    f = findall(groot, 'Type', 'figure',...
        'Name', 'Coregistred EEG sensor positions');
    testCase.verifyNumElements(f, 1, format{1});
    l = findobj(f, 'Type', 'line', 'Marker', '.');
    testCase.verifyEqual([get(l,'XData')' get(l,'YData')' get(l,'ZData')'],...
        pos, 'AbsTol', 1e-9, format{1});
    delete(f);
end
end

function test_info_tab_switching_keeps_one_table(testCase)
% Switching info sub-tabs leaves exactly one table.
D = testCase.makeData('single', 'inv', 1);
spm_eeg_review(D);
for tab = {'channels','trials','inv','history','channels'}
    testCase.selectTab(tab{1});
end
testCase.verifyNumElements(findobj(testCase.fig,'Type','uitable'), 1);
end

%-Source tab
%--------------------------------------------------------------------------

function test_source_display(testCase)
% The source tab shows the cortical mesh and inversion info.
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D, 7);
p = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
testCase.verifyNotEmpty(p);
testCase.verifyEqual(size(get(p(1),'Vertices'),1), D.inv{1}.inverse.Nd);
txt = testCase.infoText;
testCase.verifyTrue(any(contains(txt, 'Label: inv A')));
end

function test_source_time_slider(testCase)
% The time slider moves the displayed source estimate.
D = testCase.makeData('single', 'inv', 1);
spm_eeg_review(D, 7);
s = testCase.slider;
pst = D.inv{1}.inverse.pst;
set(s, 'Value', pst(30) + 0.1);
testCase.click(s);
testCase.verifyEqual(get(s,'Value'), pst(30), 'AbsTol', 1e-6);
J = D.inv{1}.inverse.J{1} * D.inv{1}.inverse.T';
p = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
testCase.verifyEqual(get(p(1),'FaceVertexCData'), J(:,30), 'AbsTol', 1e-6);
end

function test_source_switch_inversion(testCase)
% Inversion sub-tabs switch between inversions.
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D, 7);
testCase.selectTab('inv B');
txt = testCase.infoText;
testCase.verifyTrue(any(contains(txt, 'Label: inv B')));
J = D.inv{2}.inverse.J{1} * D.inv{2}.inverse.T';
p = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
t0 = find(D.inv{2}.inverse.pst >= 0, 1);    % sample shown at opening
testCase.verifyEqual(get(p(1),'FaceVertexCData'), J(:,t0),...
    'AbsTol', 1e-6);
end

function test_source_model_comparison(testCase)
% Comparable inversions are shown in a free-energy bar plot.
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D, 7);
b = findobj(testCase.fig, 'Type', 'bar');
testCase.verifyNotEmpty(b,...
    'Free energies of comparable models should be shown.');
end

function test_source_follows_trial(testCase)
% The source estimate shown matches the trial's condition.
D = testCase.makeData('single', 'inv', 1);
spm_eeg_review(D, 7);
l = testCase.trialList;
set(l, 'Value', 2);
testCase.click(l);
c = conditions(D, 2);
k = strcmp(D.condlist, c);                   % index of the condition
J = D.inv{1}.inverse.J{k} * D.inv{1}.inverse.T';
p = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
t = find(D.inv{1}.inverse.pst >= 0, 1);
testCase.verifyEqual(get(p(1),'FaceVertexCData'), J(:,t), 'AbsTol', 1e-6,...
    'Trial 2 should show the source estimate of its condition.');
end

function test_source_mesh_is_not_hidden(testCase)
% The cortical mesh is drawn in the panel of the source tab: axes that
% are children of the figure itself are hidden behind the panel.
D = testCase.makeData('single', 'inv', 1);
spm_eeg_review(D, 7);
p = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
testCase.verifyNotEmpty(p, 'The source tab should show the mesh.');
ax = ancestor(p(1), 'axes');
testCase.verifyEqual(get(get(ax, 'Parent'), 'Type'), 'uipanel',...
    'The mesh axes should be in the source tab panel.');
end

function test_source_mesh_is_lit(testCase)
% The mesh is lit from the viewpoint: a light inside the brain leaves the
% mesh dark and its colours hard to see.
D = testCase.makeData('single', 'inv', 1);
spm_eeg_review(D, 7);
p  = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
ax = ancestor(p(1), 'axes');
L  = findobj(ax, 'Type', 'light');
testCase.verifyNumElements(L, 1, 'The mesh axes should have one light.');
% a distant light, shining from the direction of the viewer
testCase.verifyEqual(get(L, 'Style'), 'infinite');
toLight  = get(L, 'Position');
toCamera = get(ax, 'CameraPosition') - get(ax, 'CameraTarget');
testCase.verifyGreaterThan(dot(toLight, toCamera)/...
    (norm(toLight)*norm(toCamera)), 0.9,...
    'The light should be on the side of the viewer.');
end

function test_source_slider_changes_picture(testCase)
% Moving the time slider changes the colours seen on the mesh, and the
% time line in the time course plot follows.
D = testCase.makeData('single', 'inv', 1);
spm_eeg_review(D, 7);
p  = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
ax = ancestor(p(1), 'axes');
s  = testCase.slider;
pst = D.inv{1}.inverse.pst;
drawnow;
try
    F1 = getframe(ax);
catch
    F1 = []; % older releases cannot capture it without figure windows
end
set(s, 'Value', pst(80));
testCase.click(s);
R = testCase.state;
testCase.verifyEqual(get(R.PSD.source.VIZU.lineTime, 'XData'),...
    pst([80 80]), 'AbsTol', 1e-6);
testCase.assumeNotEmpty(F1, 'Cannot capture the mesh without figure windows.');
drawnow;
F2 = getframe(ax);
testCase.verifyFalse(isequal(F1.cdata, F2.cdata),...
    'The mesh should look different at another time.');
end

function test_source_colour_scale_follows_time(testCase)
% The colour scale of the mesh is the range of the source estimate
% within +/-50 ms of the time shown: at opening, after moving the time
% slider, and after switching to another inversion.
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D, 7);
p   = findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG');
ax  = ancestor(p(1), 'axes');
pst = D.inv{1}.inverse.pst;
J1  = D.inv{1}.inverse.J{1} * D.inv{1}.inverse.T';
J2  = D.inv{2}.inverse.J{1} * D.inv{2}.inverse.T';
range = @(J, t) [min(min(J(:, abs(pst - pst(t)) <= 50))),...
    max(max(J(:, abs(pst - pst(t)) <= 50)))];
t0 = find(pst >= 0, 1);                         % time shown at opening
testCase.verifyEqual(get(ax, 'CLim'), range(J1, t0), 'AbsTol', 1e-6);
s = testCase.slider;
set(s, 'Value', pst(80));
testCase.click(s);
testCase.verifyEqual(get(ax, 'CLim'), range(J1, 80), 'AbsTol', 1e-6);
testCase.verifyNotEqual(range(J1, 80), range(J1, t0));
testCase.selectTab('inv B');
t = find(abs(pst - get(testCase.slider, 'Value')) < 1e-6, 1);
testCase.verifyEqual(get(ax, 'CLim'), range(J2, t), 'AbsTol', 1e-6);
end

function test_source_without_inv(testCase)
% A message is shown when there is no imaging inversion.
D = testCase.makeData('single');
spm_eeg_review(D, 7);
testCase.verifyTrue(testCase.hasText(['There is no (imaging) inverse ',...
    'source reconstruction in this data file !']));
end

%-Saving
%--------------------------------------------------------------------------

function test_save_writes_changes(testCase)
% SAVE writes a bad channel to disk, without display state.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.traces;
testCase.clickMenu(h(4), 'bad: 0');
testCase.click(findobj(testCase.fig,'String','SAVE'));
testCase.verifyEqual(testCase.saveColour, testCase.unmodifiedColour);
D2 = spm_eeg_load(fullfile(D));
testCase.verifyTrue(logical(badchannels(D2, 4)));
testCase.verifyFalse(isfield(D2, 'PSD'),...
    'Display state must not be saved.');
end

function test_save_trials(testCase)
% SAVE writes a bad trial to disk.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
testCase.click(testCase.button('declare as bad'));
testCase.click(findobj(testCase.fig,'String','SAVE'));
D2 = spm_eeg_load(fullfile(D));
testCase.verifyEqual(badtrials(D2), [1 3]);
end

function test_save_events(testCase)
% SAVE writes a deleted event to disk.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.eventLines;
testCase.clickMenu(h(1), 'Delete event');
testCase.click(findobj(testCase.fig,'String','SAVE'));
D2 = spm_eeg_load(fullfile(D));
testCase.verifyNumElements(events(D2,1), numel(events(D,1)) - 1);
end

function test_save_inv_changes(testCase)
% SAVE writes a deleted inversion to disk (known bug B3).
D = testCase.makeData('single', 'inv', 2);
spm_eeg_review(D);
testCase.selectTab('inv');
t = testCase.table;
data = get(t, 'Data');
data(1,:) = {''};
set(t, 'Data', data);
testCase.click(testCase.button('Upload changes to SPM meeg object'));
testCase.click(findobj(testCase.fig,'String','SAVE'));
D2 = spm_eeg_load(fullfile(D));
testCase.verifyNumElements(D2.inv, 1);
testCase.verifyEqual(D2.inv{1}.comment{1}, 'inv B');
end

%-Integration with other SPM tools
%--------------------------------------------------------------------------

function test_prepare_round_trip(testCase)
% "Prepare SPM file" opens the prep window, and OK returns
% to the reviewer (known bug B7: two OK buttons).
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
spm_eeg_review_callbacks('edit','prep');
Finter = spm_figure('FindWin','Interactive');
ok = findobj(Finter, 'Tag', 'EEGprepUI', 'String', 'OK');
testCase.verifyNotEmpty(ok);
testCase.verifyNumElements(ok, 1, 'There should be a single OK button.');
testCase.click(ok(1));
R = testCase.state;
testCase.verifyClass(R, 'meeg');
testCase.verifyEqual(fullfile(R), fullfile(D));
end

function test_prepare_keeps_changes_without_asking(testCase)
% Changes made before "Prepare SPM file" come back with OK, still unsaved,
% and returning to the reviewer does not ask whether to save them.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
spm_eeg_review_api('badchannels', 4, 1);
spm_eeg_review_callbacks('edit','prep');
Finter = spm_figure('FindWin','Interactive');
ok = findobj(Finter, 'Tag', 'EEGprepUI', 'String', 'OK');
testCase.click(ok(1));
testCase.verifyEmpty(testCase.stub.questions,...
    'Returning from the prep window should not ask to save.');
testCase.verifyEqual(badchannels(testCase.state), 4);
s = spm_eeg_review_api('state');
testCase.verifyTrue(s.modified, 'The changes should still be unsaved.');
testCase.verifyEmpty(badchannels(spm_eeg_load(fullfile(D))));
end

function test_imaging_interface_opens_reviewer(testCase)
% spm_eeg_inv_imag_api opens the reviewer on the info tab with the
% current inversion: spm_eeg_review(D,6,D.val).
D = testCase.makeData('single', 'inv', 1);
D.val = 1;
spm_eeg_review(D, 6, D.val);
R = testCase.state;
testCase.verifyEqual(R.PSD.source.VIZU.current, 1);
testCase.verifyEqual(R.PSD.VIZU.modality, 'info');
testCase.selectTab('source');
testCase.verifyNotEmpty(findobj(testCase.fig, 'Type', 'patch',...
    'Tag', 'plotEEG'), 'The source tab should show the cortical mesh.');
end

function test_conversion_interface_opens_reviewer(testCase)
% spm_eeg_convert_ui and the batch module call spm_eeg_review(D) with no
% flag: the reviewer opens on the info tab.
D = testCase.makeData('continuous');
spm_eeg_review(D);
testCase.verifyEqual(testCase.state.PSD.VIZU.modality, 'info');
end

function test_batch_interface(testCase)
% The batch module opens the reviewer on the chosen file.
D = testCase.makeData('continuous');
job.D = {fullfile(D)};
addpath(fullfile(spm('Dir'),'config'));
testCase.addTeardown(@() rmpath(fullfile(spm('Dir'),'config')));
cfg = spm_cfg_eeg_review;
feval(cfg.prog, job);
testCase.verifyEqual(fullfile(testCase.state), fullfile(D));
end

%-Real data from the SPM tests data repository
%--------------------------------------------------------------------------

%-Scripting interface (spm_eeg_review_api)
%--------------------------------------------------------------------------

function test_api_needs_open_reviewer(testCase)
% The interface refuses to act when the reviewer is not open.
testCase.verifyError(@() spm_eeg_review_api('state'),...
    'spm_eeg_review_api:notOpen');
end

function test_api_time_window(testCase)
% 'window' and 'goto' move the standard display, in seconds.
D = testCase.makeData('continuous');
spm_eeg_review_api('open', D, 1);
spm_eeg_review_api('window', [2 4]);
testCase.verifyEqual(testCase.xlim, [2 4]*D.fsample + 1, 'AbsTol', 1);
s = spm_eeg_review_api('state');
testCase.verifyEqual(s.window, [2 4], 'AbsTol', 1/D.fsample);
testCase.verifyEqual(s.tab, 'eeg');
testCase.verifyEqual(s.display, 'standard');
spm_eeg_review_api('goto', 10);
s = spm_eeg_review_api('state');
testCase.verifyEqual(mean(s.window), 10, 'AbsTol', 2/D.fsample);
testCase.verifyEqual(diff(s.window), 2, 'AbsTol', 2/D.fsample);
end

function test_api_tabs_and_display(testCase)
% 'tab' and 'display' switch the view as the tabs and buttons do.
D = testCase.makeData('evoked');
spm_eeg_review_api('open', D);
spm_eeg_review_api('tab', 'meg');
testCase.verifyEqual(spm_eeg_review_api('state').tab, 'meg');
testCase.verifyNumElements(testCase.traces, 6);
spm_eeg_review_api('display', 'scalp');
testCase.verifyEqual(spm_eeg_review_api('state').display, 'scalp');
testCase.verifyNumElements(testCase.scalpAxes, 6);
spm_eeg_review_api('display', 'standard');
testCase.verifyNumElements(testCase.traces, 6);
spm_eeg_review_api('tab', 'info');
testCase.verifyEqual(spm_eeg_review_api('state').tab, 'info');
end

function test_api_trials(testCase)
% 'trial' shows a trial and 'badtrials' sets the status of trials.
D = testCase.makeData('single');
spm_eeg_review_api('open', D, 1);
spm_eeg_review_api('trial', 2);
testCase.verifyEqual(spm_eeg_review_api('state').trials, 2);
testCase.verifyEqual(get(testCase.trialList, 'Value'), 2);
spm_eeg_review_api('badtrials', [4 5], 1);
spm_eeg_review_api('badtrials', 3, 0);
testCase.verifyEqual(badtrials(spm_eeg_review_api('data')), [4 5]);
lab = cellstr(get(testCase.trialList, 'String'));
testCase.verifyTrue(endsWith(lab{4}, '(bad)'));
testCase.verifyTrue(endsWith(lab{3}, '(not bad)'));
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
end

function test_api_bad_channels_and_save(testCase)
% 'badchannels' redraws the traces, and 'save' writes the file.
D = testCase.makeData('continuous');
spm_eeg_review_api('open', D, 1);
spm_eeg_review_api('badchannels', 2, 1);
[h, chan] = testCase.traces;
testCase.verifyEqual(get(h(chan==2), 'LineStyle'), ':');
testCase.verifyTrue(spm_eeg_review_api('state').modified);
spm_eeg_review_api('save');
testCase.verifyFalse(spm_eeg_review_api('state').modified);
D = spm_eeg_load(fullfile(D));
testCase.verifyEqual(badchannels(D), 2);
end

function test_api_add_event(testCase)
% 'addevent' adds an event and draws it.
D = testCase.makeData('continuous');
spm_eeg_review_api('open', D, 1);
n0 = numel(events(D, 1));
spm_eeg_review_api('addevent', 1, 'Mine', 7);
ev = events(spm_eeg_review_api('data'), 1);
testCase.verifyNumElements(ev, n0 + 1);
i = strcmp({ev.type}, 'Mine');
testCase.verifyEqual([ev(i).time ev(i).value], [1 7]);
testCase.verifyNumElements(testCase.eventLines, n0 + 1);
end

%-Bad segments
%--------------------------------------------------------------------------

function test_bad_segment_two_clicks(testCase)
% The add-event button's menu marks a bad segment with two clicks. It is
% stored as an artefact event, read by meeg/badsamples, and drawn as a
% shaded band.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.setStub('ginput', [376 0; 126 0]);
testCase.clickMenu(testCase.addEventButton, 'Mark bad segment');
D1 = spm_eeg_review_api('data');
ev = events(D1, 1);
i  = strcmp({ev.type}, 'artefact_review');
testCase.assertEqual(nnz(i), 1);
testCase.verifyEqual(ev(i).time, 0.5, 'AbsTol', 1e-9);
testCase.verifyEqual(ev(i).duration, 1, 'AbsTol', 1e-9);
bad = badsamples(D1, ':', ':', 1);
testCase.verifyTrue(all(bad(:, 126:376), 'all'));
testCase.verifyFalse(any(bad(:, [1:124 378:end]), 'all'));
testCase.verifyNumElements(findobj(testCase.fig, 'Tag', 'badSegment'), 1);
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
end

function test_bad_segment_for_some_channels(testCase)
% A bad segment can be limited to some channels.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
spm_eeg_review_api('badsegment', [2 3], {'EEG001','EEG003'});
bad = badsamples(spm_eeg_review_api('data'), 1:4, 626, 1);
testCase.verifyEqual(bad', [true false true false]);
testCase.verifyNumElements(findobj(testCase.fig, 'Tag', 'badSegment'), 2);
end

function test_bad_segment_deleted_from_menu(testCase)
% A bad segment has the event menu, so it can be deleted.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
spm_eeg_review_api('badsegment', [0.2 0.4]);
h = findobj(testCase.fig, 'Tag', 'badSegment');
testCase.clickMenu(h, 'Delete event');
ev = events(spm_eeg_review_api('data'), 1);
testCase.verifyFalse(any(strcmp({ev.type}, 'artefact_review')));
testCase.verifyEmpty(findobj(testCase.fig, 'Tag', 'badSegment'));
end

%-Event browser
%--------------------------------------------------------------------------

function test_event_browser_continuous(testCase)
% Right-clicking a row of the events table shows that event in the
% channel tab last shown.
D = testCase.makeData('continuous');
spm_eeg_review(D, 2);                % MEG tab
testCase.selectTab('info');
testCase.selectTab('trials');
t = testCase.table;
testCase.selectRow(t, 6);
testCase.clickMenu(t, 'Show this event');
s = spm_eeg_review_api('state');
testCase.verifyEqual(s.tab, 'meg');
ev = events(D, 1);
testCase.verifyEqual(mean(s.window), ev(6).time, 'AbsTol', 2/D.fsample);
end

function test_event_browser_epoched(testCase)
% For epoched data, the row's trial is shown.
D = testCase.makeData('single');
spm_eeg_review(D);                   % info tab, no channel tab shown yet
testCase.selectTab('trials');
t = testCase.table;
testCase.selectRow(t, 5);
testCase.clickMenu(t, 'Show this trial');
s = spm_eeg_review_api('state');
testCase.verifyEqual(s.tab, 'eeg');
testCase.verifyEqual(s.trials, 5);
end

%-Display filter and montage
%--------------------------------------------------------------------------

function test_display_filter(testCase)
% A low-pass display filter, set from the channel menu, removes the
% faster sinusoids from the traces, also after paging, and leaves the
% file unchanged.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
testCase.click(testCase.button('Go one page forward'));
[h, chan] = testCase.traces;
r0 = cellfun(@range, get(h, 'YData'));
testCase.setStub('inputdlg', {''; '6'; ''});
testCase.clickMenu(h(1), 'Display filter');
r1 = cellfun(@range, get(h, 'YData'));
% channel c is a sinusoid at 3+c Hz plus noise: 4 Hz passes (without
% the noise), 11 Hz is removed
testCase.verifyGreaterThan(r1(chan==1), 0.7*r0(chan==1));
testCase.verifyLessThan(r1(chan==8), 0.1*r0(chan==8));
testCase.click(testCase.button('Go one page forward'));
r2 = cellfun(@range, get(h, 'YData'));
testCase.verifyLessThan(r2(chan==8), 0.1*r0(chan==8));
m = get(h(1), 'UIContextMenu');
set(testCase.fig, 'CurrentObject', h(1));
testCase.runCallback(get(m, 'ContextMenuOpeningFcn'), m, []);
testCase.verifyEqual(get(findobj(m,'Tag','displayFilter'),'Label'),...
    'Display filter (low-pass 6 Hz)...');
testCase.verifyFalse(spm_eeg_review_api('state').modified);
spm_eeg_review_api('filter', [NaN NaN NaN]);
r3 = cellfun(@range, get(h, 'YData'));
testCase.verifyEqual(r3(chan==8), r0(chan==8), 'RelTol', 0.15);
end

function test_display_average_reference(testCase)
% The average reference montage subtracts the mean of the good channels
% of the tab from each trace.
D = testCase.makeData('continuous', 'badchannels', 3);
spm_eeg_review(D, 1);
spm_eeg_review_api('montage', 'average');
[h, chan] = testCase.traces;
V = testCase.state.PSD.EEG.VIZU;
x = get(h(1), 'XData');
y = D(1:8, x, 1);
ref = mean(y([1 2 4:8], :), 1);
for i = [1 3 8]
    expected = V.visu_scale*(y(i,:) - ref) + V.offset(i);
    testCase.verifyEqual(get(h(chan==i), 'YData'), expected, 'AbsTol', 1e-6);
end
spm_eeg_review_api('montage', 'none');
testCase.verifyEqual(get(h(chan==1), 'YData'),...
    V.visu_scale*y(1,:) + V.offset(1), 'AbsTol', 1e-6);
end

%-Online montages
%--------------------------------------------------------------------------

function test_online_montage_traces(testCase)
% With an online montage, the EEG tab shows the montaged channels: a
% bipolar chain of the EEG channels, computed from the data on disk.
D = testCase.makeData('continuous');
D = test_spm_eeg_review.addMontage(D, 1);
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
testCase.verifyEqual(sort(chan), 1:7);
V = testCase.state.PSD.EEG.VIZU;
testCase.verifyEqual(V.montage.clab, D.chanlabels(1:7));
x  = get(h(1), 'XData');
D0 = D.montage('switch', 0);
y  = D0(1:8, x, 1);
for i = [1 4 7]
    expected = V.visu_scale*(y(i,:) - y(i+1,:)) + V.offset(i);
    testCase.verifyEqual(get(h(chan==i), 'YData'), expected, 'AbsTol', 1e-6);
end
end

function test_online_montage_all_tabs(testCase, flag)
% Every tab opens, and every info sub-tab is shown, with an online
% montage that keeps only the montaged channels.
for kind = {'continuous', 'single', 'evoked'}
    D = testCase.makeData(kind{1}, 'name', [kind{1} '_mont']);
    D = test_spm_eeg_review.addMontage(D, 0);
    spm_eeg_review(D, flag);
    spm_eeg_review_api('tab', 'info');
    for k = 1:4
        spm_eeg_review_callbacks('visu', 'main', 'info', k);
    end
    spm_eeg_review_api('tab', 'eeg');
    spm_eeg_review_api('display', 'scalp');
    s = spm_eeg_review_api('state');
    testCase.verifyEqual(s.tab, 'eeg');
end
end

function test_online_montage_bad_channel_saved(testCase)
% A bad channel marked on a montaged channel is saved with the montage,
% and the montage stays switched on.
D = testCase.makeData('single');
D = test_spm_eeg_review.addMontage(D, 1);
spm_eeg_review(D, 1);
spm_eeg_review_api('badchannels', 2, 1);
spm_eeg_review_api('save');
D = spm_eeg_load(fullfile(D.path, D.fname));
testCase.verifyEqual(D.montage('getindex'), 1);
testCase.verifyEqual(D.badchannels, 2);
testCase.verifyEqual(D.chanlabels(2), {'EEG002-EEG003'});
end

%-Undo, redo and unsaved changes
%--------------------------------------------------------------------------

function test_undo_redo_bad_channel(testCase)
% Ctrl+Z undoes the last edit and Ctrl+Y redoes it; the display and the
% SAVE button follow.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
testCase.clickMenu(h(chan==2), 'bad: 0');
[h, chan] = testCase.traces;
testCase.clickMenu(h(chan==5), 'bad: 0');
testCase.verifyEqual(badchannels(testCase.state), [2 5]);
testCase.pressKey('z', 'control');
testCase.verifyEqual(badchannels(testCase.state), 2);
[h, chan] = testCase.traces;
testCase.verifyEqual(get(h(chan==5), 'LineStyle'), '-');
testCase.pressKey('z', 'control');
testCase.verifyEmpty(badchannels(testCase.state));
testCase.verifyNotEqual(testCase.saveColour, testCase.modifiedColour);
testCase.pressKey('z', 'control');           % nothing more to undo
testCase.verifyEmpty(badchannels(testCase.state));
testCase.pressKey('y', 'control');
testCase.verifyEqual(badchannels(testCase.state), 2);
testCase.verifyEqual(testCase.saveColour, testCase.modifiedColour);
end

function test_undo_events_and_trials(testCase)
% Undo also covers events and bad trials, and a new edit clears redo.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
n0 = numel(events(D, 1));
spm_eeg_review_api('addevent', 1, 'Mine', 1);
testCase.pressKey('z', 'control');
testCase.verifyNumElements(events(testCase.state, 1), n0);
testCase.verifyNumElements(testCase.eventLines, n0);
spm_eeg_review_api('badchannels', 1, 1);
testCase.pressKey('y', 'control');           % redo was cleared
testCase.verifyNumElements(events(testCase.state, 1), n0);
D = testCase.makeData('single');
spm_eeg_review(D, 1);
spm_eeg_review_api('badtrials', 6, 1);
testCase.pressKey('z', 'control');
testCase.verifyEqual(badtrials(testCase.state), 3);
lab = cellstr(get(testCase.trialList, 'String'));
testCase.verifyTrue(endsWith(lab{6}, '(not bad)'));
end

function test_closing_asks_to_save(testCase)
% Closing or reopening the reviewer with unsaved changes asks whether to
% save them; nothing is asked without changes.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
spm_eeg_review(D, 1);
testCase.verifyEmpty(testCase.stub.questions);
spm_eeg_review_api('badchannels', 4, 1);
testCase.setStub('questdlg', 'Save');
spm_eeg_review(D, 1);                        % reopen
testCase.verifyNumElements(testCase.stub.questions, 1);
testCase.verifyEqual(badchannels(spm_eeg_load(fullfile(D))), 4);
testCase.verifyEmpty(badchannels(testCase.state));  % D given again
spm_eeg_review_api('badchannels', 6, 1);
testCase.setStub('questdlg', 'Discard');
close(testCase.fig);
testCase.verifyNumElements(testCase.stub.questions, 2);
testCase.verifyEqual(badchannels(spm_eeg_load(fullfile(D))), 4);
end

%-BIDS events and channels files
%--------------------------------------------------------------------------

function test_bids_export_import_round_trip(testCase)
% Events and channel status exported to BIDS tsv files from the info
% tab are read back the same.
D = testCase.makeData('continuous', 'badchannels', [2 9],...
    'eventvalues', 'mixed');
spm_eeg_review(D);
testCase.selectTab('channels');
testCase.setStub('uiputfile', {'sub-01_task-test', [testCase.TmpDir filesep]});
testCase.clickMenu(testCase.table, 'Export events and channels');
base = fullfile(testCase.TmpDir, 'sub-01_task-test');
c = spm_load([base '_channels.tsv']);
testCase.verifyEqual(c.name(:)', chanlabels(D));
testCase.verifyEqual(find(strcmp(c.status, 'bad'))', [2 9]);
testCase.verifyEqual(c.type([1 9 15 21])', {'EEG','MEGMAG','MEGGRAD','EOG'});
e = spm_load([base '_events.tsv']);
ev0 = events(D, 1);
testCase.verifyEqual(sort(e.onset(:))', sort([ev0.time]), 'AbsTol', 1e-9);
% read them back into another file
D2 = testCase.makeData('continuous', 'name', 'other', 'events', false);
spm_eeg_review(D2);
testCase.selectTab('trials');
testCase.verifyEmpty(events(spm_eeg_review_api('data'), 1));
spm_eeg_review_api('importbids', [base '_events.tsv']);
testCase.setStub('uigetfile', {'sub-01_task-test_channels.tsv',...
    [testCase.TmpDir filesep]});
testCase.selectTab('channels');
testCase.clickMenu(testCase.table, 'Import events or channel status');
D3 = spm_eeg_review_api('data');
testCase.verifyEqual(badchannels(D3), [2 9]);
ev = events(D3, 1);
testCase.assertNumElements(ev, numel(ev0));
[~, k] = sort([ev0.time]);
ev0 = ev0(k);
testCase.verifyEqual([ev.time], [ev0.time], 'AbsTol', 1e-9);
for i = 1:numel(ev)
    testCase.verifyEqual(num2str(ev(i).value), num2str(ev0(i).value));
    testCase.verifyEqual(num2str(ev(i).type), num2str(ev0(i).type));
end
end

%-Extra plots in new windows
%--------------------------------------------------------------------------

function test_plot_spectrum(testCase)
% The spectrum window has one line per channel of the tab, peaking at
% the frequency of each channel's sine wave, and clicking a line marks
% the channel bad.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.traces;
hf = testCase.openPlot(h(1), 'Power spectrum');
l = findobj(hf, 'Type', 'line');
testCase.verifyNumElements(l, 8);
c = get(l, {'UserData'});
l1 = l([c{:}] == 1);
testCase.verifyEqual(get(l1,'DisplayName'), 'EEG001');
testCase.click(l1, 'Property', 'ButtonDownFcn');
testCase.verifyEqual(badchannels(spm_eeg_review_api('data')), 1);
testCase.verifyEqual(get(l1, 'LineStyle'), ':');
[h, chan] = testCase.traces;
testCase.verifyEqual(get(h(chan==1), 'LineStyle'), ':');
end

function test_plot_butterfly(testCase)
% The butterfly window shows the data of the window shown.
D = testCase.makeData('continuous');
spm_eeg_review_api('open', D, 1);
spm_eeg_review_api('window', [1 2]);
h  = testCase.traces;
hf = testCase.openPlot(h(1), 'Butterfly plot');
l  = findobj(hf, 'Type', 'line');
testCase.verifyNumElements(l, 8);
c  = get(l, {'UserData'});
l3 = l([c{:}] == 3);
x  = get(l3, 'XData');
testCase.verifyEqual(x([1 end]), [1 2], 'AbsTol', 2/D.fsample);
s  = round((x - D.timeonset)*D.fsample) + 1;
testCase.verifyEqual(get(l3, 'YData'), D(3, s, 1), 'AbsTol', 1e-6);
end

function test_plot_trial_summary(testCase)
% The summary window shows a measure per trial and channel; clicking a
% trial's bar marks it bad.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
h  = testCase.traces;
hf = testCase.openPlot(h(1), 'Trial summary');
im = findobj(hf, 'Type', 'image');
v  = permute(var(D(1:8,:,:), 0, 2), [3 1 2]);
testCase.verifyEqual(get(im, 'CData'), v, 'RelTol', 1e-6);
m  = findobj(hf, 'Tag', 'summaryMeasure');
set(m, 'Value', find(strcmp(get(m,'String'), 'range')));
testCase.click(m);
im = findobj(hf, 'Type', 'image');
r  = permute(max(D(1:8,:,:),[],2) - min(D(1:8,:,:),[],2), [3 1 2]);
testCase.verifyEqual(get(im, 'CData'), r, 'RelTol', 1e-6);
b  = findobj(hf, 'Tag', 'trialBars');
testCase.click(b, 'Property', 'ButtonDownFcn',...
    'EventData', struct('IntersectionPoint', [1 7 0]));
testCase.verifyEqual(badtrials(spm_eeg_review_api('data')), [3 7]);
end

function test_plot_erp_image(testCase)
% The ERP image shows one channel for all trials; clicking a row marks
% the trial bad, and bad trials are crossed.
D = testCase.makeData('single');
spm_eeg_review(D, 1);
[h, chan] = testCase.traces;
hf = testCase.openPlot(h(2), 'ERP image');
im = findobj(hf, 'Tag', 'erpImage');
testCase.verifyEqual(get(im, 'CData'), permute(D(chan(2),:,:), [3 2 1]),...
    'AbsTol', 1e-6);
testCase.verifyEqual(get(findobj(hf,'Tag','badTrialMark'), 'YData'), 3);
testCase.click(im, 'Property', 'ButtonDownFcn',...
    'EventData', struct('IntersectionPoint', [0 5.2 0]));
testCase.verifyEqual(badtrials(spm_eeg_review_api('data')), [3 5]);
testCase.verifyEqual(get(findobj(hf,'Tag','badTrialMark'), 'YData'), [3 5]);
end

function test_plot_menu_items_for_data_type(testCase)
% Trial plots are offered for single-trial data only.
D = testCase.makeData('continuous');
spm_eeg_review(D, 1);
h = testCase.traces;
m = get(h(1), 'UIContextMenu');
set(testCase.fig, 'CurrentObject', h(1));
testCase.runCallback(get(m, 'ContextMenuOpeningFcn'), m, []);
testCase.verifyEqual(char(get(findobj(m,'Tag','plotSpectrum'),'Visible')), 'on');
testCase.verifyEqual(char(get(findobj(m,'Tag','plotSummary'),'Visible')), 'off');
testCase.verifyEqual(char(get(findobj(m,'Tag','plotERPimage'),'Visible')), 'off');
end

end % methods (Test)


methods (Test, TestTags = {'RealData'})

function test_real_epoched_meg(testCase)
% Epoched MEG data from the SPM tests data.
f = fullfile(spm('Dir'),'tests','data','MEEG','spmeeg_MEG_FACES.mat');
testCase.assumeTrue(exist(f,'file') > 0, 'SPM tests data not available.');
spm_eeg_review(spm_eeg_load(f), 2);
testCase.verifyNumElements(testCase.traces, 274);
l = testCase.trialList;
set(l, 'Value', 10);
testCase.click(l);
testCase.verifyEqual(testCase.state.PSD.trials.current, 10);
end

function test_real_continuous_opm(testCase)
% Continuous OPM data from the SPM tests data.
f = fullfile(spm('Dir'),'tests','data','OPM','test_opm.mat');
testCase.assumeTrue(exist(f,'file') > 0, 'SPM tests data not available.');
spm_eeg_review(spm_eeg_load(f), 1);
testCase.selectTab('info');
testCase.selectTab('channels');
testCase.verifySize(get(testCase.table,'Data'), [110 5]);
end

function test_real_inversion(testCase)
% EEG data with an inversion from the SPM tests data.
f = fullfile(spm('Dir'),'tests','data','MEEG','EEG_MMN.mat');
testCase.assumeTrue(exist(f,'file') > 0, 'SPM tests data not available.');
D = spm_eeg_load(f);
testCase.assumeTrue(isfield(D,'inv'), 'No inversion in this file.');
spm_eeg_review(D, 7);
testCase.verifyNotEmpty(...
    findobj(testCase.fig, 'Type', 'patch', 'Tag', 'plotEEG'));
end

end % methods (Test, TestTags = {'RealData'})


%==========================================================================
% Helper methods
%
% Tests only touch the reviewer through these helpers. They find controls
% the way a user does, by tooltip, label or tab title, so that the tests
% keep working when the internals of the reviewer change. Internal state
% is only read here (state, traceAxes, infoText).
%==========================================================================
methods (Access = private)

%-Access to the reviewer
%--------------------------------------------------------------------------

function f = fig(~)
% The SPM Graphics window, where the reviewer lives
f = spm_figure('FindWin','Graphics');
end

function D = state(testCase)
% The meeg object held by the reviewer, including its display state
D = get(testCase.fig, 'UserData');
end

function selectTab(testCase, label)
% Select a tab by its label, as a click would
% Works for main tabs, info sub-tabs and inversion sub-tabs, whether they
% are native uitabs or the pushbuttons drawn by spm_uitab.
h = findobj(testCase.fig, 'Type', 'uitab', 'Title', label);
if ~isempty(h)
    tg  = get(h(1), 'Parent');
    old = get(tg, 'SelectedTab');
    set(tg, 'SelectedTab', h(1));
    evt = struct('OldValue', old, 'NewValue', h(1));
    testCase.runCallback(get(tg, 'SelectionChangedFcn'), tg, evt);
    return
end
h = findobj(testCase.fig, 'Style', 'pushbutton', 'String', label);
testCase.assertNotEmpty(h, sprintf('No tab labelled "%s".', label));
testCase.click(h(1));
end

function h = button(testCase, tooltip)
% The control with the given tooltip (empty if there is none)
h = findobj(testCase.fig, 'TooltipString', tooltip);
if numel(h) > 1, h = h(1); end
end

function h = addEventButton(testCase)
h = testCase.button(['Add event to current selection (1 mouse click)',...
    ' - right-click to mark a bad segment']);
end

function tf = isEnabled(testCase, tooltip)
% Whether the control with the given tooltip is enabled
tf = strcmp(get(testCase.button(tooltip), 'Enable'), 'on');
end

function h = radio(testCase, label)
% The 'standard' or 'scalp' display radio button (empty if absent)
h = findobj(testCase.fig, 'Style', 'radiobutton', 'String', label);
end

function tf = hasText(testCase, str)
% Whether a control of the reviewer shows exactly this text
tf = ~isempty(findobj(testCase.fig, 'String', str));
end

function ax = traceAxes(testCase)
% The main axes of the standard (stacked traces) display
R  = testCase.state;
ax = R.PSD.handles.axes(1);
end

function [h, chan] = traces(testCase)
% Channel traces of the standard display, sorted by channel index
% A trace is a line with the channel context menu. The channel is read
% from that menu, as the user would see it after a right click.
h    = findobj(testCase.traceAxes, 'Type', 'line');
chan = zeros(1, 0);
keep = false(size(h));
for i = 1:numel(h)
    m = get(h(i), 'UIContextMenu');
    if isempty(m) || ~strcmp(get(m, 'Tag'), 'channelMenu'), continue; end
    set(testCase.fig, 'CurrentObject', h(i));
    testCase.runCallback(get(m, 'ContextMenuOpeningFcn'), m, []);
    lab = get(findobj(m, 'Tag', 'channelInfo'), 'Label');
    keep(i) = true;
    chan(end+1) = sscanf(lab, 'channel %d'); %#ok<AGROW>
end
h = h(keep);
[chan, i] = sort(chan);
h = h(i);
end

function h = eventLines(testCase)
% Event markers: lines whose context menu has an '--- EVENT' header
h = findobj(testCase.fig, 'Type', 'line');
keep = false(size(h));
for i = 1:numel(h)
    m = get(h(i), 'UIContextMenu');
    if isempty(m), continue; end
    keep(i) = ~isempty(findobj(m, '-regexp', 'Label', '^--- EVENT'));
end
h = h(keep);
end

function x = eventSamples(testCase)
% Positions (in samples) of the drawn event lines
h = testCase.eventLines;
x = arrayfun(@(l) mean(get(l,'XData')), h)';
end

function ax = scalpAxes(testCase)
% Per-channel axes of the scalp display, in the order of the channels
% Their UserData is the channel's position in the list of channels of the
% current tab.
ax = findobj(testCase.fig, 'Type', 'axes', 'Tag', 'plotEEG');
u  = get(ax, {'UserData'});
keep = cellfun(@(x) isnumeric(x) && isscalar(x) && x > 0, u);
ax = ax(keep);
[~, i] = sort([u{keep}]);
ax = ax(i);
end

function x = xlim(testCase)
% Displayed time window, in samples
x = get(testCase.traceAxes, 'XLim');
end

function s = slider(testCase)
% The time slider (standard display or source tab)
s = findobj(testCase.fig, 'Style','slider', 'TooltipString','Scroll data');
s = s(1);
end

function l = trialList(testCase)
% The list of trials (epoched data)
l = findobj(testCase.fig, 'Style', 'listbox');
end

function hf = openPlot(testCase, h, label)
% Open an extra plot from the channel menu of h; returns its window
old = findobj(groot, 'Tag', 'spm_eeg_review_plot');
testCase.clickMenu(h, label);
hf = setdiff(findobj(groot, 'Tag', 'spm_eeg_review_plot'), old);
testCase.assertNumElements(hf, 1);
end

function selectRow(testCase, t, row)
% Select a cell of row in table t, as a click would
evt = struct('Indices', [row 1], 'Source', t);
testCase.runCallback(get(t, 'CellSelectionCallback'), t, evt);
end

function t = table(testCase)
% The table of the info tab (there must be exactly one)
t = findobj(testCase.fig, 'Type', 'uitable');
testCase.assertNumElements(t, 1);
end

function txt = infoText(testCase)
% Lines of the information text (info tab or source tab)
R   = testCase.state;
txt = cellstr(get(R.PSD.handles.infoText, 'String'));
end

function c = saveColour(testCase)
% Background colour of the SAVE button, which turns red when D changed
c = get(findobj(testCase.fig,'String','SAVE'), 'BackgroundColor');
end

function c = unmodifiedColour(~)
c = [0.8314 0.8157 0.7843];
end

function c = modifiedColour(~)
c = [1 0.5 0.5];
end

%-Simulated user interaction
%--------------------------------------------------------------------------

function click(testCase, h, varargin)
% Run the callback of a graphics object, as a mouse click would
% FORMAT testCase.click(h, 'name', value, ...)
% h               - the object clicked (button, list, slider, menu item)
% 'Property'      - callback property to run [default: 'Callback', or
%                   'MenuSelectedFcn' for menu items]
% 'CurrentObject' - object returned by gco [default: h]. For a context
%                   menu item, this is the object that was right-clicked.
% 'EventData'     - event data passed to the callback [default: []], e.g.
%                   struct('IntersectionPoint',[x y 0]) for a mouse click
%                   on a plot
%
% Callbacks that call gco or gcbo get the right objects through the stubs
% (see writeStubs), because MATLAB's CallbackObject can't be set.
o = struct('Property', '', 'CurrentObject', h, 'EventData', []);
for i = 1:2:numel(varargin), o.(varargin{i}) = varargin{i+1}; end
testCase.assertNotEmpty(h, 'Control not found.');
testCase.assertNumElements(h, 1);
if isempty(o.Property)
    if isprop(h, 'MenuSelectedFcn')
        o.Property = 'MenuSelectedFcn';
    else
        o.Property = 'Callback';
    end
end

%-Make the clicked object's figure current, as MATLAB does on a click
f = ancestor(o.CurrentObject, 'figure');
set(groot, 'CurrentFigure', f);
if ~isequal(o.CurrentObject, f)
    set(f, 'CurrentObject', o.CurrentObject);
end

%-Tell the gco and gcbo stubs which objects to return, until we're done
s      = testCase.stub;
s.gco  = o.CurrentObject;
s.gcbo = h;
setappdata(groot, testCase.StubKey, s);
c = onCleanup(@() testCase.clearCallbackObjects);

testCase.runCallback(get(h, o.Property), h, o.EventData);
drawnow;
end

function pressKey(testCase, key, varargin)
% Press a key in the reviewer's window, with modifiers, e.g. 'control'
cb = get(testCase.fig, 'WindowKeyPressFcn');
testCase.assertNotEmpty(cb, 'The window has no keyboard callback.');
cb(testCase.fig, struct('Key', key, 'Modifier', {varargin}));
drawnow;
end

function clickMenu(testCase, h, label)
% Choose the context menu item of object h whose label starts with label
% As with a right click, h becomes the figure's current object and the
% menu's ContextMenuOpeningFcn runs before an item is chosen.
testCase.assertNumElements(h, 1);
m = get(h, 'UIContextMenu');
testCase.assertNotEmpty(m, 'Object has no context menu.');
set(ancestor(h, 'figure'), 'CurrentObject', h);
testCase.runCallback(get(m, 'ContextMenuOpeningFcn'), m, []);
items = findobj(m, 'Type', 'uimenu');
k = find(startsWith(cellstr(get(items, 'Label')), label), 1);
testCase.assertNotEmpty(k, sprintf('No menu item "%s".', label));
testCase.click(items(k), 'CurrentObject', h);
end

function runCallback(~, cb, h, evt)
% Run a callback given in any of the forms MATLAB accepts
if isempty(cb)
    return
elseif ischar(cb)
    evalin('base', cb);              % string callbacks run in the base
elseif isa(cb, 'function_handle')
    if nargin(cb) == 0
        cb();
    else
        cb(h, evt);
    end
elseif iscell(cb)
    cb{1}(h, evt, cb{2:end});        % {@fun, extra arguments...}
end
end

%-Answers of the stubs of interactive functions
%--------------------------------------------------------------------------
% The stubs (see writeStubs) read what to return from a struct stored as
% application data of the root object (fields: see emptyStub). A test sets
% the answers it needs before clicking, for example:
%   testCase.setStub('inputdlg', {'type'; '1'; '2.5'; '0'});

function s = stub(testCase)
s = getappdata(groot, testCase.StubKey);
end

function setStub(testCase, name, value)
% Set the value returned by the stub of an interactive function
s = testCase.stub;
s.(name) = value;
setappdata(groot, testCase.StubKey, s);
end

function clearCallbackObjects(testCase)
% Make the gco and gcbo stubs behave like MATLAB again
if isappdata(groot, testCase.StubKey)
    s      = testCase.stub;
    s.gco  = [];
    s.gcbo = [];
    setappdata(groot, testCase.StubKey, s);
end
end

%-Synthetic data
%--------------------------------------------------------------------------

function D = makeData(testCase, kind, varargin)
% Create a small M/EEG dataset in the test's temporary folder
% FORMAT D = testCase.makeData(kind, 'name', value, ...)
% kind          - 'continuous': 1 trial of 20 s at 250 Hz, 10 events
%                 'single'    : 12 epochs of 101 samples, 2 conditions,
%                               one event per trial, trial 3 bad
%                 'evoked'    : 2 averages of 5 trials each
%                 'tf'        : 3 time-frequency averages, 5 frequencies
% Options:
% 'name'        - file name, without extension [default: kind]
% 'nsamples'    - number of samples per trial [default: see above]
% 'types'       - 'all', or 'noMEG' for no magnetometers [default: 'all']
% 'events'      - add events to continuous data [default: true]
% 'nevents'     - number of events in continuous data [default: 10]
% 'eventvalues' - 'numeric', or 'mixed' to add a text and an empty value
% 'badchannels' - indices of channels to mark bad [default: none]
% 'inv'         - number of dummy imaging inversions, 0-3 [default: 0]
% 'history'     - add two history entries [default: false]
%
% D             - meeg object, saved and loaded back from disk
%
% There are 23 channels: 8 EEG, 6 MEGMAG, 4 MEGPLANAR, 2 MEGCOMB and
% 3 others (EOG, ECG, Other), in that order. EEG and MEG channels have 2D
% positions, and EEG channels also have 3D sensor positions.
o = struct('name', kind, 'nsamples', [], 'types', 'all',...
    'events', true, 'nevents', 10, 'eventvalues', 'numeric',...
    'badchannels', [],...
    'inv', 0, 'history', false);
for i = 1:2:numel(varargin), o.(varargin{i}) = varargin{i+1}; end

%-Channels
%--------------------------------------------------------------------------
lab = [test_spm_eeg_review.labels('EEG', 8),...
    test_spm_eeg_review.labels('MAG', 6),...
    test_spm_eeg_review.labels('PLN', 4),...
    test_spm_eeg_review.labels('CMB', 2),...
    {'VEOG','ECG','TRIG'}];
typ = [repmat({'EEG'},1,8), repmat({'MEGMAG'},1,6),...
    repmat({'MEGPLANAR'},1,4), repmat({'MEGCOMB'},1,2),...
    {'EOG','ECG','Other'}];
unt = [repmat({'uV'},1,8), repmat({'fT'},1,6), repmat({'fT/mm'},1,6),...
    {'uV','uV','V'}];
if strcmp(o.types, 'noMEG')
    keep = ~strcmp(typ, 'MEGMAG');
    lab  = lab(keep); typ = typ(keep); unt = unt(keep);
end
nc = numel(lab);

%-Dimensions
%--------------------------------------------------------------------------
fs = 250;                            % sampling frequency (Hz)
switch kind
    case 'continuous'
        ns = 5000; nt = 1;  t0 = 0;
    case 'single'
        ns = 101;  nt = 12; t0 = -0.1;
    case 'evoked'
        ns = 101;  nt = 2;  t0 = -0.1;
    case 'tf'
        ns = 51;   nt = 3;  t0 = -0.1; nf = 5;
end
if ~isempty(o.nsamples), ns = o.nsamples; end

%-Header and empty data file
%--------------------------------------------------------------------------
if strcmp(kind, 'tf')
    D = meeg(nc, nf, ns, nt);
    D = frequencies(D, ':', 8:2:(8+2*(nf-1)));
else
    D = meeg(nc, ns, nt);
end
D = fsample(D, fs);
D = timeonset(D, t0);
D = fname(D, [o.name '.mat']);
D = path(D, testCase.TmpDir);
D = chanlabels(D, 1:nc, lab);
D = chantype(D, 1:nc, typ);
D = units(D, 1:nc, unt);
if strcmp(kind, 'continuous')
    % Other types are set once the conditions exist: until then, meeg's
    % checks would turn 'evoked' back into 'single'.
    D = type(D, kind);
end
D = blank(D);

%-Data: one sinusoid per channel, whose frequency and amplitude grow with
% the channel index and whose phase changes with the trial, plus noise
%--------------------------------------------------------------------------
rng(0);
t = (0:ns-1)/fs + t0;
for k = 1:nt
    if strcmp(kind, 'tf')
        D(:,:,:,k) = abs(randn(nc, nf, ns)) + k;
    else
        y = zeros(nc, ns);
        for c = 1:nc
            y(c,:) = c * sin(2*pi*(3+c)*t + k) + 0.1*randn(1,ns);
        end
        D(:,:,k) = y;
    end
end

%-Sensor positions: EEG on a 4x2 grid, MEG along a wave
%--------------------------------------------------------------------------
eeg = find(strcmp(typ, 'EEG'));
[gx, gy] = meshgrid(linspace(0.1,0.9,4), linspace(0.2,0.8,2));
D   = coor2D(D, eeg, [gx(:)'; gy(:)']);
meg = find(startsWith(typ, 'MEG'));
xy  = [linspace(0.1,0.9,numel(meg)); 0.5 + 0.3*sin(1:numel(meg))];
D   = coor2D(D, meg, xy);
elec         = [];
elec.label   = lab(eeg)';
elec.elecpos = [gx(:)*100-50, gy(:)*100-50, 60*ones(numel(eeg),1)];
elec.chanpos = elec.elecpos;
elec.unit    = 'mm';
elec.type    = 'eeg';
D = sensors(D, 'EEG', elec);

%-Trials and events
%--------------------------------------------------------------------------
switch kind
    case 'continuous'
        if o.events
            % Events evenly spread (every 1.8 s by default), with values
            % alternating 1 and 2
            n   = o.nevents;
            val = num2cell(1 + mod(0:n-1, 2));
            if strcmp(o.eventvalues, 'mixed')
                val(3) = {'S 3'};
                val(6) = {[]};
            end
            ev = struct('type', 'trig', 'value', val,...
                'time', num2cell((1:n)*18/n), 'duration', 0, 'offset', 0);
            D = events(D, 1, ev);
        end
    case 'single'
        % Trials alternate between the two conditions, and each has one
        % event at time 0
        cond = repmat({'faces','houses'}, 1, nt/2);
        D = conditions(D, 1:nt, cond);
        for k = 1:nt
            D  = trialonset(D, k, 2*k);
            ev = struct('type', 'trig', 'value', 1+mod(k-1,2),...
                'time', 2*k-t0, 'duration', 0, 'offset', 0);
            D  = events(D, k, ev);
        end
        D = badtrials(D, 3, 1);
        D = type(D, 'single');
    case {'evoked','tf'}
        cond = {'faces','houses','cars'};
        D = conditions(D, 1:nt, cond(1:nt));
        D = repl(D, 1:nt, 5*ones(1,nt));
        D = type(D, 'evoked');
end

if ~isempty(o.badchannels)
    D = badchannels(D, o.badchannels, 1);
end

%-Source reconstructions: random imaging solutions on a small sphere
%--------------------------------------------------------------------------
% Only the fields the reviewer reads are filled in. J has one entry per
% condition, as in SPM, and the free energies differ so that the model
% comparison plot has something to show.
if o.inv
    m   = spm_mesh_sphere(2);
    Nd  = size(m.vertices, 1);       % number of dipoles
    pst = 1000 * time(D);            % peri-stimulus time (ms)
    nm  = 3;                         % number of temporal modes
    lab = {'inv A','inv B','inv C'};
    inv = cell(1, o.inv);
    for i = 1:o.inv
        inverse          = struct();
        inverse.type     = 'GS';
        inverse.Nd       = Nd;
        inverse.Is       = 1:Nd;
        inverse.pst      = pst;
        inverse.T        = randn(numel(pst), nm);
        inverse.J        = cell(1, numel(D.condlist));
        for c = 1:numel(D.condlist)
            inverse.J{c} = randn(Nd, nm);
        end
        inverse.F        = -100 * i;
        inverse.R2       = 95;
        inverse.ID       = 1;
        inverse.woi      = [pst(1) pst(end)];
        inverse.Han      = 1;
        inverse.lpf      = 0;
        inverse.hpf      = 48;
        inverse.xyz      = zeros(1,3);
        inverse.rad      = 1;
        inverse.modality = 'EEG';
        inv{i}.method    = 'Imaging';
        inv{i}.inverse   = inverse;
        inv{i}.comment   = lab(i);
        inv{i}.date      = char('15-Dec-2026', '13:00:00');
        inv{i}.mesh.tess_mni.vert = m.vertices * 70;
        inv{i}.mesh.tess_mni.face = m.faces;
    end
    D.inv = inv;
    D.val = 1;
end

%-History: conversion, then filtering
%--------------------------------------------------------------------------
if o.history
    S = struct('dataset', fullfile(testCase.TmpDir,'raw.bdf'),...
        'outfile', 'raw', 'mode', 'continuous');
    D = history(D, 'spm_eeg_convert', S);
    S = struct('D', fullfile(testCase.TmpDir,'raw.mat'),...
        'band', 'low', 'freq', 30, 'prefix', 'f');
    D = history(D, 'spm_eeg_filter', S);
end

save(D);
D = spm_eeg_load(fullfile(D));
end

end % methods (Access = private)


methods (Static, Access = private)

function D = addMontage(D, keepothers)
% Switch on an online montage: a bipolar chain of the 8 EEG channels
% FORMAT D = test_spm_eeg_review.addMontage(D, keepothers)
% keepothers    - keep (1) or discard (0) the channels not in the montage
lab = D.chanlabels(D.indchantype('EEG'));
mont.labelorg = lab(:);
mont.labelnew = strcat(lab(1:7), '-', lab(2:8))';
mont.tra      = [eye(7) zeros(7,1)] - [zeros(7,1) eye(7)];
mont.name     = 'bipolar';
S = struct('D', D, 'montage', mont, 'mode', 'switch',...
    'keepothers', keepothers, 'updatehistory', 0);
D = spm_eeg_montage(S);
end

function c = labels(prefix, n)
% Channel labels <prefix>001, <prefix>002, ..., <prefix><n>
c = arrayfun(@(i) sprintf('%s%03d', prefix, i), 1:n,...
    'UniformOutput', false);
end

function s = emptyStub
% Default answers of the stubs (see writeStubs)
% ginput    - [x y] of the click (x in samples)
% inputdlg  - cell array of answers ({} means cancelled)
% uiputfile - {filename, pathname} ({0, 0} means cancelled)
% uigetfile - {filename, pathname} ({0, 0} means cancelled)
% questdlg  - button pressed [default: 'Discard']
% questions - questions asked so far (filled in by the questdlg stub)
% msgbox    - messages shown so far (filled in by the stub)
% gco, gcbo - objects returned by gco and gcbo during a click
s = struct('ginput', [1 0], 'inputdlg', {{}}, 'uiputfile', {{0, 0}},...
    'uigetfile', {{0, 0}},...
    'questdlg', 'Discard', 'questions', {{}},...
    'msgbox', {{}}, 'gco', [], 'gcbo', []);
end

function writeStubs(d)
% Write test versions of interactive MATLAB functions into folder d
% The folder is put at the top of the path while the tests run, so these
% shadow the MATLAB functions of the same names. They never wait for the
% user, which would hang a test run.
key = test_spm_eeg_review.StubKey;
rd  = ['s = getappdata(groot,''' key ''');'];   % read the answers
src = struct();

src.ginput = {
    'function varargout = ginput(varargin)'
    '% Test stub: return the click set with setStub(''ginput'',[x y])'
    rd
    'xy = s.ginput;'
    'varargout = {xy(:,1), xy(:,2), ones(size(xy,1),1)};'
    'varargout = varargout(1:max(nargout,1));'
    };

src.inputdlg = {
    'function answer = inputdlg(varargin)'
    '% Test stub: return the answers set with setStub(''inputdlg'',...)'
    rd
    'answer = s.inputdlg;'
    };

src.uiputfile = {
    'function varargout = uiputfile(varargin)'
    '% Test stub: return the file set with setStub(''uiputfile'',...)'
    rd
    'varargout = s.uiputfile;'
    'varargout{3} = 1;'
    };

src.uigetfile = {
    'function varargout = uigetfile(varargin)'
    '% Test stub: return the file set with setStub(''uigetfile'',...)'
    rd
    'varargout = s.uigetfile;'
    'varargout{3} = 1;'
    };

src.listdlg = {
    'function [sel, ok] = listdlg(varargin)'
    '% Test stub: select every item of the list'
    'i = find(strcmpi(varargin, ''ListString''), 1);'
    'sel = 1:numel(varargin{i+1});'
    'ok = 1;'
    };

src.questdlg = {
    'function a = questdlg(varargin)'
    '% Test stub: record the question, press the button set with'
    '% setStub(''questdlg'',...) (''Discard'' once the test is over)'
    rd
    'if isempty(s), a = ''Discard''; return; end'
    's.questions{end+1} = varargin{1};'
    ['setappdata(groot,''' key ''',s);']
    'a = s.questdlg;'
    };

src.msgbox = {
    'function h = msgbox(varargin)'
    '% Test stub: record the message instead of showing it'
    rd
    's.msgbox{end+1} = varargin{1};'
    ['setappdata(groot,''' key ''',s);']
    'h = [];'
    };

src.gco = {
    'function h = gco(varargin)'
    '% Test stub: the object set by the test''s click, else as MATLAB'
    rd
    'if ~isempty(s) && ~isempty(s.gco) && isgraphics(s.gco)'
    '    h = s.gco;'
    'elseif nargin'
    '    h = get(varargin{1},''CurrentObject'');'
    'else'
    '    f = get(groot,''CurrentFigure'');'
    '    if isempty(f), h = []; else, h = get(f,''CurrentObject''); end'
    'end'
    };

% gcbo uses MATLAB's own callback object when there is one, for example a
% figure's CloseRequestFcn run by close() during a test click.
src.gcbo = {
    'function [h, f] = gcbo'
    '% Test stub: the object set by the test''s click, else as MATLAB'
    rd
    'h = get(groot,''CallbackObject'');'
    'if isempty(h) && ~isempty(s) && ~isempty(s.gcbo) && isgraphics(s.gcbo)'
    '    h = s.gcbo;'
    'end'
    'f = ancestor(h,''figure'');'
    };

fn = fieldnames(src);
for i = 1:numel(fn)
    fid = fopen(fullfile(d, [fn{i} '.m']), 'wt');
    fprintf(fid, '%s\n', src.(fn{i}){:});
    fclose(fid);
end
end

end % methods (Static, Access = private)

end % classdef
