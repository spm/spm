function spm_eeg_review(D,flag,inv)
% General review (display) of SPM meeg object
% FORMAT spm_eeg_review(D,flags,inv)
%
% INPUT:
% D      - meeg object
% flag   - switch to any of the displays (optional)
% inv    - which source reconstruction to display (when called from
% spm_eeg_inv_imag_api.m)
%__________________________________________________________________________

% Jean Daunizeau
% Copyright (C) 2008-2026 Department of Imaging Neuroscience


if nargin == 0
    [D, sts] = spm_select(1, 'mat$', 'Select M/EEG mat file');
    if ~sts, return; end
    D = spm_eeg_load(D);
end

%-- Initialize SPM figure
% (clearing it closes a reviewer already open, which offers to save its
% unsaved changes)
D.PSD.handles.hfig = spm_figure('GetWin','Graphics');
spm_clf(D.PSD.handles.hfig);
if isappdata(D.PSD.handles.hfig,'reviewUndo')
    rmappdata(D.PSD.handles.hfig,'reviewUndo');
end
% Get default SPM graphics options --> revert back to defaults
D.PSD.SPMdefaults.col = get(D.PSD.handles.hfig,'colormap');
D.PSD.SPMdefaults.renderer = get(D.PSD.handles.hfig,'renderer');

%-- Create default userdata structure
if nargin < 2 || isempty(flag) || ~ismember(flag,1:7)
    flag = 6;                         % info tab
end
if nargin > 2
    D.PSD.source.VIZU.current = inv;
end
[D] = PSD_initUD(D);
if ~strcmp(transformtype(D),'time') %
    D.PSD.type = 'epoched';
    D.PSD.trials.current = 1;
    D.PSD.VIZU.type = 2;
end

%-- Create figure uitabs
labels = {'EEG', 'MEG', 'MPLANAR', 'MCOMB', 'OTHER','info','source'};
callbacks = {'spm_eeg_review_callbacks(''visu'',''main'',''eeg'')',...
    'spm_eeg_review_callbacks(''visu'',''main'',''meg'')',...
    'spm_eeg_review_callbacks(''visu'',''main'',''megplanar'')',...
    'spm_eeg_review_callbacks(''visu'',''main'',''megcomb'')',...
    'spm_eeg_review_callbacks(''visu'',''main'',''other'')',...
    'spm_eeg_review_callbacks(''visu'',''main'',''info'')',...
    'spm_eeg_review_callbacks(''visu'',''main'',''source'')'};
[h] = spm_uitab(D.PSD.handles.hfig,labels,callbacks,[],flag);
D.PSD.handles.tabs = h;

% Add prepare and SAVE buttons
object.type = 'buttons';
object.list = 1;
D = spm_eeg_review_uis(D,object);
set(D.PSD.handles.BUTTONS.pop1,...
    'deletefcn',@back2defaults)

%-- Keyboard and mouse wheel navigation, and title for unsaved changes
if ~isappdata(D.PSD.handles.hfig,'reviewFigureName')
    setappdata(D.PSD.handles.hfig,'reviewFigureName',...
        get(D.PSD.handles.hfig,'Name'));
end
set(D.PSD.handles.hfig,...
    'WindowKeyPressFcn',@(h,evt) spm_eeg_review_callbacks('key',evt),...
    'WindowScrollWheelFcn',@(h,evt) spm_eeg_review_callbacks('wheel',evt));

%-- Attach userdata to SPM graphics window
Dtmp = rmfield(D,'PSD');
D.PSD.D0 = Dtmp;
set(D.PSD.handles.hfig,...
    'units','normalized',...
    'color',[1 1 1],...
    'userdata',D);

set(D.PSD.handles.hfig,'renderer','opengl');

tabs = {'eeg','meg','megplanar','megcomb','other','info','source'};
try
    spm_eeg_review_callbacks('visu','main',tabs{flag})
catch err
    % show the info tab instead, and say why
    warning('spm_eeg_review:display',...
        'Could not show the %s tab (%s): showing the info tab.',...
        tabs{flag},err.message);
    spm_eeg_review_callbacks('visu','main','info')
end


%% Revert graphical properties of SPM figure back to normal
function back2defaults(~,~)
% Run when the reviewer is closed (its window is cleared or closed)
hf = spm_figure('FindWin','Graphics');
D = get(hf,'userdata');
askToSave(D);
if isappdata(hf,'reviewUndo')
    rmappdata(hf,'reviewUndo');
end
set(hf,'WindowKeyPressFcn','','WindowScrollWheelFcn','');
if isappdata(hf,'reviewFigureName')
    set(hf,'Name',getappdata(hf,'reviewFigureName'));
    rmappdata(hf,'reviewFigureName');
end
if isa(D,'meeg') && isfield(D,'PSD') && isstruct(D.PSD) && ...
        isfield(D.PSD,'SPMdefaults')
    set(hf,'colormap',D.PSD.SPMdefaults.col);
    set(hf,'renderer',D.PSD.SPMdefaults.renderer);
end


%% Offer to save unsaved changes when the reviewer closes
function askToSave(D)
% The question is not asked in MATLAB sessions started with -batch, where
% no one could answer it, unless the appdata 'spm_eeg_review_prompt' of
% the root object is set (as the tests do). It is not asked either when
% the reviewer reopens itself with its changes (appdata
% 'reviewNoSavePrompt' of the Graphics window, set by the OK button of
% "Prepare SPM file").
hf = spm_figure('FindWin','Graphics');
if isappdata(hf,'reviewNoSavePrompt')
    rmappdata(hf,'reviewNoSavePrompt');
    return
end
if ~isa(D,'meeg') || ~isfield(D,'PSD') || ~isstruct(D.PSD) || ...
        ~isfield(D.PSD,'D0')
    return
end
if isequaln(history(rmfield(D,'PSD'),1,2,3), history(D.PSD.D0,1,2,3))
    return
end
if batchStartupOptionUsed && ~isappdata(groot,'spm_eeg_review_prompt')
    return
end
a = questdlg(['The data reviewed have changes that are not saved. ',...
    'Save them to ',fname(D),'?'],'M/EEG review','Save','Discard','Save');
if strcmp(a,'Save')
    save(rmfield(D,'PSD'));
end


%% initialization of the userdata structure
function [D] = PSD_initUD(D)
% This function initializes the userdata structure.

%-- Initialize time window basic info --%
D.PSD.VIZU.xlim = [1,min([5e2,nsamples(D)])];
D.PSD.VIZU.info = 4; % show history
D.PSD.VIZU.fromTab = [];


%-- Initialize trials info --%
switch D.type

    %------ before epoching -----%

    case 'continuous'
        D.PSD.type = 'continuous';
        if ntrials(D) && ~isempty(events(D,1))
            Events = events(D);
            Nevents = length(Events);
            for i =1:Nevents
                if isempty(Events(i).duration)
                    Events(i).duration = 0;
                end
                if isempty(Events(i).value)
                    Events(i).value = '0';
                end
                if isempty(Events(i).type)
                    Events(i).type = '0';
                end
                if ~ischar(Events(i).value)
                    Events(i).value = num2str(Events(i).value);
                end
                if ~ischar(Events(i).type)
                    Events(i).type = num2str(Events(i).type);
                end
            end
        end
        D.PSD.VIZU.type = 1;

        %------ after epoching -----%

    case 'single'
        D.PSD.type = 'epoched';
        nTrials = D.ntrials;
        D.PSD.trials.TrLabels = cell(nTrials,1);
        bTrials = badtrials(D);
        for i = 1:nTrials
            if any(i==bTrials)
                str = ' (bad)';
            else
                str = ' (not bad)';
            end
            D.PSD.trials.TrLabels{i} = [...
                'Trial ',num2str(i),': ',char(conditions(D,i)) ,str];
        end
        D.PSD.trials.current = 1;
        D.PSD.VIZU.type = 1;
    case {'evoked','grandmean'}
        D.PSD.type = 'epoched';
        nTrials = D.ntrials;
        D.PSD.trials.TrLabels = cell(nTrials,1);
        for i = 1:nTrials
            D.PSD.trials.TrLabels{i} = [...
                'Trial ',num2str(i),' (average of ',...
                num2str(repl(D,i)),' events): ',...
                char(conditions(D,i))];
            D = events(D,i,[]);
        end
        D.PSD.trials.current = 1;
        D.PSD.VIZU.type = 1;
end

%-- Initialize channel info --%
nc = D.nchannels;
D.PSD.EEG.I  = indchantype(D,'EEG');
D.PSD.MEG.I  = sort(indchantype(D,'MEG'));
D.PSD.MEGPLANAR.I  = indchantype(D,'MEGPLANAR');
D.PSD.MEGCOMB.I  = indchantype(D,'MEGCOMB');
D.PSD.other.I = setdiff(1:nc, ...
    [D.PSD.EEG.I(:);D.PSD.MEG.I(:);D.PSD.MEGPLANAR.I(:);...
    D.PSD.MEGCOMB.I(:)]);
%-- Get basic display variables (data range, offset,...)
for f = {'EEG','MEG','MEGPLANAR','MEGCOMB','other'}
    if isempty(D.PSD.(f{1}).I)
        D.PSD.(f{1}).VIZU = [];
    else
        set(D.PSD.handles.hfig,'userdata',D);
        D.PSD.(f{1}).VIZU = spm_eeg_review_callbacks('get','VIZU',...
            D.PSD.(f{1}).I);
    end
end


%-- Initialize inverse field info --%
if isfield(D,'inv') && ~isempty(D.inv)
    isInv = zeros(length(D.inv),1);
    for i=1:length(D.inv)
        if isfield(D.inv{i},'inverse') && ...
                isfield(D.inv{i}, 'method') && ...
                strcmp(D.inv{i}.method,'Imaging')
            isInv(i) = 1;
        end
    end
    isInv = find(isInv);
    Ninv = length(isInv);
    if Ninv>=1
        labels = cell(Ninv,1);
        callbacks = cell(Ninv,1);
        F  = zeros(Ninv,1);
        ID = zeros(Ninv,1);
        pst = [];
        for i=1:Ninv
            if ~isfield(D.inv{isInv(i)},'comment')
                D.inv{isInv(i)}.comment{1} = num2str(i);
            end
            if ~isfield(D.inv{isInv(i)},'date')
                D.inv{isInv(i)}.date(1,:) = '?';
                D.inv{isInv(i)}.date(2,:) = ' ';
            end
            if isfield(D.inv{isInv(i)}.inverse,'R2') ...
                    && isnan(D.inv{isInv(i)}.inverse.R2)
                D.inv{isInv(i)}.inverse.R2 = [];
            end
            if isfield(D.inv{isInv(i)}.inverse, 'ID')
                ID(i) = D.inv{isInv(i)}.inverse.ID;
            else
                ID(i) = nan;
            end
            labels{i} = [D.inv{isInv(i)}.comment{1}];
            callbacks{i} = sprintf(...
                'spm_eeg_review_callbacks(''visu'',''inv'',%d)',i);
            if isfield(D.inv{isInv(i)}.inverse,'F') && ...
                    isfield(D.inv{isInv(i)}.inverse,'pst')
                F(i) = D.inv{isInv(i)}.inverse.F;
                pst = [pst;D.inv{isInv(i)}.inverse.pst(:)]; %#ok<AGROW>
            end
        end
        if isempty(pst)
            Ninv = 0;
        else
            pst = unique(pst);
        end
    end
else
    Ninv = 0;
end
if Ninv >= 1
    if ~isfield(D.PSD,'source') || ~isfield(D.PSD.source,'VIZU') || ...
            ~isfield(D.PSD.source.VIZU,'current') || ...
            D.PSD.source.VIZU.current > Ninv
        D.PSD.source.VIZU.current = 1;
    end
    D.PSD.source.VIZU.isInv = isInv;
    D.PSD.source.VIZU.pst = pst;
    D.PSD.source.VIZU.F = F;
    D.PSD.source.VIZU.ID = ID;
    D.PSD.source.VIZU.labels = labels;
    D.PSD.source.VIZU.callbacks = callbacks;
    D.PSD.source.VIZU.timeCourses = 1;
else
    D.PSD.source.VIZU.current = 0;
    D.PSD.source.VIZU.isInv = [];
    D.PSD.source.VIZU.pst = [];
    D.PSD.source.VIZU.F = [];
    D.PSD.source.VIZU.labels = [];
    D.PSD.source.VIZU.callbacks = [];
    D.PSD.source.VIZU.timeCourses = [];
end
