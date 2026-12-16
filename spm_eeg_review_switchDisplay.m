function [D] = spm_eeg_review_switchDisplay(D)
% Switch between displays in the M/EEG Review facility
%__________________________________________________________________________

% Jean Daunizeau
% Copyright (C) 2008-2026 Department of Imaging Neuroscience


if isfield(D.PSD.handles,'PLOT')    % only if already displayed
    D.PSD.handles = rmfield(D.PSD.handles,'PLOT');
end


switch D.PSD.VIZU.modality

    case 'source'
        delete(findobj(D.PSD.handles.hfig,'tag','plotEEG'));
        [D] = visuRecon(D);

    case 'info'

        [D] = DataInfo(D);
        set(D.PSD.handles.hfig,'userdata',D)

    otherwise % plot data (EEG/MEG/OTHER)

        xl = D.PSD.VIZU.xlim;
        if numel(xl) ~= 2 || xl(1) < 1 || xl(2) > D.nsamples || ...
                xl(1) >= xl(2)
            D.PSD.VIZU.xlim = [1,min([5e2,D.nsamples])];
        end
        switch  D.PSD.VIZU.type

            case 1
                delete(findobj(D.PSD.handles.hfig,'tag','plotEEG'))
                [D] = standardData(D);

            case 2
                delete(findobj(D.PSD.handles.hfig,'tag','plotEEG'))
                [D] = scalpData(D);

        end

end


%==========================================================================
% Standard EEG/MEG data plot
%==========================================================================
function [D] = standardData(D)

I = D.PSD.(modalityField(D.PSD.VIZU.modality)).I;
if strcmp(D.PSD.VIZU.modality,'other')
    scb = [];   % no scalp interpolation button
else
    scb = 6;
end

if isempty(I)

    uicontrol('style','text',...
        'units','normalized','Position',[0.14 0.84 0.7 0.04],...
        'string','No channel of this type in the SPM data file !',...
        'BackgroundColor',0.95*[1 1 1],...
        'tag','plotEEG')

else

    % (time-frequency data are only shown in the scalp display)
    D.PSD.VIZU.type = 1;

    % add buttons
    object.type = 'buttons';
    object.options.multSelect = 0;
    object.list = [2;3;4;5;scb];
    switch D.PSD.type
        case 'continuous'
            object.list = [object.list;9];
        case 'epoched'
            object.list = [object.list;7;11];
            if strcmp(D.type,'single')
                object.list = [object.list;13];
            end
    end
    D = spm_eeg_review_uis(D,object);

end


%==========================================================================
% 'SPM-like' EEG/MEG data plot
%==========================================================================
function [D] = scalpData(D)

I = D.PSD.(modalityField(D.PSD.VIZU.modality)).I;

if isempty(I)

    uicontrol('style','text',...
        'units','normalized','Position',[0.14 0.84 0.7 0.04],...
        'string','No channel of this type in the SPM data file !',...
        'BackgroundColor',0.95*[1 1 1],...
        'tag','plotEEG')

else

    if strcmp(D.PSD.type,'continuous')

        uicontrol('style','text',...
            'units','normalized','Position',[0.14 0.84 0.7 0.04],...
            'string','Only for epoched data !',...
            'BackgroundColor',0.95*[1 1 1],...
            'tag','plotEEG')

    else

        D.PSD.VIZU.type = 2;
        % add buttons
        object.type = 'buttons';
        object.list = [5;7];
        if strcmp(transformtype(D),'time') || D.nsamples==1
            object.options.multSelect = 1;
            object.list = [object.list;4;6;11];
        else
            object.options.multSelect = 0;
        end
        if strcmp(D.type,'single')
            object.list = [object.list;13];
        end
        D = spm_eeg_review_uis(D,object);

        % add axes (!!give channels!!)
        ylim = D.PSD.(modalityField(D.PSD.VIZU.modality)).VIZU.ylim;
        object.type = 'axes';
        object.what = 'scalp';
        object.options.channelPlot = I;
        object.options.ylim = ylim;
        D = spm_eeg_review_uis(D,object);

    end

end


%==========================================================================
% RENDERING OF INVERSE SOLUTIONS
%==========================================================================
function [D] = visuRecon(D)

if ~~D.PSD.source.VIZU.current

    isInv = D.PSD.source.VIZU.isInv;
    Ninv = length(isInv);
    if D.PSD.source.VIZU.current > Ninv
        D.PSD.source.VIZU.current = 1;
    end
    invN = isInv(D.PSD.source.VIZU.current);
    pst = D.PSD.source.VIZU.pst;
    F  = D.PSD.source.VIZU.F;
    ID = D.PSD.source.VIZU.ID;

    % create uitabs for inverse solutions
    hInv = D.PSD.handles.tabs.hp;
    [h] = spm_uitab(hInv,D.PSD.source.VIZU.labels,...
        D.PSD.source.VIZU.callbacks,'plotEEG',...
        D.PSD.source.VIZU.current);
    D.PSD.handles.SubTabs_inv = h;

    trN = D.PSD.trials.current(1);
    model = D.inv{invN}.inverse;
    D.PSD.source.VIZU.J = zeros(model.Nd,size(model.T,1));
    c = conditionIndex(D,model,trN);
    D.PSD.source.VIZU.J(model.Is,:) = model.J{c}*model.T';
    D.PSD.source.VIZU.miJ = min(min(D.PSD.source.VIZU.J));
    D.PSD.source.VIZU.maJ = max(max(D.PSD.source.VIZU.J));

    J = D.PSD.source.VIZU.J;
    miJ = D.PSD.source.VIZU.miJ;
    maJ = D.PSD.source.VIZU.maJ;
    time = (model.pst-0).^2;
    indTime = find(time==min(time));
    gridTime = model.pst(indTime);

    % create axes
    object.type = 'axes';
    object.what = 'source';
    object.options.Ninv = Ninv;
    object.options.miJ = miJ;
    object.options.maJ = maJ;
    object.options.pst = pst;
    D = spm_eeg_review_uis(D,object);

    % plot BMC free energies in appropriate axes
    if Ninv>1
        if isnan(ID(invN))
            xF = find(isnan(ID));
        else
            xF = find(abs(ID-ID(invN))<eps);
        end
        if length(xF)>1
            D.PSD.handles.hbar = bar(D.PSD.handles.BMCplot,...
                xF ,F(xF)-min(F(xF)),...
                'barwidth',0.5,...
                'FaceColor',0.5*[1 1 1],...
                'visible','off',...
                'tag','plotEEG');
            D.PSD.handles.BMCcurrent = plot(D.PSD.handles.BMCplot,...
                find(xF==invN),0,'ro',...
                'visible','off',...
                'tag','plotEEG');
            set(D.PSD.handles.BMCplot,...
                'xtick',xF,...
                'xticklabel',D.PSD.source.VIZU.labels(xF),...
                'xlim',[0,length(xF)+1]);
            drawnow
        end
    end

    % Create mesh and related objects
    Dmesh = D.inv{invN}.mesh;
    mesh.vertices = Dmesh.tess_mni.vert;
    mesh.faces = Dmesh.tess_mni.face;
    options.texture = J(:,indTime);
    options.hfig = D.PSD.handles.hfig;
    options.ParentAxes = D.PSD.handles.axes;
    options.tag = 'plotEEG';
    options.visible = 'off';
    [out] = spm_eeg_render(mesh,options);
    D.PSD.handles.mesh = out.handles.p;
    D.PSD.handles.BUTTONS.transp = out.handles.transp;
    D.PSD.handles.colorbar = out.handles.hc;
    D.PSD.handles.BUTTONS.ct1 = out.handles.s1;
    D.PSD.handles.BUTTONS.ct2 = out.handles.s2;
    % light the mesh from the viewpoint: spm_eeg_render places its light
    % before the camera is set, inside the brain, which leaves the mesh
    % dark and its colours hard to see
    delete(findobj(D.PSD.handles.axes,'Type','light'));
    camlight(D.PSD.handles.axes,'headlight','infinite');
    % add spheres if constrained inverse solution
    if isfield(model,'dipfit')...
            || ~isequal(model.xyz,zeros(1,3))
        if isfield(model,'dipfit')
            xyz = model.dipfit.Lpos;
            radius = model.dipfit.radius;
        else
            xyz = model.xyz';
            radius = model.rad(1);
        end
        Np  = size(xyz,2);
        [x,y,z] = sphere(20);
        axes(D.PSD.handles.axes)
        for i=1:Np
            fvc = surf2patch(x.*radius+xyz(1,i),...
                y.*radius+xyz(2,i),z.*radius+xyz(3,i));
            D.PSD.handles.dipSpheres(i) = patch(fvc,...
                'parent',D.PSD.handles.axes,...
                'facecolor',[1 1 1],...
                'edgecolor','none',...
                'facealpha',0.5,...
                'tag','dipSpheres');
        end
        axis(D.PSD.handles.axes,'tight');
    end

    % plot time courses
    switch D.PSD.source.VIZU.timeCourses
        case 1
            Jp(1,:) = min(J,[],1);
            Jp(2,:) = max(J,[],1);
            D.PSD.source.VIZU.plotTC = plot(D.PSD.handles.axes2,...
                model.pst,Jp',...
                'color',0.5*[1 1 1],...
                'visible','off');
            % Add virtual electrode
            if isfield(D.PSD.source.VIZU,'ve')
                ve = D.PSD.source.VIZU.ve;
            else
                [~,ve] = max(max(abs(J),[],2));
                D.PSD.source.VIZU.ve =ve;
            end
            Jve = J(D.PSD.source.VIZU.ve,:);
            if isfield(model,'qC') && isfield(model,'qV')
                qC  = model.qC(ve).*diag(model.qV)';
                ci  = 1.64*sqrt(qC);
                D.PSD.source.VIZU.pve2 = plot(D.PSD.handles.axes2,...
                    model.pst,Jve +ci,'b:',model.pst,Jve -ci,'b:');
            end
            D.PSD.source.VIZU.pve = plot(D.PSD.handles.axes2,...
                model.pst,Jve,...
                'color','b',...
                'visible','off');
        otherwise
            % this is meant to be extended for displaying something
            % else than just J (e.g. J^2, etc...)

    end
    D.PSD.source.VIZU.lineTime = line('parent',D.PSD.handles.axes2,...
        'xdata',[gridTime;gridTime],...
        'ydata',[miJ;maJ],...
        'visible','off');
    set(D.PSD.handles.axes2,...
        'ylim',[miJ;maJ]);

    % create buttons
    object.type = 'buttons';
    object.list = [7;8;10];
    object.options.multSelect = 0;
    object.options.pst = pst;
    object.options.gridTime = gridTime;
    D = spm_eeg_review_uis(D,object);

    % create info text
    object.type = 'text';
    object.what = 'source';
    D = spm_eeg_review_uis(D,object);

    % set graphical object visible
    set(D.PSD.handles.mesh,'visible','on')
    set(D.PSD.handles.colorbar,'visible','on')
    % keep the colour bar within the height of the mesh axes (it would
    % otherwise cover the time slider below)
    drawnow
    pa = get(D.PSD.handles.axes,'position');
    pc = get(D.PSD.handles.colorbar,'position');
    set(D.PSD.handles.colorbar,...
        'position',[pc(1) pa(2)+0.15*pa(4) pc(3) 0.7*pa(4)]);
    set(D.PSD.handles.axes2,'visible','on')
    set(D.PSD.source.VIZU.lineTime,'visible','on')
    set(D.PSD.source.VIZU.plotTC,'visible','on')
    set(D.PSD.source.VIZU.pve,'visible','on')
    for f = {'BMCplot','hbar','BMCcurrent','BMCpanel'}
        if isfield(D.PSD.handles,...
            f{1}) && all(isgraphics(D.PSD.handles.(f{1})))
            set(D.PSD.handles.(f{1}),'visible','on');
        end
    end


    set(D.PSD.handles.hfig,'userdata',D)


else

    uicontrol('style','text',...
        'units','normalized','Position',[0.14 0.84 0.7 0.04],...
        'string',['There is no (imaging) inverse source ',...
        'reconstruction in this data file !'],...
        'BackgroundColor',0.95*[1 1 1],...
        'tag','plotEEG')
    labels{1} = '1';
    callbacks{1} = [];
    hInv = D.PSD.handles.tabs.hp;
    spm_uitab(hInv,labels,callbacks,'plotEEG');


end

%==========================================================================
% GET DATA INFO
%==========================================================================
function [D] = DataInfo(D)

use_table = 'on';

switch use_table

    case 'off'

        % delete graphical objects from other main tabs
        delete(findobj(D.PSD.handles.hfig,'tag','plotEEG'));
        % create info text
        object.type = 'text';
        object.what = 'data';
        D = spm_eeg_review_uis(D,object);


        % add buttons
        object.type = 'buttons';
        object.list = [14,15];
        D = spm_eeg_review_uis(D,object);
        set(D.PSD.handles.BUTTONS.showSensors,...
            'position',[0.7 0.9 0.25 0.02]);
        set(D.PSD.handles.BUTTONS.saveHistory,...
            'string','save history as script',...
            'position',[0.7 0.87 0.25 0.02]);

    case 'on'

        if isempty(D.PSD.VIZU.fromTab) || ~isequal(D.PSD.VIZU.fromTab,...
            'info')
            % delete graphical objects from other main tabs
            delete(findobj(D.PSD.handles.hfig,'tag','plotEEG'));
            % create info text
            object.type = 'text';
            object.what = 'data';
            D = spm_eeg_review_uis(D,object);
            % Create uitabs for channels and trials
            if ~isfield(D.PSD.VIZU,'info')
                D.PSD.VIZU.info = 4;
            end
            labels = {'channels','trials','inv','history'};
            cb = 'spm_eeg_review_callbacks(''visu'',''main'',''info'',%d)';
            callbacks = arrayfun(@(k) sprintf(cb,k), 1:4, ...
                'UniformOutput', false);
            [h] = spm_uitab(D.PSD.handles.tabs.hp,labels,callbacks,...
                'plotEEG',D.PSD.VIZU.info,0.9);
            D.PSD.handles.infoTabs = h;

        else
            % delete info table (if any)
            deleteHandles(D.PSD.handles,'infoUItable');
            % delete info message (if any)
            deleteHandles(D.PSD.handles,'message');
            % delete buttons if any
            deleteHandles(D.PSD.handles.BUTTONS,'OKinfo');
            deleteHandles(D.PSD.handles.BUTTONS,'showSensors');
            deleteHandles(D.PSD.handles.BUTTONS,'saveHistory');
        end

        % add table and buttons
        object.type = 'buttons';
        object.list = [];

        switch D.PSD.VIZU.info

            case 1 % channels info
                object.list = [object.list;12;14];
                nc = D.nchannels;
                table = cell(nc,5);
                grad = D.sensors('MEG');
                elec = D.sensors('EEG');
                coor3D = {};
                if ~isempty(elec)
                    coor3D = [coor3D; elec.label(:)];
                end

                if ~isempty(grad)
                    coor3D = [coor3D; grad.label(:)];
                end

                have_pos_ind = spm_match_str(D.chanlabels, coor3D);

                for i=1:nc
                    table{i,1} = char(chanlabels(D,i));
                    table{i,2} = char(chantype(D,i));
                    if badchannels(D,i)
                        table{i,3} = 'yes';
                    else
                        table{i,3} = 'no';
                    end

                    if any(i == have_pos_ind)
                        table{i,4} = 'yes';
                    else
                        table{i,4} = 'no';
                    end
                    table{i,5} = char(units(D,i));
                end
                colnames = {'label','type','bad','position','units'};
                ht = uitable('Data',table,'ColumnName',colnames,...
                    'ColumnEditable',true,...
                    'Units','normalized',...
                    'Position',[0.1 0.05 0.55 0.7],...
                    'Tag','plotEEG');
                D.PSD.handles.infoUItable = ht;
                D = spm_eeg_review_uis(D,object); % adds the buttons
                addBIDSMenu(ht);

            case 2 % trials info
                object.list = [object.list;12];
                ok = 1;
                if strcmp(D.type,'continuous')
                    ne = numel(events(D,1));
                    if ne == 0
                        ok = 0;
                    end
                    if ne > 0
                        table = cell(ne,3);
                        Events = events(D,1);
                        for i=1:ne
                            table{i,1} = char(conditions(D,1));
                            table{i,2} = Events(i).type;
                            table{i,3} = num2str(Events(i).value);
                            if ~isempty(Events(i).duration)
                                table{i,4} = num2str(Events(i).duration);
                            else
                                table{i,4} = [];
                            end
                            table{i,5} = num2str(Events(i).time);
                            table{i,6} = 'Undefined';
                            table{i,7} = num2str(trialonset(D,1));
                        end
                        colnames = {'label','type','value','duration',...
                            'time','bad','offset'};
                        ht = uitable('Data',table, 'ColumnName',colnames,...
                            'ColumnEditable',true,...
                            'Units','normalized',...
                            'Position',[0.1 0.05 0.74 0.7],...
                            'Tag','plotEEG');
                    else
                        POS = get(D.PSD.handles.infoTabs.hp,'position');
                        D.PSD.handles.message = uicontrol('style',...
                            'text','units','normalized',...
                            'Position',...
                            [0.14 0.84 0.7 0.04].*repmat(POS(3:4),1,2),...
                            'string',...
                                'There is no event in this data file !',...
                            'BackgroundColor',0.95*[1 1 1],...
                            'tag','plotEEG');
                    end
                else
                    nt = D.ntrials;
                    table = cell(nt,3);
                    if strcmp(D.type,'single')
                        for i=1:nt
                            table{i,1} = char(conditions(D,i));
                            Events = events(D,i);
                            Events = [Events{:}];
                            if iscell(Events)
                                Events = Events{1};
                            end

                            ne = length(Events);
                            if ne == 0 || ((ne == 1) && ...
                                    isequal(Events(1).type, 'no events'))
                                table{i,2} = 'no events';
                                table{i,3} = 'no events';
                                table{i,4} = 'no events';
                                table{i,5} = 'no events';
                            elseif ne >1
                                table{i,2} = 'multiple events';
                                table{i,3} = 'multiple events';
                                table{i,4} = 'multiple events';
                                table{i,5} = 'multiple events';
                            else
                                table{i,2} = Events.type;
                                table{i,3} = num2str(Events.value);
                                if ~isempty(Events.duration)
                                    table{i,4} = num2str(Events.duration);
                                else
                                    table{i,4} = 'Undefined';
                                end
                                table{i,5} = num2str(Events.time);
                            end
                            if badtrials(D,i)
                                table{i,6} = 'yes';
                            else
                                table{i,6} = 'no';
                            end
                            table{i,7} = num2str(trialonset(D,i));
                        end
                        colnames = {'label','type','value','duration',...
                            'time','bad','onset'};
                        ht = uitable('Data',table, 'ColumnName',colnames,...
                            'ColumnEditable',true,...
                            'Units','normalized',...
                            'Position',[0.1 0.05 0.74 0.7],...
                            'Tag','plotEEG');
                    else
                        for i=1:nt
                            table{i,1} = char(conditions(D,i));
                            table{i,2} = num2str(repl(D,i));
                            if badtrials(D,i)
                                table{i,3} = 'yes';
                            else
                                table{i,3} = 'no';
                            end
                        end
                        colnames = {'label','nb of repl','bad'};
                        ht = uitable('Data',table, 'ColumnName',colnames,...
                            'ColumnEditable',true,...
                            'Units','normalized',...
                            'Position',[0.1 0.05 0.32 0.7],...
                            'Tag','plotEEG');
                    end
                end
                if ok
                    D.PSD.handles.infoUItable = ht;
                    D = spm_eeg_review_uis(D,object); % adds the buttons
                    if exist('ht','var') && isgraphics(ht)
                        addEventBrowser(ht, D);
                        addBIDSMenu(ht);
                    end
                end

            case 3 % inv info

                object.list = [object.list;12];
                isInv = D.PSD.source.VIZU.isInv;
                if numel(isInv) >= 1 %D.PSD.source.VIZU.current ~= 0
                    Ninv = length(isInv);
                    table = cell(Ninv,12);
                    for i=1:Ninv
                        inv = D.inv{isInv(i)};
                        table(i,:) = inversionRow(inv);
                    end
                    colnames = {'label','date','modality','model',...
                        '#dipoles','method',...
                        'pst','hanning','band pass','#modes','%var',...
                            'log[p(y|m)]'};
                    ht = uitable('Data',table, 'ColumnName',colnames,...
                        'ColumnEditable',true,...
                        'Units','normalized',...
                        'Position',[0.1 0.05 0.8 0.7],...
                        'Tag','plotEEG');
                    D.PSD.handles.infoUItable = ht;
                    D = spm_eeg_review_uis(D,object); % adds the buttons
                else
                    POS = get(D.PSD.handles.infoTabs.hp,'position');
                    D.PSD.handles.message = uicontrol('style','text',...
                        'units','normalized',...
                        'Position',...
                            [0.14 0.84 0.7 0.04].*repmat(POS(3:4),1,2),...
                        'string',['There is no source reconstruction ',...
                        'in this data file !'],...
                        'BackgroundColor',0.95*[1 1 1],...
                        'tag','plotEEG');

                end


            case 4 % history info
                object.list = [object.list;15];

                table = spm_eeg_history(D);
                if ~isempty(table)
                    colnames = {'Process','function called',...
                        'input file','output file'};
                    ht = uitable('Data',table,'ColumnName',colnames,...
                        'Units','normalized',...
                        'ColumnEditable',false,...
                        'Position',[0.1 0.05 0.8 0.7],...
                        'Tag','plotEEG');
                    D.PSD.handles.infoUItable = ht;
                else
                    POS = get(D.PSD.handles.infoTabs.hp,'position');
                    D.PSD.handles.message = uicontrol('style','text',...
                        'units','normalized',...
                        'Position',...
                            [0.14 0.84 0.7 0.04].*repmat(POS(3:4),1,2),...
                        'string',...
                        'The history of this file is not available !',...
                        'BackgroundColor',0.95*[1 1 1],...
                        'tag','plotEEG');
                end
                D = spm_eeg_review_uis(D,object); % adds the buttons

        end

        % update data info if action called from 'info' tab...
        if ~isempty(D.PSD.VIZU.fromTab) && isequal(D.PSD.VIZU.fromTab,...
            'info')
            [str] = spm_eeg_review_callbacks('get','dataInfo');
            set(D.PSD.handles.infoText,'string',str)
        end

end


%% Index of the source estimate (J) of a trial
function c = conditionIndex(D, model, trN)
% J holds one estimate per condition inverted (model.trials), not per trial
if isfield(model, 'trials') && ~isempty(model.trials)
    labels = model.trials;
else
    labels = D.condlist;
end
c = find(strcmp(labels, conditions(D, trN)), 1);
if isempty(c) || c > numel(model.J)
    c = 1;
end


%==========================================================================
% Event browser: right-click a row of the events/trials table to show it
%==========================================================================
function addEventBrowser(ht, D)
% The row last clicked is kept in the table's appdata 'selectedRow'.
if strcmp(D.PSD.type, 'continuous')
    label = 'Show this event in the channel tab';
else
    label = 'Show this trial in the channel tab';
end
set(ht, 'CellSelectionCallback', @(h,evt) setappdata(h, 'selectedRow',...
    unique(evt.Indices(:,1))));
cmenu = uicontextmenu(ancestor(ht, 'figure'), 'Tag', 'plotEEG');
uimenu(cmenu, 'Label', label, 'Tag', 'showEvent',...
    'Callback', @(~,~) showSelectedRow(ht));
set(ht, 'UIContextMenu', cmenu);

function showSelectedRow(ht)
row = getappdata(ht, 'selectedRow');
if ~isempty(row)
    spm_eeg_review_api('showevent', row(1));
end


%==========================================================================
% BIDS export and import, from the right-click menu of the info tables
%==========================================================================
function addBIDSMenu(ht)
cmenu = get(ht, 'UIContextMenu');
if isempty(cmenu)
    cmenu = uicontextmenu(ancestor(ht, 'figure'), 'Tag', 'plotEEG');
    set(ht, 'UIContextMenu', cmenu);
    sep = 'off';
else
    sep = 'on';
end
uimenu(cmenu, 'Label', 'Export events and channels to BIDS tsv...',...
    'Separator', sep, 'Tag', 'exportBIDS', 'Callback', @(~,~) exportBIDS);
uimenu(cmenu, 'Label',...
    'Import events or channel status from BIDS tsv...',...
    'Tag', 'importBIDS', 'Callback', @(~,~) importBIDS);

function exportBIDS
D = get(spm_figure('FindWin', 'Graphics'), 'userdata');
[f, p] = uiputfile({'*_channels.tsv;*_events.tsv', 'BIDS tsv files'},...
    'Export to BIDS (the _events/_channels suffix is added)',...
    fullfile(D.path, spm_file(D.fname, 'basename')));
if isequal(f, 0), return; end
spm_eeg_review_api('exportbids', fullfile(p, f));

function importBIDS
D = get(spm_figure('FindWin', 'Graphics'), 'userdata');
[f, p] = uigetfile({'*_events.tsv;*_channels.tsv', 'BIDS tsv files'},...
    'Import from BIDS', D.path);
if isequal(f, 0), return; end
spm_eeg_review_api('importbids', fullfile(p, f));


%==========================================================================
% Field of D.PSD for the channels of a tab
%==========================================================================
function f = modalityField(modality)
% 'eeg' -> 'EEG', 'meg' -> 'MEG', 'megplanar' -> 'MEGPLANAR',
% 'megcomb' -> 'MEGCOMB', 'other' -> 'other'
if strcmp(modality, 'other')
    f = 'other';
else
    f = upper(modality);
end


%==========================================================================
% One row of the inversions table ('?' for what is not known)
%==========================================================================
function row = inversionRow(inv)
v = inv.inverse;
row = repmat({'?'}, 1, 12);
if isfield(inv,'comment'), row{1} = [inv.comment{1},' ']; end
row{2} = inv.date(1,:);
if isfield(v,'modality')
    row{3} = strjoin(cellstr(v.modality),' ');
elseif isfield(inv,'modality')
    row{3} = strjoin(cellstr(inv.modality),' ');
end
row{4} = inv.method;
if isfield(v,'Is')
    row{5} = num2str(length(v.Is));
elseif isfield(v,'n_dip')
    row{5} = num2str(v.n_dip);
end
if isfield(v,'type'), row{6} = v.type; end
if isfield(v,'woi')
    w = v.woi([1 end]);
else
    w = v.pst([1 end]);
end
row{7} = [num2str(floor(w(1))),' to ',num2str(floor(w(2))),' ms'];
if isfield(v,'Han')
    if v.Han, row{8} = 'yes'; else, row{8} = 'no'; end
end
if isfield(v,'lpf') && isfield(v,'hpf')
    row{9} = [num2str(v.lpf),' to ',num2str(v.hpf),'Hz'];
end
if isfield(v,'T'), row{10} = num2str(size(v.T,2)); end
if isfield(v,'R2'), row{11} = num2str(v.R2); end
row{12} = num2str(sum(v.F));


%==========================================================================
% Delete the graphics objects in field name of structure s, if any
%==========================================================================
function deleteHandles(s, name)
if isfield(s, name)
    h = s.(name);
    delete(h(isgraphics(h)));
end
