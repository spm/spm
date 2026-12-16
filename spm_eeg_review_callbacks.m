function [varargout] = spm_eeg_review_callbacks(varargin)
% Callbacks of the M/EEG Review facility
%__________________________________________________________________________

% Jean Daunizeau
% Copyright (C) 2008-2026 Department of Imaging Neuroscience


spm('pointer','watch');
drawnow expose

D = get(spm_figure('FindWin','Graphics'),'userdata');
if isa(D,'meeg') && isfield(D,'PSD') && isstruct(D.PSD)
    handles = D.PSD.handles;
end

switch varargin{1}

    %% Keyboard: arrows move in time or change the scale, page keys
    %% change trial (standard display of a channel tab only)
    case 'key'
        k = varargin{2};
        ctrl = any(strcmp(k.Modifier,'control'));
        shift = any(strcmp(k.Modifier,'shift'));
        if ctrl && (strcmp(k.Key,'y') || (strcmp(k.Key,'z') && shift))
            spm_eeg_review_callbacks('redo');
        elseif ctrl && strcmp(k.Key,'z')
            spm_eeg_review_callbacks('undo');
        elseif isStandardDisplay(D)
            b = D.PSD.handles.BUTTONS;
            switch varargin{2}.Key
                case 'rightarrow'
                    if isActive(b,'goPlusOne')
                        spm_eeg_review_callbacks('visu','goOne',1);
                    end
                case 'leftarrow'
                    if isActive(b,'goMinusOne')
                        spm_eeg_review_callbacks('visu','goOne',-1);
                    end
                case 'uparrow'
                    spm_eeg_review_callbacks('visu','iten_sc',2);
                case 'downarrow'
                    spm_eeg_review_callbacks('visu','iten_sc',1/2);
                case {'pagedown','pageup'}
                    stepTrial(D, 2*strcmp(varargin{2}.Key,'pagedown')-1);
            end
        end
        % the actions above update the figure's copy of D
        D = get(D.PSD.handles.hfig,'userdata');

    %% Undo and redo the last edit of the data (bad flags, events, ...)
    case {'undo','redo'}
        hf = D.PSD.handles.hfig;
        st = getappdata(hf,'reviewUndo');
        from = varargin{1};
        if ~isempty(st) && ~isempty(st.(from))
            if strcmp(from,'undo'), to = 'redo'; else, to = 'undo'; end
            prev = st.(from){end};
            st.(from)(end) = [];
            st.(to){end+1} = st.last;
            st.last = prev;
            setappdata(hf,'reviewUndo',st);
            PSD = D.PSD;
            D = prev;
            D.PSD = PSD;
            D = refreshTrialLabels(D);
            set(hf,'userdata',D);
            % redraw the current tab with the restored data
            if strcmp(D.PSD.VIZU.modality,'info')
                spm_eeg_review_callbacks('visu','main','info',...
                    D.PSD.VIZU.info);
            else
                spm_eeg_review_callbacks('visu','main',D.PSD.VIZU.modality);
            end
            D = get(hf,'userdata');
        end

    %% Mouse wheel: scroll a quarter of a window in time
    case 'wheel'
        if isStandardDisplay(D)
            spm_eeg_review_callbacks('visu','goOne',...
                varargin{2}.VerticalScrollCount/4);
            D = get(D.PSD.handles.hfig,'userdata');
        end

    %% File I/O
    case 'file'
        switch varargin{2}
            case 'save'
                D0 = D;
                D = rmfield(D,'PSD');
                save(D);
                D = D0;
                Dtmp = rmfield(D,'PSD');
                D.PSD.D0 = Dtmp; % single line doesn't seem to work with me
                set(D.PSD.handles.hfig,'userdata',D)

            case 'saveHistory'
                spm_eeg_history(D);
        end

    %% Get information from MEEG object
    case 'get'

        switch varargin{2}
            case 'VIZU'
                visuSensors             = varargin{3};
                VIZU.visuSensors        = visuSensors;
                VIZU.montage.clab       = chanlabels(D,visuSensors);
                if strcmp(transformtype(D),'time') || D.nsamples==1
                    M = sparse(length(visuSensors),D.nchannels);
                    M(sub2ind(size(M),1:length(visuSensors),...
                        visuSensors(:)')) = 1;
                    nts                     = min([2e2,D.nsamples]);
                    decim = max([floor(D.nsamples./nts),1]);
                    data                    = D(visuSensors,...
                        1:decim:D.nsamples,:);
                    sd                      = mean(abs(data(:) - ...
                        mean(data(:),'omitnan')),'omitnan');
                    offset = (0:1:length(visuSensors)-1)'*(sd+eps)/2;
                    v_data                  = 0.25.*data +repmat(offset,...
                        [1 size(data,2) size(data,3)]);
                    v_data                  = v_data(~isnan(v_data(:)));
                    ma                      = max(v_data(:))+sd;
                    mi                      = min(v_data(:))-sd;
                    ylim                    = [mi ma];
                    VIZU.visu_scale         = 0.25;
                    VIZU.FontSize           = 10;
                    VIZU.visu_offset        = sd;
                    VIZU.offset             = offset;
                    VIZU.ylim               = ylim;
                    VIZU.ylim0              = ylim;
                    VIZU.figname            = 'main visualization window';
                    VIZU.montage.M          = M;
                    VIZU.y2                 = permute(sum(data.^2,1),...
                        [2 3 1]);
                    VIZU.sci                = size(VIZU.y2,1)./D.nsamples;
                else % case where data is TD (?)
                    nts                     = min([2e2,...
                        D.nsamples*D.nfrequencies]);
                    decim                   = ...
                        max([floor(D.nsamples*D.nfrequencies)./nts,1]);
                    data                    = D(visuSensors,:,...
                        1:decim:D.nsamples,:);
                    VIZU.ylim               = [min(data(:)) max(data(:))];
                end
                varargout{1} = VIZU;
                return
            case 'commentInv'
                invN = varargin{3};
                str = getInfo4Inv(D,invN);
                varargout{1} = str;
                return
            case 'dataInfo'
                str = getInfo4Data(D);
                varargout{1} = str;
                return
            case 'uitable'
                D = getUItable(D);
            case 'prep'
                Finter = spm_figure('GetWin','Interactive');
                D = get(Finter, 'UserData');
                D0 = D.D0;
                D = rmfield(D,{'PSD','D0'});
                d1 = history(D,1,2,3); %reset history to []
                d0 = history(D0,1,2,3);
                if isequaln(d1,d0)
                    % The objects only differ by their history
                    % => remove last operation from modified object
                    hh = history(D);
                    if ~isempty(hh)
                        hh(end) = [];
                        D = history(D,hh);
                    end
                end
                % The reviewer is reopened on the prepared data, which
                % holds its changes: closing it must not offer to save
                hf = spm_figure('FindWin','Graphics');
                setappdata(hf,'reviewNoSavePrompt',true);
                spm_eeg_review(D);
                D = get(hf,'userdata');
                D.PSD.D0 = D0;
                set(hf,'userdata',D);
                spm_eeg_review_callbacks('visu','update')
                spm_clf(Finter)
        end

        %% Visualization callbacks
    case 'visu'

        switch varargin{2}

            %% Switch main uitabs: EEG/MEG/MPLANAR/MCOMB/OTHER/INFO/SOURCE
            case 'main'

                if isfield(D.PSD.VIZU,'modality')
                    D.PSD.VIZU.fromTab = D.PSD.VIZU.modality;
                else
                    D.PSD.VIZU.fromTab = [];
                end

                switch varargin{3}
                    case {'eeg','meg','megplanar','megcomb','other',...
                        'source'}
                        D.PSD.VIZU.modality = varargin{3};
                    case 'info'
                        D.PSD.VIZU.modality = 'info';
                        if numel(varargin) > 3
                            D.PSD.VIZU.info = varargin{4};
                        end
                    case 'standard'
                        % (time-frequency data: scalp display only)
                        if strcmp(transformtype(D),'time')
                            D.PSD.VIZU.type = 1;
                        end
                    case 'scalp'
                        % (continuous data: standard display only)
                        if ~strcmp(D.PSD.type,'continuous')
                            D.PSD.VIZU.type = 2;
                        end
                end
                if hasStandardAxes(D)
                    D.PSD.VIZU.xlim = get(handles.axes,'xlim');
                end
                if ismember(D.PSD.VIZU.modality,{'eeg','meg',...
                    'megplanar','megcomb','other'})
                    % (used by the event browser)
                    D.PSD.lastChannelTab = D.PSD.VIZU.modality;
                end
                [D] = spm_eeg_review_switchDisplay(D);
                updateDisp(D,1);

            %% Switch from 'standard' to 'scalp' display type
            case 'switch'

                mod = get(gcbo,'userdata');
                if ~isequal(mod,D.PSD.VIZU.type)
                    if mod == 1
                        spm_eeg_review_callbacks('visu','main','standard')
                    else
                        spm_eeg_review_callbacks('visu','main','scalp')
                    end
                end

            %% Update display
            case 'update'
                % FORMAT spm_eeg_review_callbacks('visu','update',D,flags)
                % (flags as in updateDisp; default: none)
                if numel(varargin) > 2, D = varargin{3}; end
                if numel(varargin) > 3
                    updateDisp(D,varargin{4})
                else
                    updateDisp(D)
                end

            %% Scalp interpolation
            case 'scalp_interp'

                XY_coor2D = coor2D(D);
                if ~isempty(XY_coor2D(1,:))
                    x = round(mean(get(handles.axes(1),'xlim')));
                    ylim = get(handles.axes(1),'ylim');
                    if D.PSD.VIZU.type==1
                        in.hl = line('parent',handles.axes,...
                            'xdata',[x;x],...
                            'ydata',[ylim(1);ylim(2)]);
                    end
                    switch D.PSD.type
                        case 'continuous'
                            trN = 1;
                        case 'epoched'
                            trN = D.PSD.trials.current(1);
                            in.trN = trN;
                    end
                    in.x = x;
                    in.handles = handles;
                    in.type = modalityField(D.PSD.VIZU.modality);
                    I = D.PSD.(in.type).I;
                    I = intersect(I,find(~[D.badchannels(1:D.nchannels)]));

                    if isequal(D.transformtype, 'time')
                        in.gridTime = time(D, 1:D.nsamples, 'ms');
                        in.unit = 'ms';
                    else
                        in.gridTime = D.frequencies;
                        in.unit = 'Hz';
                    end
                    pos = coor2D(D,I)';
                    if isempty(pos) || all(isnan(pos(:)))
                        msgbox('Get 2d positions for these channels!')
                    else
                        labels = char(chanlabels(D,I));
                        if isequal(D.transformtype, 'time')
                            y = D(I,:,trN);
                        else
                            y = spm_squeeze(D(I,:, 1,trN), 3);
                        end
                        in.ind = I;
                        in.min = min(y(:));
                        in.max = max(y(:));
                        y = y(:,x);
                        [~,f] = spm_eeg_plotScalpData(y,pos,labels,in);
                        if isfield(in,'hl')
                            D.PSD.handles.hli = in.hl;
                            set(D.PSD.handles.hfig,'userdata',D);
                        end
                        % Linked topography: a click in the traces sets
                        % the time of the scalp window
                        if D.PSD.VIZU.type==1
                            D.PSD.handles.scalpSlider = ...
                                findobj(f,'Style','slider');
                            set(D.PSD.handles.hfig,'userdata',D);
                            set([handles.axes; handles.PLOT.p(:)],...
                                'ButtonDownFcn',@clickScalpTime);
                        end
                    end
                else
                    msgbox('Get 2d positions for EEG/MEG channels!')
                end

            %% Display sensor positions (and canonical cortical mesh)
            case 'sensorPos'

                showSensors(D,'EEG');
                showSensors(D,'MEG');

            %% Update display for 'SOURCE' main tab
            case 'inv'

                cla(D.PSD.handles.axes2,'reset')
                D.PSD.source.VIZU.current = varargin{3};
                updateDisp(D);

            %% Check xlim when resizing display window using 'standard'
            %% display type
            case 'checkXlim'

                xlim = varargin{3};
                ud = get(D.PSD.handles.gpa,'userdata');
                xm = mean(xlim);
                sw = abs(diff(xlim));
                if sw <= ud.v.minSizeWindow
                    sw = ud.v.minSizeWindow;
                elseif sw >= ud.v.nt
                    sw = ud.v.maxSizeWindow;
                elseif sw >= ud.v.maxSizeWindow
                    sw = ud.v.maxSizeWindow;
                end
                if xlim(1) <= 1 && xlim(end) >= ud.v.nt
                    xlim = [1,ud.v.nt];
                elseif xlim(1) <= 1
                    xlim = [1,sw];
                elseif xlim(end) >= ud.v.nt
                    xlim = [ud.v.nt-sw+1,ud.v.nt];
                elseif sw ~= abs(diff(xlim))
                    % width was clamped: keep the window centred
                    xlim = round(xm + [-1 1]*sw/2);
                    xlim = xlim - min(0,xlim(1)-1) - max(0,xlim(2)-ud.v.nt);
                end

                % Restrain buttons usage:
                if isequal(xlim,[1,ud.v.nt])
                    set(D.PSD.handles.BUTTONS.vb3,'enable','off')
                    set(handles.BUTTONS.slider_step,'visible','off')
                    set(D.PSD.handles.BUTTONS.goPlusOne,'visible','off');
                    set(D.PSD.handles.BUTTONS.goMinusOne,'visible','off');
                else
                    set(handles.BUTTONS.slider_step,...
                        'min',sw/2,'max',ud.v.nt-sw/2+1,...
                        'value',mean(xlim),...
                        'sliderstep',...
                            .1*[sw/(ud.v.nt-1) 4*sw/(ud.v.nt-1)],...
                        'visible','on');
                    set(D.PSD.handles.BUTTONS.goPlusOne,'visible','on');
                    set(D.PSD.handles.BUTTONS.goMinusOne,'visible','on');
                    if isequal(sw,ud.v.maxSizeWindow)
                        set(D.PSD.handles.BUTTONS.vb3,'enable','off')
                        set(D.PSD.handles.BUTTONS.vb4,'enable','on')
                    elseif isequal(sw,ud.v.minSizeWindow)
                        set(D.PSD.handles.BUTTONS.vb4,'enable','off')
                        set(D.PSD.handles.BUTTONS.vb3,'enable','on')
                    else
                        set(D.PSD.handles.BUTTONS.vb4,'enable','on')
                        set(D.PSD.handles.BUTTONS.vb3,'enable','on')
                    end
                    if xlim(1) == 1
                        set(D.PSD.handles.BUTTONS.goMinusOne,...
                            'visible','on','enable','off');
                        set(D.PSD.handles.BUTTONS.goPlusOne,...
                            'visible','on','enable','on');
                    elseif xlim(2) == ud.v.nt
                        set(D.PSD.handles.BUTTONS.goPlusOne,...
                            'visible','on','enable','off');
                        set(D.PSD.handles.BUTTONS.goMinusOne,...
                            'visible','on','enable','on');
                    else
                        set(D.PSD.handles.BUTTONS.goPlusOne,...
                            'visible','on','enable','on');
                        set(D.PSD.handles.BUTTONS.goMinusOne,...
                            'visible','on','enable','on');
                    end
                end
                if nargout >= 1
                    varargout{1} = xlim;
                else
                    D.PSD.VIZU.xlim = xlim;
                    set(D.PSD.handles.hfig,'userdata',D)
                end

            %% Display filter and montage (display only, never the file)
            % FORMAT spm_eeg_review_callbacks('visu','displayFilter'[,f])
            % f = [high-pass low-pass notch] in Hz (NaN: none); without f,
            % a dialog asks for it
            case 'displayFilter'
                if numel(varargin) > 2
                    f = varargin{3};
                else
                    f = displaySettings(D).filter;
                    a = inputdlg({'High-pass (Hz, empty for none)',...
                        'Low-pass (Hz, empty for none)',...
                        'Notch (Hz, e.g. 50, empty for none)'},...
                        'Display filter (the file is not changed)',1,...
                        arrayfun(@(x) num2str(x(~isnan(x))), f,...
                        'UniformOutput',false));
                    if isempty(a)
                        f = [];              % cancelled
                    else
                        f = cellfun(@str2double, a(:)');
                    end
                end
                if ~isempty(f)
                    f(~(f > 0)) = NaN;
                    ds = displaySettings(D);
                    ds.filter = f;
                    D.PSD.VIZU.display = ds;
                    updateDisp(D,3);
                end

            % FORMAT spm_eeg_review_callbacks('visu','displayMontage',m)
            % m = 'none' (as recorded) or 'average' (average reference)
            case 'displayMontage'
                ds = displaySettings(D);
                ds.montage = varargin{3};
                D.PSD.VIZU.display = ds;
                updateDisp(D,3);

            %% Contrast/intensity rescaling
            case 'iten_sc'

                f = modalityField(D.PSD.VIZU.modality);
                D.PSD.(f).VIZU.visu_scale = ...
                    varargin{3}*D.PSD.(f).VIZU.visu_scale;
                updateDisp(D,3);

            %% Resize plotted data window ('standard' display type)
            case 'time_w'

                % Get current plotted data window range and limits
                xlim = get(handles.axes(1),'xlim');

                sw = varargin{3}*diff(xlim);
                xm = mean(xlim);
                xlim = xm + 0.5*[-sw,sw];

                xlim = spm_eeg_review_callbacks('visu','checkXlim',xlim);
                D.PSD.VIZU.xlim = xlim;

                updateDisp(D,4)

            %% Scroll through data ('standard' display type)
            case 'slider_t'

                updateDisp(D)

            %% Scroll through data page by page  ('standard' display type)
            case 'goOne'

                % Get current plotted data window range and limits
                xlim = get(handles.axes(1),'xlim');
                sw = diff(xlim);
                xlim = xlim +varargin{3}*sw;
                xlim = spm_eeg_review_callbacks('visu','checkXlim',xlim);
                D.PSD.VIZU.xlim = xlim;
                updateDisp(D,4)

            %% Zoom
            case 'zoom'

                switch D.PSD.VIZU.type

                    case 1 % 'standard' display type

                        if strcmp(char(get(D.PSD.handles.zoomh,...
                            'Enable')),'on')
                            set(D.PSD.handles.zoomh,'Enable','off')
                        else
                            set(D.PSD.handles.zoomh,'Enable','on')
                        end

                    case 2 % 'scalp' display type

                        set(D.PSD.handles.BUTTONS.vb5,'value',1)
                        plotScalpData(D)
                        set(D.PSD.handles.BUTTONS.vb5,'value',0)
                end

            otherwise
                disp('unknown command !');

        end

    %% Events callbacks accessible from uicontextmenu
    %% ('standard' display type when playing with 'continuous' data)
    case 'menuEvent'

        Events = events(D);
        Nevents = length(Events);

        [Events(cellfun(@isempty, {Events.duration})).duration] = deal(0);

        x                       = [Events.time]';
        x(:,2)                  = [Events.duration]';
        x(:,2)                  = sum(x,2);

        % Find the index of the selected event
        currentEvent = get(gco,'userdata');
        eventType = Events(currentEvent).type;
        eventValue = Events(currentEvent).value;
        tit = ['Current event is selection #',num2str(currentEvent),...
            ' /',num2str(Nevents),' (type= ',eventType,', value=',...
                num2str(eventValue),').'];

        switch varargin{2}

            % Execute actions accessible from the event contextmenu : click
            case 'click'

                % Highlight the selected event
                hh = findobj(D.PSD.handles.hfig,'selected','on');
                set(hh,'selected','off');
                set(gco,'selected','on')

                % Prompt basic information on the selected event
                disp(tit)

                % Execute actions accessible from the event contextmenu :
                % edit event properties
            case 'EventProperties'

                set(gco,'selected','on')

                % Build GUI for manipulating the event properties
                stc = cell(4,1);
                default = cell(4,1);
                stc{1} = 'Current event is a selection of type...';
                stc{2} = 'Current event has value...';
                stc{3} = 'Starts at (sec)...';
                stc{4} = 'Duration (sec)...';
                default{1} = eventType;
                default{2} = num2str(eventValue);
                default{3} = num2str(x(currentEvent,1));
                default{4} = num2str(abs(diff(x(currentEvent,:))));
                answer = inputdlg(stc,tit,1,default);

                t = str2double(answer);
                if ~isempty(answer) && any(isnan(t(3:4)))
                    msgbox('The start and duration must be numbers (in s).')
                elseif ~isempty(answer)
                    Events(currentEvent).type = answer{1};
                    Events(currentEvent).value = cell2value(answer{2});
                    Events(currentEvent).time = t(3);
                    Events(currentEvent).duration = t(4);
                    D = events(D,1,Events);

                    updateDisp(D,2,currentEvent)

                end

                % Execute actions accessible from the event contextmenu : go
                % to next/previous event
            case 'goto'


                here = mean(x(currentEvent,:));
                same = cellfun(@(v) isequal(v,eventValue), {Events.value});
                xm = mean(x(same,:),2);
                if varargin{3} == 0
                    ind = find(xm < here);
                else
                    ind = find(xm > here);
                end

                if ~isempty(ind)
                    if varargin{3} == 0
                        offset = round(max(xm(ind)).*D.fsample);
                    else
                        offset = round(min(xm(ind)).*D.fsample);
                    end
                    xlim0 = get(handles.axes,'xlim');
                    if ~isequal(xlim0,[1 D.nsamples])
                        length_window = round(xlim0(2)-xlim0(1));
                        if offset < round(0.5*length_window)
                            offset = round(0.5*length_window);
                            set(handles.BUTTONS.slider_step,'value',1);
                        elseif offset > D.nsamples-round(0.5*length_window)
                            offset = D.nsamples-round(0.5*length_window)-1;
                            set(handles.BUTTONS.slider_step,'value',...
                                get(handles.BUTTONS.slider_step,'max'));
                        else
                            set(handles.BUTTONS.slider_step,'value',offset);
                        end
                        xlim = offset + ...
                            [-1 1]*round(0.5*length_window);
                        xlim(1) = max([xlim(1) 1]);
                        xlim(2) = min([xlim(2) D.nsamples]);
                        D.PSD.VIZU.xlim = xlim;
                        updateDisp(D,4)
                    end
                end


                % Execute actions accessible from the event contextmenu :
                % delete event
            case 'deleteEvent'

                Events(currentEvent) = [];
                D = events(D,1,Events);
                updateDisp(D,2)

        end

    %% Events callbacks
    case 'select'

        switch varargin{2}

            %% Switch to another trial (when playing with 'epoched' data)
            case 'switch'
                trN = get(gco,'value');
                if ~strcmp(D.PSD.VIZU.modality,...
                    'source') && D.PSD.VIZU.type == 2
                    handles = rmfield(D.PSD.handles,'PLOT');
                    D.PSD.handles = handles;
                else
                    if isfield(D.PSD.handles,...
                        'axes2') && isgraphics(D.PSD.handles.axes2)
                        cla(D.PSD.handles.axes2,'reset');
                    end
                end
                D.PSD.trials.current = trN;
                status = any(badtrials(D,trN));
                if isfield(D.PSD.handles.BUTTONS,'badEvent') && ...
                        isgraphics(D.PSD.handles.BUTTONS.badEvent)
                    if status
                        str = 'declare as not bad';
                    else
                        str = 'declare as bad';
                    end
                    ud = get(D.PSD.handles.BUTTONS.badEvent,'userdata');
                    set(D.PSD.handles.BUTTONS.badEvent,...
                        'tooltipstring',str,...
                        'cdata',ud.img{2-status},'userdata',ud)
                end
                updateDisp(D,1)

            %% Switch event to 'bad' (when playing with 'epoched' data)
            % FORMAT
            % spm_eeg_review_callbacks('select','bad'[,trials,status])
            % Without trials, toggle the status of the trials shown.
            case 'bad'
                if numel(varargin) > 2
                    trN = varargin{3};
                    bad = varargin{4};
                else
                    trN = D.PSD.trials.current;
                    bad = ~any(badtrials(D,trN));
                end
                if bad
                    lab = ' (bad)';
                else
                    lab = ' (not bad)';
                end
                for i=1:length(trN)
                    D = badtrials(D,trN(i),bad);
                    D.PSD.trials.TrLabels{trN(i)} = ['Trial ',...
                        num2str(trN(i)),...
                        ': ',char(conditions(D,trN(i))),lab];
                end
                set(D.PSD.handles.BUTTONS.list1,'string',...
                    D.PSD.trials.TrLabels);
                % button shows the status of the trials shown
                status = any(badtrials(D,D.PSD.trials.current));
                if status
                    str = 'declare as not bad';
                else
                    str = 'declare as bad';
                end
                if isfield(D.PSD.handles.BUTTONS,'badEvent') && ...
                        isgraphics(D.PSD.handles.BUTTONS.badEvent)
                    ud = get(D.PSD.handles.BUTTONS.badEvent,'userdata');
                    set(D.PSD.handles.BUTTONS.badEvent,...
                        'tooltipstring',str,...
                        'cdata',ud.img{2-status},'userdata',ud)
                end
                set(D.PSD.handles.hfig,'userdata',D)

            %% Add an event to current selection
            %% (when playing with 'continuous' data)
            case 'add'
                [x,~] = ginput(1);
                x = round(x);
                x(1) = min([max([1 x(1)]) D.nsamples]);
                Events = events(D);
                Nevents = length(Events);
                Events(Nevents+1).time = x./D.fsample;
                Events(Nevents+1).duration = 0;
                Events(Nevents+1).type = 'Manual';
                if Nevents > 0
                    Events(Nevents+1).value = Events(Nevents).value;
                else
                    Events(Nevents+1).value = 0;
                end

                [~, ind] = sort([Events.time]);

                D = events(D,1,Events);
                % Enable tools on selections
                set(handles.BUTTONS.sb2,'enable','on');
                set(handles.BUTTONS.sb3,'enable','on');
                % Update display
                updateDisp(D,2,find(ind==(Nevents+1)));


            %% Mark a bad segment: click its start and its end
            %% (when playing with 'continuous' data)
            case 'addSegment'
                [x,~] = ginput(2);
                x = min(max(round(sort(x(:))'),1),D.nsamples);
                t = (x-1)./D.fsample + D.timeonset;
                set(D.PSD.handles.hfig,'userdata',D);
                spm_eeg_review_api('badsegment',t);
                D = get(D.PSD.handles.hfig,'userdata');
                set(handles.BUTTONS.sb2,'enable','on');
                set(handles.BUTTONS.sb3,'enable','on');

            %% scroll through data upto next event
            %% (when playing with 'continuous' data)
            case 'goto'
                here = get(handles.BUTTONS.slider_step,'value');
                Events = events(D);
                x                       = [Events.time]';
                xm                      = x.*D.fsample;
                if varargin{3} == 0
                    ind = find(xm > here+1);
                else
                    ind = find(xm < here-1);
                end
                if ~isempty(ind)
                    if varargin{3} == 1
                        offset          = round(max(xm(ind)));
                    else
                        offset          = round(min(xm(ind)));
                    end
                    xlim0               = get(handles.axes,'xlim');
                    if ~isequal(xlim0,[1 D.nsamples])
                        length_window = round(xlim0(2)-xlim0(1));
                        if offset < round(0.5*length_window)
                            offset      = round(0.5*length_window);
                            set(handles.BUTTONS.slider_step,'value',1);
                        elseif offset > D.nsamples-round(0.5*length_window)
                            offset = D.nsamples-round(0.5*length_window)-1;
                            set(handles.BUTTONS.slider_step,'value',...
                                get(handles.BUTTONS.slider_step,'max'));
                        else
                            set(handles.BUTTONS.slider_step,'value',offset);
                        end
                        xlim            = offset + ...
                            [-1 1]*round(0.5*length_window);
                        xlim(1)         = max([xlim(1) 1]);
                        xlim(2)         = min([xlim(2) D.nsamples]);
                        D.PSD.VIZU.xlim    = xlim;
                        set(handles.BUTTONS.slider_step,'value',offset);
                        updateDisp(D,4)
                    end
                end

        end

    %% Edit callbacks (from spm_eeg_prep_ui)
    case 'edit'

        switch varargin{2}

            case 'prep'

                rotate3d(D.PSD.handles.hfig,'off');
                spm_eeg_prep_ui;
                Finter = spm_figure('GetWin','Interactive');
                D0 = D.PSD.D0;
                D = rmfield(D,'PSD');
                D.PSD = 1;
                D.D0 = D0;
                set(Finter, 'UserData', D);
                hc = get(Finter,'children');
                delete(hc(end));    % get rid of 'file' uimenu
                % spm_eeg_prep_ui adds the 'OK' button that sends the
                % changes back to the reviewer (D.PSD == 1)
                spm_eeg_prep_ui('update_menu')
                keep = [Finter; findobj(Finter,'Tag','EEGprepUI')];
                delete(setdiff(findobj(Finter), keep));
                figure(Finter);

        end


end

% Check changes in the meeg object
if isa(D,'meeg')&& isfield(D,'PSD') && ...
        isfield(D.PSD,'D0')
    showModified(D);
end
spm('pointer','arrow');
drawnow expose

%% Main update display
function [] = updateDisp(D,flags,in)
% This function updates the display of the data and events.

if ~exist('flags','var')
    flags = 0;
end
if ~exist('in','var')
    in = [];
end
handles = D.PSD.handles;

% Create intermediary display variables : events
set(groot,'CurrentFigure',handles.hfig) % (figure() would also raise it)

% Current trial(s)
if isfield(D.PSD,'trials') && isfield(D.PSD.trials,'current')
    trN = D.PSD.trials.current;
else
    trN = 1;
end

% Nothing to draw: info tab, tab without channels, or no inversion
if strcmp(D.PSD.VIZU.modality,'info') || ...
        (strcmp(D.PSD.VIZU.modality,...
            'source') && ~D.PSD.source.VIZU.current) || ...
        (~strcmp(D.PSD.VIZU.modality,'source') && ...
        isempty(D.PSD.(modalityField(D.PSD.VIZU.modality)).VIZU))
    set(handles.hfig,'userdata',D);
    return
end

if ~strcmp(D.PSD.VIZU.modality,'source')

    VIZU = D.PSD.(modalityField(D.PSD.VIZU.modality)).VIZU;


    switch D.PSD.VIZU.type

        case 1

            % Create new data to display
            %   - switch from scalp to standard displays
            %   - switch from EEG/MEG/OTHER/info/inv
            if ismember(1,flags)
                % delete previous axes...
                deleteHandles(D.PSD.handles,'axes');
                deleteHandles(D.PSD.handles,'gpa');
                deleteHandles(D.PSD.handles.BUTTONS,'slider_step');
                % gather info for core display function
                options.hp = handles.tabs.hp; %handles.hfig;
                options.Fsample = D.fsample;
                options.timeOnset = D.timeonset;
                options.M = displayMatrix(D,VIZU);
                options.filter = displayFilter(D);
                options.bad = [badchannels(D,VIZU.visuSensors(:))];
                Events = events(D);
                if strcmp(D.PSD.type,'continuous')
                    trN = 1;
                end
                if strcmp(D.PSD.type,'continuous')
                    options.minSizeWindow = 200;
                else
                    options.minSizeWindow = 20;
                end
                % window shown before (D.PSD.VIZU.xlim), if any
                if isfield(D.PSD.VIZU,'xlim') && numel(D.PSD.VIZU.xlim) == 2
                    options.itw = ...
                        round(D.PSD.VIZU.xlim(1):D.PSD.VIZU.xlim(2));
                else
                    options.itw = 1:D.nsamples;
                end
                options.minY = min(VIZU.ylim)-eps;
                options.maxY = max(VIZU.ylim)+eps;
                options.ds = 5e2;
                options.pos1 = [0.08 0.135 0.86 0.765];
                options.pos2 = [0.08 0.07 0.86 0.025];
                options.pos3 = [0.08 0.02 0.86 0.02];
                options.maxSizeWindow = 1e5;
                options.tag = 'plotEEG';
                options.offset = VIZU.offset;
                options.ytick = VIZU.offset;
                options.yticklabel = VIZU.montage.clab;
                options.callback = [...
                    'spm_eeg_review_callbacks(''visu'',''checkXlim''',...
                    ',get(ud.v.handles.axes,''xlim''))'];
                % Use file_array for 'continuous' data.
                if strcmp(D.PSD.type,'continuous')
                    options.transpose = 1;
                    ud = spm_DisplayTimeSeries(D,options);
                else
                    ud = spm_DisplayTimeSeries(D(:,:,trN(1))',options);
                end
                % update D
                D.PSD.handles.axes = ud.v.handles.axes;
                D.PSD.handles.gpa = ud.v.handles.gpa;
                D.PSD.handles.BUTTONS.slider_step = ud.v.handles.hslider;
                D.PSD.handles.PLOT.p = ud.v.handles.hp;
                % Draw events (continuous data only)
                if strcmp(D.PSD.type,'continuous')
                    setEventLines(D.PSD.handles.axes, Events,...
                        D.fsample, VIZU.ylim);
                end
                set(D.PSD.handles.PLOT.p, {'UserData'},...
                    num2cell((1:numel(D.PSD.handles.PLOT.p))'));
                set(D.PSD.handles.PLOT.p,...
                    'uicontextmenu',channelMenu(D.PSD.handles.hfig));
                set(D.PSD.handles.hfig,'userdata',D);
                spm_eeg_review_callbacks('visu','checkXlim',...
                    get(D.PSD.handles.axes,'xlim'))
            end

            % modify events properties (delete,add,time,...)
            if ismember(2,flags)
                ax = D.PSD.handles.axes;
                ev = getappdata(ax,'reviewEvents');
                Events = events(D,trN(1));
                if isempty(ev) || isempty(in) || ...
                        numel(Events) ~= numel(ev.t)
                    % events added or deleted: redraw them all
                    setEventLines(ax, Events, D.fsample, VIZU.ylim);
                else
                    % one event modified: redraw it
                    [t, col] = eventLineData(Events, D.fsample);
                    if isgraphics(ev.h(in))
                        delete(ev.h(in));
                    end
                    ev.h(in)     = gobjects(1);
                    ev.t         = t;
                    ev.col       = col;
                    setappdata(ax,'reviewEvents',ev);
                    refreshEventLines(ax);
                end
                set(handles.hfig,'userdata',D);
            end

            % modify scaling factor
            if ismember(3,flags)
                ud = get(D.PSD.handles.gpa,'userdata');
                ud.v.M = displayMatrix(D,VIZU);
                ud.v.filter = displayFilter(D);
                set(D.PSD.handles.gpa,'userdata',ud);
                xw = floor(get(ud.v.handles.axes,'xlim'));
                xw(1) = max([1,xw(1)]);
                spm_DisplayTimeSeries('update',D.PSD.handles.gpa,xw);
                set(handles.hfig,'userdata',D);
            end

            % modify plotted time window (goto, ...)
            if ismember(4,flags)
                ud = get(D.PSD.handles.gpa,'userdata');
                xw = floor(D.PSD.VIZU.xlim);
                xw(1) = max([1,xw(1)]);
                spm_DisplayTimeSeries('update',D.PSD.handles.gpa,xw);
                sw = diff(xw);
                set(ud.v.handles.hslider,'value',mean(xw),...
                    'min',1+sw/2,'max',ud.v.nt-sw/2,...
                    'sliderstep',.1*[sw/(ud.v.nt-1) 4*sw/(ud.v.nt-1)]);
                set(handles.hfig,'userdata',D);
            end


        case 2

            if strcmp(transformtype(D),'time')

                Ntrials = length(trN);
                v_data = zeros(size(VIZU.montage.M,1),...
                    size(D,2),Ntrials);
                for i=1:Ntrials
                    v_datai                 = D(:,:,trN(i));
                    v_datai(isnan(v_datai)) = 0;
                    v_datai                 = full(VIZU.montage.M)*v_datai;
                    v_datai                 = VIZU.visu_scale*(v_datai);
                    v_data(:,:,i)           = v_datai;
                end
                % Create graphical objects if absent
                if ~isfield(handles,'PLOT')
                    miY = min(v_data(~isnan(v_data(:))));
                    maY = max(v_data(~isnan(v_data(:))));

                    if (isempty(miY) && isempty(maY)) || ...
                            (miY == 0 && maY == 0)
                        miY = -eps;
                        maY = eps;
                    else
                        miY = miY - miY.*1e-3;
                        maY = maY + maY.*1e-3;
                    end

                    cmenu = channelMenu(handles.hfig);
                    for i=1:length(VIZU.visuSensors)
                        status = badchannels(D,VIZU.visuSensors(i));
                        if ~status
                            color = [1 1 1];
                        else
                            color = 0.75*[1 1 1];
                        end
                        set(handles.fra(i),'uicontextmenu',cmenu);
                        set(handles.axes(i),'color',color,...
                            'ylim',[miY maY]./VIZU.visu_scale);
                        handles.PLOT.p(:,i) = plot(handles.axes(i),...
                            squeeze(v_data(i,:,:)),...
                            'uicontextmenu',cmenu,'userdata',i,'tag',...
                                'plotEEG');
                    end
                    % Update axes limits and channel names
                    D.PSD.handles = handles;
                else
                    % scroll through data
                    for i=1:length(VIZU.visuSensors)
                        for j=1:Ntrials
                            set(handles.PLOT.p(j,i),'ydata',v_data(i,:,j));
                        end
                    end
                end
                % Update scale axes
                dz = (abs(diff(get(handles.axes(1),...
                    'ylim'))))./VIZU.visu_scale;
                set(handles.scale,'yticklabel',num2str(dz));
                set(handles.hfig,'userdata',D);
                axes(D.PSD.handles.scale)

            else %---- Time-frequency data !! ----%

                cmenu = channelMenu(handles.hfig);
                for i=1:length(VIZU.visuSensors)
                    if D.nsamples==1
                        datai = squeeze(D(VIZU.visuSensors(i),:,:,trN));
                    else
                        datai = squeeze(D(VIZU.visuSensors(i),:,:,trN(1)));
                    end

                    miY = min(datai(~isnan(datai(:))));
                    maY = max(datai(~isnan(datai(:))));

                    if (isempty(miY) && isempty(maY)) || ...
                            (miY == 0 && maY == 0)
                        miY = -eps;
                        maY = eps;
                    else
                        miY = miY - miY.*1e-3;
                        maY = maY + maY.*1e-3;
                    end

                    if D.nsamples == 1
                        status = badchannels(D,VIZU.visuSensors(i));
                        if ~status
                            color = [1 1 1];
                        else
                            color = 0.75*[1 1 1];
                        end
                        set(handles.fra(i),'uicontextmenu',cmenu);
                        set(handles.axes(i),'color',color,...
                            'ylim',[miY maY]./VIZU.visu_scale);

                        D.PSD.handles.PLOT.im(:,i) = plot(datai,...
                            'parent',handles.axes(i),...
                            'tag','plotEEG',...
                            'userdata',i,...
                            'hittest','off');
                    else
                        D.PSD.handles.PLOT.im(i) = image(datai,...
                            'parent',handles.axes(i),...
                            'CDataMapping','scaled',...
                            'tag','plotEEG',...
                            'userdata',i,...
                            'hittest','off');
                    end
                    set(handles.fra(i),'uicontextmenu',cmenu);
                end
                colormap(jet)
                % This normalizes colorbars across channels and trials:
                for i=1:length(VIZU.visuSensors)
                    clim(handles.axes(i),VIZU.ylim);
                end
                set(handles.hfig,'userdata',D);

            end
    end


else  % source space

    % get model/trial info
    VIZU = D.PSD.source.VIZU;
    isInv = VIZU.isInv;
    Ninv = length(isInv);
    invN = VIZU.isInv(D.PSD.source.VIZU.current);
    F  = VIZU.F;
    ID = VIZU.ID;
    model = D.inv{invN}.inverse;
    t0 = get(D.PSD.handles.BUTTONS.slider_step,'value');
    tmp = (model.pst-t0).^2;
    indTime = find(tmp==min(tmp));
    gridTime = model.pst(indTime);

    if isfield(VIZU,'lineTime') && isgraphics(VIZU.lineTime)
        % simple time scroll: move the time line, update mesh's texture
        set(VIZU.lineTime,'xdata',[gridTime;gridTime]);
        tex = VIZU.J(:,indTime);
        set(D.PSD.handles.mesh,'facevertexcdata',tex)
        sourceClim(D.PSD.handles.axes,VIZU.J,model.pst,indTime);
        set(D.PSD.handles.BUTTONS.slider_step,'value',gridTime)

    else % no time line yet: another source recon is shown
        % get the inverse model info
        str = getInfo4Inv(D,invN);
        set(D.PSD.handles.infoText,'string',str);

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
            else
                cla(D.PSD.handles.BMCplot);
                set(D.PSD.handles.BMCplot,...
                    'xtick',[],...
                    'xticklabel',{});
            end
        end

        % get model/trial time series
        D.PSD.source.VIZU.J = zeros(model.Nd,size(model.T,1));
        c = conditionIndex(D,model,trN(1));
        D.PSD.source.VIZU.J(model.Is,:) = model.J{c}*model.T';
        D.PSD.source.VIZU.miJ = min(min(D.PSD.source.VIZU.J));
        D.PSD.source.VIZU.maJ = max(max(D.PSD.source.VIZU.J));
        % modify mesh/texture and add spheres...
        tex = D.PSD.source.VIZU.J(:,indTime);
        sourceClim(D.PSD.handles.axes,D.PSD.source.VIZU.J,model.pst,...
            indTime);
        set(D.PSD.handles.mesh,...
            'Vertices',D.inv{invN}.mesh.tess_mni.vert,...
            'Faces',D.inv{invN}.mesh.tess_mni.face,...
            'facevertexcdata',tex);
        deleteHandles(D.PSD.handles,'dipSpheres');
        if isfield(D.inv{invN}.inverse,'dipfit') ||...
                ~isequal(D.inv{invN}.inverse.xyz,zeros(1,3))
            if isfield(D.inv{invN}.inverse,'dipfit')
                xyz = D.inv{invN}.inverse.dipfit.Lpos;
                radius = D.inv{invN}.inverse.dipfit.radius;
            else
                xyz = D.inv{invN}.inverse.xyz';
                radius = D.inv{invN}.inverse.rad(1);
            end
            Np  = size(xyz,2);
            [x,y,z] = sphere(20);
            axes(D.PSD.handles.axes)
            for i=1:Np
                D.PSD.handles.dipSpheres(i) = patch(...
                    surf2patch(x.*radius+xyz(1,i),...
                    y.*radius+xyz(2,i),z.*radius+xyz(3,i)));
                set(D.PSD.handles.dipSpheres(i),'facecolor',[1 1 1],...
                    'edgecolor','none','facealpha',0.5,...
                    'tag','dipSpheres');
            end
        end
        % modify time series plot itself
        switch D.PSD.source.VIZU.timeCourses
            case 1
                Jp(1,:) = min(D.PSD.source.VIZU.J,[],1);
                Jp(2,:) = max(D.PSD.source.VIZU.J,[],1);
                D.PSD.source.VIZU.plotTC = plot(D.PSD.handles.axes2,...
                    model.pst,Jp','color',0.5*[1 1 1]);
                set(D.PSD.handles.axes2,'hittest','off')
                % Add virtual electrode (source with the largest
                % absolute value), and its 90% credible interval
                [~,ve] = max(max(abs(D.PSD.source.VIZU.J),[],2));
                D.PSD.source.VIZU.ve =ve;
                Jve = D.PSD.source.VIZU.J(D.PSD.source.VIZU.ve,:);
                set(D.PSD.handles.axes2,'nextplot','add')
                if isfield(model,'qC') && isfield(model,'qV')
                    qC  = model.qC(ve).*diag(model.qV)';
                    ci  = 1.64*sqrt(qC);
                    D.PSD.source.VIZU.pve2 = plot(D.PSD.handles.axes2,...
                        model.pst,Jve +ci,'b:',model.pst,Jve -ci,'b:');
                end
                D.PSD.source.VIZU.pve = plot(D.PSD.handles.axes2,...
                    model.pst,Jve,'color','b');
                set(D.PSD.handles.axes2,'nextplot','replace')
            otherwise
                % this is meant to be extended for displaying something
                % else than just J (e.g. J^2, etc...)
        end
        grid(D.PSD.handles.axes2,'on')
        box(D.PSD.handles.axes2,'on')
        xlabel(D.PSD.handles.axes2,'peri-stimulus time (ms)')
        ylabel(D.PSD.handles.axes2,'sources intensity')
        % add time line repair
        set(D.PSD.handles.axes2,...
            'ylim',[D.PSD.source.VIZU.miJ,D.PSD.source.VIZU.maJ],...
            'xlim',[D.PSD.source.VIZU.pst(1),D.PSD.source.VIZU.pst(end)],...
            'nextplot','add');
        D.PSD.source.VIZU.lineTime = line('parent',D.PSD.handles.axes2,...
            'xdata',[gridTime;gridTime],...
            'ydata',[D.PSD.source.VIZU.miJ,D.PSD.source.VIZU.maJ]);
        set(D.PSD.handles.axes2,'nextplot','replace',...
            'tag','plotEEG');
        % change time slider value if out of bounds
        set(D.PSD.handles.BUTTONS.slider_step,'value',gridTime)
        % update data structure
        set(handles.hfig,'userdata',D);

    end


end


%% Switch 'bad channel' status
function [] = switchBC(src,~)
% Toggle the bad status of the channel whose menu was opened
ind = get(get(src,'Parent'),'UserData');
D = get(ancestor(src,'figure'),'userdata');
f = modalityField(D.PSD.VIZU.modality);
I = D.PSD.(f).I;
status = badchannels(D,I(ind));
if status
    status = 0;
    lineStyle = '-';
    color = [1 1 1];
else
    status = 1;
    lineStyle = ':';
    color = 0.75*[1 1 1];
end
D= badchannels(D,I(ind),status);
set(D.PSD.handles.hfig,'userdata',D);
switch D.PSD.VIZU.type
    case 1
        set(D.PSD.handles.PLOT.p(ind),'lineStyle',lineStyle);
    case 2
        set(D.PSD.handles.axes(ind),'Color',color);
end

showModified(D);

%% Set the time of the scalp interpolation window to the time clicked
function clickScalpTime(h,evt)
hf = ancestor(h,'figure');
if ~strcmp(get(hf,'SelectionType'),'normal'), return; end  % menus
D  = get(hf,'userdata');
if ~isfield(D.PSD.handles,'scalpSlider'), return; end
sl = D.PSD.handles.scalpSlider;
if ~isscalar(sl) || ~isgraphics(sl), return; end
x  = round(evt.IntersectionPoint(1));
x  = min(max(x, get(sl,'Min')), get(sl,'Max'));
set(sl,'Value',x);
cb = get(sl,'Callback');
if iscell(cb), cb = cb{1}; end
cb(sl,[]);

%% Show the 3D sensor positions of one modality on the canonical meshes
function showSensors(D,modality)
% modality - 'EEG' or 'MEG'. Coregistered positions (from the last
% inversion) are used when there are any, else the positions in D.
pos3d = [];
if isfield(D,'inv') && ~isempty(D.inv) && isfield(D.inv{end},'datareg')
    for i = 1:numel(D.inv{end}.datareg)
        dr = D.inv{end}.datareg(i);
        if isequal(dr.modality,modality)
            % (files from older SPM versions store the sensors with
            % 'pnt' instead of 'chanpos': bring them up to date)
            sens  = ft_datatype_sens(dr.sensors);
            pos3d = spm_eeg_inv_transform_points(dr.toMNI,sens.chanpos);
        end
    end
    figname = ['Coregistred ',modality,' sensor positions'];
end
if isempty(pos3d)
    sens = sensors(D,modality);
    if isempty(sens), return; end
    if strcmp(modality,'EEG')
        pos3d = sens.chanpos(D.PSD.EEG.I,:);
    else
        pos3d = sens.chanpos;
    end
    figname = ['Uncoregistred ',modality,' sensor positions'];
end
if isempty(pos3d), return; end
if strcmp(modality,'EEG')
    labels = D.PSD.EEG.VIZU.montage.clab;
else
    labels = {};
    for f = {'MEG','MEGPLANAR','MEGCOMB'}
        if ~isempty(D.PSD.(f{1}).VIZU)
            labels = [labels, D.PSD.(f{1}).VIZU.montage.clab]; %#ok<AGROW>
        end
    end
end
% canonical cortex and scalp, then the sensors
opt.figname = figname;
o = spm_eeg_render(fullfile(spm('Dir'),'canonical',...
    'cortex_5124.surf.gii'),opt);
opt.hfig = o.handles.fi;
opt.ParentAxes = o.handles.ParentAxes;
o = spm_eeg_render(fullfile(spm('Dir'),'canonical',...
    'scalp_2562.surf.gii'),opt);
set(o.handles.p,'FaceAlpha',0.75)
set(o.handles.transp,'value',0.75)
set(opt.ParentAxes,'nextplot','add')
plot3(opt.ParentAxes,pos3d(:,1),pos3d(:,2),pos3d(:,3),'.');
if numel(labels) == size(pos3d,1)
    text(pos3d(:,1),pos3d(:,2),pos3d(:,3),labels,'parent',opt.ParentAxes);
end
axis(opt.ParentAxes,'equal')
axis(opt.ParentAxes,'tight')
axis(opt.ParentAxes,'off')

%% Delete the graphics objects in field name of structure s, if any
function deleteHandles(s,name)
if isfield(s,name)
    h = s.(name);
    delete(h(isgraphics(h)));
end

%% Whether the axes of the standard display exist
function tf = hasStandardAxes(D)
tf = isfield(D.PSD.handles,'axes') && isscalar(D.PSD.handles.axes) && ...
    isgraphics(D.PSD.handles.axes);

%% Field of D.PSD for the channels of a tab
function f = modalityField(modality)
% 'eeg' -> 'EEG', 'meg' -> 'MEG', 'megplanar' -> 'MEGPLANAR',
% 'megcomb' -> 'MEGCOMB', 'other' -> 'other'
if strcmp(modality,'other')
    f = 'other';
else
    f = upper(modality);
end

%% Display filter and montage settings
function ds = displaySettings(D)
% filter  - [high-pass low-pass notch] in Hz, NaN for none
% montage - 'none' or 'average'
ds = struct('filter',[NaN NaN NaN],'montage','none');
if isfield(D.PSD.VIZU,'display'), ds = D.PSD.VIZU.display; end

%% Matrix applied to the data of the standard display
function M = displayMatrix(D,VIZU)
% Channel selection and scale, then the display montage
M = VIZU.visu_scale*full(VIZU.montage.M);
if strcmp(displaySettings(D).montage,'average')
    good = ~badchannels(D,VIZU.visuSensors(:));
    if any(good)
        M = M - mean(M(good,:),1);
    end
end

%% Filter applied to each window of the standard display
function F = displayFilter(D)
% Butterworth filters, run forwards and backwards (no phase shift)
f  = displaySettings(D).filter;
fs = D.fsample;
if all(isnan(f)), F = []; return; end
fun = {};
if ~isnan(f(1)) && f(1) < fs/2
    fun{end+1} = @(y) ft_preproc_highpassfilter(y,fs,f(1),5,'but',...
        'twopass');
end
if ~isnan(f(2)) && f(2) < fs/2
    fun{end+1} = @(y) ft_preproc_lowpassfilter(y,fs,f(2),5,'but','twopass');
end
if ~isnan(f(3)) && f(3)+1 < fs/2
    fun{end+1} = @(y) ft_preproc_bandstopfilter(y,fs,f(3)+[-1 1],4,...
        'but','twopass');
end
if isempty(fun), F = []; return; end
F.fun = @(y) applyAll(fun,y);
F.pad = round(fs*min(10, 3/min(f(~isnan(f)))));

function y = applyAll(fun,y)
for i = 1:numel(fun)
    y = fun{i}(y);
end

%% Whether the standard display of a channel tab is shown
function tf = isStandardDisplay(D)
tf = isa(D,'meeg') && isfield(D,'PSD') && isstruct(D.PSD) && ...
    ismember(D.PSD.VIZU.modality,{'eeg','meg','megplanar','megcomb',...
        'other'}) && ...
    D.PSD.VIZU.type == 1 && isfield(D.PSD.handles,'axes');

%% Whether a button exists, is visible and is enabled
function tf = isActive(b,name)
tf = isfield(b,name) && isgraphics(b.(name)) && ...
    strcmp(get(b.(name),'Visible'),'on') && strcmp(get(b.(name),...
        'Enable'),'on');

%% Select the next (d = 1) or previous (d = -1) trial in the trial list
function stepTrial(D,d)
if ~isfield(D.PSD.handles.BUTTONS,...
    'list1') || ~isgraphics(D.PSD.handles.BUTTONS.list1)
    return
end
l = D.PSD.handles.BUTTONS.list1;
n = numel(cellstr(get(l,'String')));
v = get(l,'Value');
set(l,'Value',min(max(v(1)+d,1),n));
set(D.PSD.handles.hfig,'CurrentObject',l);
spm_eeg_review_callbacks('select','switch');

%% Show whether the data have unsaved changes
function showModified(D)
% The SAVE button turns red and the window title says so. Each change of
% the data is also recorded for undo (see trackEdits).
d  = rmfield(D,{'PSD'});
d1 = history(d,1,2,3); %reset history to []
d0 = history(D.PSD.D0,1,2,3); %reset history to []
hf = D.PSD.handles.hfig;
trackEdits(hf,d,d1);
name = getappdata(hf,'reviewFigureName');
if isequaln(d1,d0)
    set(D.PSD.handles.BUTTONS.pop1,...
        'BackgroundColor',[0.8314 0.8157 0.7843])
    set(hf,'Name',name);
else
    set(D.PSD.handles.BUTTONS.pop1,...
        'BackgroundColor',[1 0.5 0.5])
    set(hf,'Name',[name,' - unsaved changes']);
end


%% Record the data before each edit, for undo
function trackEdits(hf,d,d1)
% d  - the data now (meeg object without the reviewer's state)
% d1 - the same, with its history reset, for comparison
% The figure's appdata 'reviewUndo' holds the data as last seen (.last)
% and the data before each edit that can be undone (.undo) or redone
% (.redo). A new edit clears what could be redone.
maxUndo = 100;
st = getappdata(hf,'reviewUndo');
if isempty(st)
    st = struct('last',d,'undo',{{}},'redo',{{}});
elseif ~isequaln(history(st.last,1,2,3),d1)
    st.undo{end+1} = st.last;
    st.undo = st.undo(max(1,end-maxUndo+1):end);
    st.redo = {};
    st.last = d;
else
    return
end
setappdata(hf,'reviewUndo',st);

%% Labels of the trial list, from the conditions and bad flags
function D = refreshTrialLabels(D)
if ~strcmp(D.PSD.type,'epoched'), return; end
for i = 1:D.ntrials
    if strcmp(D.type,'single')
        if badtrials(D,i), lab = ' (bad)'; else, lab = ' (not bad)'; end
        D.PSD.trials.TrLabels{i} = ['Trial ',num2str(i),': ',...
            char(conditions(D,i)),lab];
    else
        D.PSD.trials.TrLabels{i} = ['Trial ',num2str(i),' (average of ',...
            num2str(repl(D,i)),' events): ',char(conditions(D,i))];
    end
end
if isfield(D.PSD.handles,'BUTTONS') && isfield(D.PSD.handles.BUTTONS,...
    'list1') ...
        && isgraphics(D.PSD.handles.BUTTONS.list1)
    set(D.PSD.handles.BUTTONS.list1,'String',D.PSD.trials.TrLabels);
end

%% Context menu of the channels
function cmenu = channelMenu(hf)
% One menu is shared by all channels of the figure. Its items are set
% for the clicked channel (UserData of the clicked object) when it opens.
cmenu = findobj(hf,'Type','uicontextmenu','Tag','channelMenu');
if ~isempty(cmenu)
    cmenu = cmenu(1);
    return
end
cmenu = uicontextmenu(hf,'Tag','channelMenu',...
    'ContextMenuOpeningFcn',@updateChannelMenu);
uimenu(cmenu,'Label','channel','Tag','channelInfo',...
    'callback',@plotChannel);
uimenu(cmenu,'Label','type','Tag','channelType');
uimenu(cmenu,'Label','bad','Tag','channelBad',...
    'callback',@switchBC,...
    'BusyAction','cancel',...
    'Interruptible','off');
% Display filter and montage (standard display only)
uimenu(cmenu,'Label','Display filter...','Separator','on',...
    'Tag','displayFilter',...
    'callback',@(~,~) spm_eeg_review_callbacks('visu','displayFilter'));
hm = uimenu(cmenu,'Label','Display montage','Tag','displayMontage');
uimenu(hm,'Label','As recorded','Tag','montageNone',...
    'callback',...
        @(~,~) spm_eeg_review_callbacks('visu','displayMontage','none'));
uimenu(hm,'Label','Average reference','Tag','montageAverage',...
    'callback',...
        @(~,~) spm_eeg_review_callbacks('visu','displayMontage','average'));
% Extra plots, in new windows (see spm_eeg_review_plots)
uimenu(cmenu,'Label','Power spectrum of the data shown','Separator','on',...
    'Tag','plotSpectrum','callback',@(~,...
        ~) spm_eeg_review_plots('spectrum'));
uimenu(cmenu,'Label','Butterfly plot of the data shown',...
    'Tag','plotButterfly','callback',@(~,...
        ~) spm_eeg_review_plots('butterfly'));
uimenu(cmenu,'Label','Trial summary (variance, range, kurtosis)',...
    'Tag','plotSummary','callback',@(~,~) spm_eeg_review_plots('summary'));
uimenu(cmenu,'Label','ERP image of this channel','Tag','plotERPimage',...
    'callback',@(o,~) spm_eeg_review_plots('erpimage',...
    get(get(o,'Parent'),'UserData')));

%% Set the channel menu for the clicked channel
function updateChannelMenu(cmenu,~)
hf = ancestor(cmenu,'figure');
D  = get(hf,'userdata');
h  = get(hf,'CurrentObject');
if ~isa(D,'meeg') || isempty(h), return; end
i  = get(h,'UserData');
if ~isnumeric(i) || ~isscalar(i) || i < 1, return; end
VIZU = D.PSD.(modalityField(D.PSD.VIZU.modality)).VIZU;
c = VIZU.visuSensors(i);
set(cmenu,'UserData',i);
set(findobj(cmenu,'Tag','channelInfo'),...
    'Label',['channel ',num2str(c),': ',VIZU.montage.clab{i}]);
set(findobj(cmenu,'Tag','channelType'),...
    'Label',['type: ',char(chantype(D,c))]);
set(findobj(cmenu,'Tag','channelBad'),...
    'Label',['bad: ',num2str(badchannels(D,c))],...
    'Visible',onoff(strcmp(transformtype(D),'time') || D.nsamples == 1));
isTime = strcmp(transformtype(D),'time') && D.nsamples > 1;
ds = displaySettings(D);
f  = ds.filter;
lab = 'Display filter...';
if any(~isnan(f))
    parts = {};
    if ~isnan(f(1)), parts{end+1} = sprintf('high-pass %g Hz',f(1)); end
    if ~isnan(f(2)), parts{end+1} = sprintf('low-pass %g Hz',f(2)); end
    if ~isnan(f(3)), parts{end+1} = sprintf('notch %g Hz',f(3)); end
    lab = ['Display filter (',strjoin(parts,', '),')...'];
end
isStd = D.PSD.VIZU.type == 1 && isTime;
set(findobj(cmenu,'Tag','displayFilter'),'Label',lab,'Visible',...
    onoff(isStd));
set(findobj(cmenu,'Tag','displayMontage'),'Visible',onoff(isStd));
set(findobj(cmenu,'Tag','montageNone'),...
    'Checked',onoff(strcmp(ds.montage,'none')));
set(findobj(cmenu,'Tag','montageAverage'),...
    'Checked',onoff(strcmp(ds.montage,'average')));
set(findobj(cmenu,'-regexp','Tag','plot(Spectrum|Butterfly)'),...
    'Visible',onoff(isTime));
set(findobj(cmenu,'-regexp','Tag','plot(Summary|ERPimage)'),...
    'Visible',onoff(isTime && strcmp(D.type,'single')));

%% Plot the channel whose menu was opened (scalp display only)
function plotChannel(src,~)
D = get(ancestor(src,'figure'),'userdata');
if D.PSD.VIZU.type == 2
    plotScalpData(D, get(get(src,'Parent'),'UserData'));
end

%% 'on' or 'off'
function str = onoff(tf)
if tf, str = 'on'; else, str = 'off'; end

%% Define menu event
function [] = psd_defineMenuEvent(re)
% Attach the event context menu to the event lines re
% All the actions which are accessible using the right mouse click on an
% event are defined here. One menu is shared by all events of a figure:
% its first item is updated with the clicked event when it opens.

if isempty(re), return; end
hf    = ancestor(re(1),'figure');
cmenu = findobj(hf,'Type','uicontextmenu','Tag','eventMenu');
if isempty(cmenu)
    cmenu = uicontextmenu(hf,'Tag','eventMenu',...
        'ContextMenuOpeningFcn',@updateEventMenu);
    % Display basic info (set when the menu opens)
    uimenu(cmenu,'label','--- EVENT ---','enable','off','Tag','eventInfo');
    % Properties editor
    uimenu(cmenu,'separator','on','label','Edit event properties',...
        'callback',...
            @(~,~) spm_eeg_review_callbacks('menuEvent',...
            'EventProperties',0),...
        'BusyAction','cancel',...
        'Interruptible','off');
    % Go to next event of the same type
    hc = uimenu(cmenu,'label','Go to iso-type closest event');
    uimenu(hc,'label','forward','callback',...
        @(~,~) spm_eeg_review_callbacks('menuEvent','goto',1),...
        'BusyAction','cancel',...
        'Interruptible','off');
    uimenu(hc,'label','backward','callback',...
        @(~,~) spm_eeg_review_callbacks('menuEvent','goto',0),...
        'BusyAction','cancel',...
        'Interruptible','off');
    % Delete action
    uimenu(cmenu,'label','Delete event','callback',...
        @(~,~) spm_eeg_review_callbacks('menuEvent','deleteEvent',0),...
        'BusyAction','cancel',...
        'Interruptible','off');
else
    cmenu = cmenu(1);
end
% Highlighting the selection
set(re,'buttondownfcn',...
    @(~,~) spm_eeg_review_callbacks('menuEvent','click',0),...
    'uicontextmenu',cmenu);

%% Show the clicked event in the first item of the event menu
function updateEventMenu(cmenu,~)
hf = ancestor(cmenu,'figure');
re = get(hf,'CurrentObject');
D  = get(hf,'userdata');
if ~(isgraphics(re,'line') || isgraphics(re,'patch')) || ...
        ~isnumeric(get(re,'userdata')) || ~isa(D,'meeg')
    return
end
i  = get(re,'userdata');
ev = events(D,1);
if isempty(i) || i > numel(ev), return; end
info = ['--- EVENT #',num2str(i),' /',num2str(numel(ev)),...
    ' (type= ',num2str(ev(i).type),', value= ',...
        num2str(ev(i).value),') ---'];
set(findobj(cmenu,'Tag','eventInfo'),'label',info);

%% Times (in samples) and colours of the event lines
function [t, col] = eventLineData(Events, fs)
% Events with the same type and value share one of 7 colours
if isempty(Events)
    t   = zeros(1,0);
    col = zeros(0,3);
    return
end
t   = [Events.time].*fs;
col = lines(7);
x1 = {Events.type}';
x1(cellfun(@isempty, x1)) = {''};
if iscellstr(x1) %#ok<ISCLSTR> (table cells)
    [~,~,j1] = unique(x1);
else
    [~,~,j1] = unique(cell2mat(x1));
end
x2 = {Events.value}';
isnum  = cellfun(@(v) isnumeric(v) && isscalar(v), x2);
ischr  = cellfun(@ischar, x2);
j2     = ones(numel(x2),1);         % empty or other values
if any(isnum)
    [~,~,k] = unique(cell2mat(x2(isnum)));
    j2(isnum) = k + 1;
end
if any(ischr)
    [~,~,k] = unique(x2(ischr));
    j2(ischr) = k + max([1; j2(isnum)]);
end
[~,~,ja] = unique([j1(:), j2(:)],'rows');
col = col(mod(ja(:)+7,7)+1,:);

%% Set the events drawn in the axes of the standard display
function setEventLines(ax, Events, fs, ylim)
% Events are drawn as vertical lines with a shared context menu. When
% there are many, only those inside the time window exist: they are
% created and deleted when the window moves (see refreshEventLines).
old = getappdata(ax,'reviewEvents');
if ~isempty(old)
    delete(old.h(isgraphics(old.h)));
end
[ev.t, ev.col] = eventLineData(Events, fs);
ev.dur  = eventBandDurations(Events, fs);
ev.h    = gobjects(1, numel(ev.t));
ev.ylim = ylim;
setappdata(ax,'reviewEvents',ev);
if ~isappdata(ax,'reviewEventsListener')
    l = addlistener(ax,'XLim','PostSet',@(~,~) refreshEventLines(ax));
    setappdata(ax,'reviewEventsListener',l);
end
refreshEventLines(ax);

%% Create the event lines that should be visible, delete the others
function refreshEventLines(ax)
maxAll = 500;   % below this number of events, all are drawn
if ~isgraphics(ax), return; end
ev = getappdata(ax,'reviewEvents');
if isempty(ev) || isempty(ev.t), return; end
drawn = isgraphics(ev.h);
if numel(ev.t) <= maxAll
    show = true(size(ev.t));
else
    xl   = get(ax,'XLim');
    show = ev.t + ev.dur >= xl(1) & ev.t <= xl(2);
end
delete(ev.h(drawn & ~show));
ev.h(drawn & ~show) = gobjects(1);
new = find(show & ~drawn);
if ~isempty(new)
    band = new(ev.dur(new) > 0);
    line = new(ev.dur(new) == 0);
    ev.h(line) = plotEventLines(ax, ev.t(line), ev.ylim, ev.col(line,:),...
        line);
    ev.h(band) = plotEventBands(ax, ev.t(band), ev.dur(band), ev.ylim,...
        band);
    psd_defineMenuEvent(ev.h(new));
end
setappdata(ax,'reviewEvents',ev);

%% Durations (in samples) of the events drawn as bands
function dur = eventBandDurations(Events, fs)
% Artefact events (bad segments, type 'artefact...') with a duration are
% drawn as shaded bands; the other events as lines (duration 0 here).
dur = zeros(1, numel(Events));
if isempty(Events), return; end
d = {Events.duration};
d(cellfun(@isempty, d)) = {0};
isArt = cellfun(@(x) ischar(x) && startsWith(x,'artefact'), {Events.type});
dur(isArt) = [d{isArt}].*fs;

%% Draw bad segments as shaded bands, one patch each
function h = plotEventBands(ax, t, dur, ylim, ind)
h = gobjects(1, numel(t));
for i = 1:numel(t)
    h(i) = patch(ax, t(i) + [0 dur(i) dur(i) 0], ylim([1 1 2 2]),...
        [1 0 0], 'FaceAlpha', 0.15, 'EdgeColor', 'none',...
        'UserData', ind(i), 'Tag', 'badSegment');
end

%% Draw events as vertical lines, in one call
function h = plotEventLines(ax, t, ylim, col, ind)
% t   - times of the events (in samples)
% col - one colour per event (one row each)
% ind - index of each event in the list of events
t = t(:)';
h = line(ax, [t; t], repmat(ylim(:),1,numel(t)), 'Clipping','on');
set(h, {'Color'}, num2cell(col,2), {'UserData'}, num2cell(ind(:)));
h = h(:)';

%% Get info about source reconstruction
function str = getInfo4Inv(D,invN)
% Lines of text describing inversion invN (missing fields: 'undefined')
inv = D.inv{invN};
inverse = inv.inverse;
str{1} = ['Label: ',inv.comment{1}];
str{2} = ['Date: ',strjoin(cellstr(inv.date),', ')];
if isfield(inverse,'modality')
    mod = inverse.modality;
elseif isfield(inv,'modality')              % older inversions
    mod = inv.modality;
else
    mod = '?';
end
str{3} = ['Modality: ',strjoin(cellstr(mod),' ')];
if strcmp(inv.method,'Imaging')
    source = 'distributed';
else
    source = 'equivalent current dipoles';
end
str{4} = ['Source model: ',source,' (',inv.method,')'];
if isfield(inverse,'Is') && isfield(inverse,'Nd')
    str{5} = ['Nb of included dipoles: ',num2str(length(inverse.Is)),...
        ' / ',num2str(inverse.Nd)];
else
    str{5} = 'Nb of included dipoles: undefined';
end
if isfield(inverse,'type')
    str{6} = ['Inversion method: ',inverse.type];
else
    str{6} = 'Inversion method: undefined';
end
if isfield(inverse,'woi')
    woi = inverse.woi([1 end]);
elseif isfield(inverse,'pst')
    woi = inverse.pst([1 end]);
else
    woi = [];
end
if isempty(woi)
    str{7} = 'Time window: undefined';
else
    str{7} = ['Time window: ',num2str(floor(woi(1))),' to ',...
        num2str(floor(woi(2))),' ms'];
end
if isfield(inverse,'Han')
    if inverse.Han, han = 'yes'; else, han = 'no'; end
    str{8} = ['Hanning: ',han];
else
    str{8} = 'Hanning: undefined';
end
if isfield(inverse,'lpf') && isfield(inverse,'hpf')
    str{9} = ['Band pass filter: ',num2str(inverse.lpf),' to ',...
        num2str(inverse.hpf),'Hz'];
else
    str{9} = 'Band pass filter: default';
end
if isfield(inverse,'T')
    str{10} = ['Nb of temporal modes: ',num2str(size(inverse.T,2))];
else
    str{10} = 'Nb of temporal modes: undefined';
end
if isfield(inverse,'R2')
    str{11} = ['Variance accounted for: ',num2str(inverse.R2),' %'];
else
    str{11} = 'Variance accounted for: undefined';
end
if isfield(inverse,'F')
    str{12} = ['Log model evidence (free energy): ',num2str(inverse.F)];
else
    str{12} = 'Log model evidence (free energy): undefined';
end


%% Get data info
function str = getInfo4Data(D)
str{1} = ['File name: ',fullfile(D.path,D.fname)];
str{2} = ['Type: ',D.type];
if ~strcmp(transformtype(D),'time')
    str{2} = [str{2},' (time-frequency data, from ',...
        num2str(frequencies(D,1)),'Hz to ',...
        num2str(frequencies(D,length(frequencies(D)))),'Hz'];
    if strcmp(transformtype(D),'TF')
        str{2} = [str{2},')'];
    else
        str{2} = [str{2},': phase)'];
    end
end
delta_t = D.nsamples./D.fsample;
gridTime = (1:D.nsamples)./D.fsample + D.timeonset;
str{3} = ['Number of time samples: ',num2str(D.nsamples),' (',...
    num2str(delta_t),' sec, from ',...
    num2str(gridTime(1)),'s to ',num2str(gridTime(end)),'s)'];
str{4} = ['Time sampling frequency: ',num2str(D.fsample),' Hz'];
nb = length(find(badchannels(D)));
str{5} = ['Number of channels: ',num2str(D.nchannels),' (',num2str(nb),...
    ' bad channels)'];
nb = length(badtrials(D));
if strcmp(D.type,'continuous')
    Events = events(D,1);
    if ~isempty(Events)
        str{6} = ['Number of events: ',num2str(length(Events))];
    else
        str{6} = ['Number of events: ',num2str(0)];
    end
else
    str{6} = ['Number of trials: ',num2str(D.ntrials),' (',num2str(nb),...
        ' bad trials)'];
end

%% extracting data from uitable
function [D] = getUItable(D)
ht = D.PSD.handles.infoUItable;
cn = get(ht,'ColumnName');
table = get(ht,'Data');
emptyTable = all(all(cellfun('isempty', table)));


if length(cn) == 5  % channel info
    if ~emptyTable
        nc = D.nchannels;

        if isa(table(:, 1), 'char')
            newlabels = {table(:, 1)};
        else
            newlabels = cell(table(:, 1));
        end

        valid     = find(~cellfun(@isempty, newlabels));
        D = chanlabels(D, valid, newlabels(valid));

        if isa(table(:, 2), 'char')
            newtypes = {table(:, 2)};
        else
            newtypes  = cell(table(:, 2));
        end
        valid     = find(~cellfun(@isempty, newtypes));
        D = chantype(D, valid, newtypes(valid));

        if isa(table(:, 3), 'char')
            newbad = {table(:, 3)};
        else
            newbad    = cell(table(:, 3));
        end
        valid     = find(~cellfun(@isempty, newbad));
        bad       = strcmp(newbad(valid), 'yes');
        good      = strcmp(newbad(valid), 'no');
        D = badchannels(D, valid(bad), 1);
        D = badchannels(D, valid(good), 0);

        if isa(table(:, 5), 'char')
            newunits  = {table(:, 5)};
        else
            newunits  = cell(table(:, 5));
        end
        valid     = find(~cellfun(@isempty, newunits));
        D = units(D, valid, newunits(valid));

        % Find indices of channel types (these might have been changed)
        D.PSD.EEG.I  = indchantype(D,'EEG');
        D.PSD.MEG.I  = sort(indchantype(D,'MEG'));
        D.PSD.MEGPLANAR.I  = indchantype(D,'MEGPLANAR');
        D.PSD.MEGCOMB.I  = indchantype(D,'MEGCOMB');
        D.PSD.other.I = setdiff(1:nc, ...
            [D.PSD.EEG.I(:);D.PSD.MEG.I(:);D.PSD.MEGPLANAR.I(:);...
    D.PSD.MEGCOMB.I(:)]);
        if ~isempty(D.PSD.EEG.I)
            [out] = spm_eeg_review_callbacks('get','VIZU',D.PSD.EEG.I);
            D.PSD.EEG.VIZU = out;
        else
            D.PSD.EEG.VIZU = [];
        end
        if ~isempty(D.PSD.MEG.I)
            [out] = spm_eeg_review_callbacks('get','VIZU',D.PSD.MEG.I);
            D.PSD.MEG.VIZU = out;
        else
            D.PSD.MEG.VIZU = [];
        end
        if ~isempty(D.PSD.MEGPLANAR.I)
            [out] = spm_eeg_review_callbacks('get','VIZU',...
                D.PSD.MEGPLANAR.I);
            D.PSD.MEGPLANAR.VIZU = out;
        else
            D.PSD.MEGPLANAR.VIZU = [];
        end
        if ~isempty(D.PSD.MEGCOMB.I)
            [out] = spm_eeg_review_callbacks('get','VIZU',D.PSD.MEGCOMB.I);
            D.PSD.MEGCOMB.VIZU = out;
        else
            D.PSD.MEGCOMB.VIZU = [];
        end
        if ~isempty(D.PSD.other.I)
            [out] = spm_eeg_review_callbacks('get','VIZU',D.PSD.other.I);
            D.PSD.other.VIZU = out;
        else
            D.PSD.other.VIZU = [];
        end
    else

    end
elseif length(cn) == 7
    if strcmp(D.type,'continuous')
        if ~emptyTable
            Events = events(D,1);
            ne     = length(Events);
            keep   = true(1,ne);
            for i=1:ne
                if all(cellfun(@isempty, table(i,:)))
                    % Row (ie event) has been cleared: delete the event
                    keep(i) = false;
                    continue
                end
                if ~isempty(table{i,2})
                    Events(i).type = table{i,2};
                end
                if ~isempty(table{i,3})
                    Events(i).value = cell2value(table{i,3});
                end
                if ~isempty(table{i,4})
                    Events(i).duration = str2double(table{i,4});
                end
                if ~isempty(table{i,5})
                    Events(i).time = str2double(table{i,5});
                end
            end
            D = events(D,1,Events(keep));
        else
            D = events(D,1,[]);
            delete(ht);
        end
    else
        if ~emptyTable
            nt = D.ntrials;

            if isa(table(:, 1), 'char')
                newconditions = {table(:, 1)};
            else
                newconditions = cell(table(:, 1));
            end
            valid     = find(~cellfun(@isempty, newconditions));
            D = conditions(D, valid, newconditions(valid));

            if isa(table(:, 6), 'char')
                newbad    = {table(:, 6)};
            else
                newbad    = cell(table(:, 6));
            end
            valid     = find(~cellfun(@isempty, newbad));
            bad       = strcmp(newbad(valid), 'yes');
            good      = strcmp(newbad(valid), 'no');
            D = badtrials(D, valid(bad), 1);
            D = badtrials(D, valid(good), 0);


            ind = [];
            newevents = {};
            for i=1:nt
                Events = events(D,i);
                Events = [Events{:}];
                ne = length(Events);
                if ne<2
                    if ~isempty(Events)
                        if ~isempty(table{i,2})
                            Events.type = table{i,2};
                        end
                        if ~isempty(table{i,3})
                            Events.value = cell2value(table{i,3});
                        end
                    end

                    ind = [ind i]; %#ok<AGROW>
                    newevents = [newevents {Events}]; %#ok<AGROW>
                end

                if badtrials(D,i)
                    str = ' (bad)';
                else
                    str = ' (not bad)';
                end
                D.PSD.trials.TrLabels{i} = ['Trial ',num2str(i),': ', ...
                    char(conditions(D,i)),str];
            end

            D = events(D,ind,newevents);
        else
        end
    end

elseif length(cn) == 3
    if ~emptyTable
        nt = D.ntrials;
        for i=1:nt
            if ~isempty(table{i,1})
                D = conditions(D,i,table{i,1});
            end
            D.PSD.trials.TrLabels{i} = ['Trial ',num2str(i),...
                ' (average of ',...
                num2str(repl(D,i)),' events): ',char(conditions(D,i))];
        end
    else
    end

elseif length(cn) == 12     % source reconstructions

    if ~emptyTable
        if ~~D.PSD.source.VIZU.current
            isInv = D.PSD.source.VIZU.isInv;
            inv = D.inv;
            Ninv = length(inv);
            D = rmfield(D,'inv');
            oV = D.PSD.source.VIZU;
            D.PSD.source = rmfield(D.PSD.source,'VIZU');
            pst = [];
            j = 0;  % number of final inverse solutions in D
            k = 0;  % counts the number of original 'imaging' inv sol
            l = 0;  % counts the number of final 'imaging' inv sol
            for i=1:Ninv
                if ~ismember(i,isInv)   % not 'imaging' inverse solutions
                    j = j+1;
                    D.inv{j} = inv{i};
                else                    % 'imaging' inverse solutions
                    k = k+1;
                    if all(cellfun(@isempty, table(k,:)))
                        % Row (ie source reconstruction) has been
                        % cleared/deleted
                        % => erase inverse solution from D struct
                    else
                        j = j+1;
                        l = l+1;
                        pst = [pst;inv{isInv(k)}.inverse.pst(:)]; %#ok
                        D.inv{j} = inv{isInv(k)};
                        D.inv{j}.comment = {strtrim(table{k,1})};
                        D.PSD.source.VIZU.isInv(l) = j;
                        D.PSD.source.VIZU.F(l) = oV.F(k);
                        D.PSD.source.VIZU.labels{l} = strtrim(table{k,1});
                        D.PSD.source.VIZU.callbacks(l) = oV.callbacks(k);
                    end
                end
            end
        end
        if l >= 1
            D.val = l;
            D.PSD.source.VIZU.current = 1;
            D.PSD.source.VIZU.pst = unique(pst);
            D.PSD.source.VIZU.timeCourses = 1;
        else
            if isfield(D,'val'), D = rmfield(D,'val'); end
            D.PSD.source.VIZU.current = 0;
        end
    else
        if isfield(D,'val'), D = rmfield(D,'val'); end
        if isfield(D,'inv'), D = rmfield(D,'inv'); end
        D.PSD.source.VIZU.current = 0;
        D.PSD.source.VIZU.isInv = [];
        D.PSD.source.VIZU.pst = [];
        D.PSD.source.VIZU.F = [];
        D.PSD.source.VIZU.labels = [];
        D.PSD.source.VIZU.callbacks = [];
        D.PSD.source.VIZU.timeCourses = [];
        delete(ht)
    end
end
set(D.PSD.handles.hfig,'userdata',D)
spm_eeg_review_callbacks('visu','main','info',D.PSD.VIZU.info)

%% Convert an event value typed in a table into a number if possible
function v = cell2value(str)
% Event values can be numbers or text: keep text that is not a number
if isnumeric(str), v = str; return; end
v = str2double(str);
if isnan(v) && ~any(strcmpi(strtrim(str), {'nan',''}))
    v = str;
end

%% plot Scalp Data
function plotScalpData(D,indAxes)
handles = D.PSD.handles;
VIZU = D.PSD.(modalityField(D.PSD.VIZU.modality)).VIZU;
if nargin == 1
    if isfield(D.PSD.handles,'scale') && isgraphics(D.PSD.handles.scale)
        axes(D.PSD.handles.scale);
    end
    ginput(1);
    indAxes = get(gco,'userdata');
end
if ~~indAxes
    hf = figure('color',[1 1 1]);
    chanLabel = char(chanlabels(D,VIZU.visuSensors(indAxes)));
    if badchannels(D,VIZU.visuSensors(indAxes))
        chanLabel = [chanLabel,' (BAD)'];
    end
    set(hf,'name',['channel ',chanLabel])
    ha2 = axes('parent',hf,...
        'nextplot','add',...
        'XGrid','on','YGrid','on');
    trN = D.PSD.trials.current(:);
    Ntrials = length(trN);

    if strcmp(transformtype(D),'time')

        leg = cell(Ntrials,1);
        col = lines;
        col = repmat(col(1:7,:),floor(Ntrials./7)+1,1);
        hp = get(handles.axes(indAxes),'children');
        pst = (0:1/D.fsample:(D.nsamples-1)/D.fsample) + D.timeonset;
        pst = pst*1e3;  % in msec
        for i=1:Ntrials
            datai = get(hp(Ntrials-i+1),'ydata')./VIZU.visu_scale;
            plot(ha2,pst,datai,'color',col(i,:));
            leg{i} = D.PSD.trials.TrLabels{trN(i)};
        end
        legend(leg)
        set(ha2,'xlim',[min(pst),max(pst)],...
            'ylim',get(D.PSD.handles.axes(indAxes),'ylim'))
        xlabel(ha2,'time (in ms after time onset)')
        unit = units(D,VIZU.visuSensors(indAxes));
        if isequal(unit,'unknown')
            ylabel(ha2,'field intensity ')
        else
            ylabel(ha2,['field intensity (in ',char(unit),')'])
        end
        title(ha2,['channel ',chanLabel,...
            ' (',char(chantype(D,VIZU.visuSensors(indAxes))),')'])
    elseif D.nsamples == 1 %spectrum
        leg = cell(Ntrials,1);
        col = lines;
        col = repmat(col(1:7,:),floor(Ntrials./7)+1,1);
        hp = get(handles.axes(indAxes),'children');
        freq = D.frequencies;
        for i=1:Ntrials
            datai = get(hp(Ntrials-i+1),'ydata')./VIZU.visu_scale;
            plot(ha2,freq,datai,'color',col(i,:));
            leg{i} = D.PSD.trials.TrLabels{trN(i)};
        end
        legend(leg)
        set(ha2,'xlim',[min(freq),max(freq)],...
            'ylim',get(D.PSD.handles.axes(indAxes),'ylim'))
        xlabel(ha2,'Frequency (Hz)')
        unit = units(D,VIZU.visuSensors(indAxes));
        if isequal(char(unit),'unknown')
            ylabel(ha2,'power')
        else
            ylabel(ha2,['power (in ',char(unit),')'])
        end
        title(ha2,['channel ',chanLabel,...
            ' (',char(chantype(D,VIZU.visuSensors(indAxes))),')'])

    else % time-frequency data
            datai = squeeze(D(VIZU.visuSensors(indAxes),:,:,trN(1)));
            pst = (0:1/D.fsample:(D.nsamples-1)/D.fsample) + D.timeonset;
            pst = pst*1e3;  % in msec
            if any(size(datai)==1)
                plot(datai,'parent',ha2);
                set(ha2,'xtick',1:10:length(pst),'xticklabel',...
                    pst(1:10:length(pst)),...
                    'xlim',[1 length(pst)]);
                xlabel(ha2,'time (in ms after time onset)')
                ylabel(ha2,'power in frequency space')
                title(ha2,['channel ',chanLabel,...
                    ' (',char(chantype(D,VIZU.visuSensors(indAxes))),')',...
                    ' -- frequency: ',num2str(frequencies(D)),' Hz'])
            else
                nx = max([1,length(pst)./10]);
                xtick = floor(1:nx:length(pst));
                ny = max([1,length(frequencies(D))./10]);
                ytick = floor(1:ny:length(frequencies(D)));
                image(datai,...
                    'CDataMapping','scaled',...
                    'parent',ha2);
                colormap(ha2,jet)
                colorbar(ha2)
                set(ha2,...
                    'xtick',xtick,...
                    'xticklabel',pst(xtick),...
                    'xlim',[0.5 length(pst)+0.5],...
                    'ylim',[0.5 size(datai,1)+0.5],...
                    'ytick',ytick,...
                    'yticklabel',frequencies(D,ytick));
                xlabel(ha2,'time (in ms after time onset)')
                ylabel(ha2,'frequency (in Hz)')
                title(ha2,['channel ',chanLabel,...
                    ' (',char(chantype(D,VIZU.visuSensors(indAxes))),')'])
                clim(ha2,VIZU.ylim)
            end
    end

    axes(ha2)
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
% function sourceClim(ax,J,pst,indTime)
%==========================================================================
function sourceClim(ax,J,pst,indTime)
% Colour scale of the cortical mesh
% The scale is the range of the source estimate within +/-50 ms of the
% time shown: the activity at that time stands out (a scale over all
% times leaves most of the mesh at one colour), while the colours do not
% flicker from one time sample to the next as they would with a scale
% set at each time point.
% ax      - axes of the mesh
% J       - source estimate (dipoles x time samples)
% pst     - peri-stimulus time of the samples (ms)
% indTime - index of the sample shown
halfWidth = 50;                                  % ms
win = abs(pst - pst(indTime)) <= halfWidth;
Jw  = J(:,win);                       % (always holds the sample shown)
cl  = [min(Jw(:)) max(Jw(:))];
if cl(1) == cl(2)                    % flat (e.g. all zero)
    cl = cl(1) + [-1 1];
elseif ~(cl(1) < cl(2))              % no finite value
    cl = [-1 1];
end
set(ax,'CLim',cl);

