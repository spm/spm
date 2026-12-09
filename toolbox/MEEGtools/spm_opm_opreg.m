function [D] = spm_opm_opreg(S)
% Set up forward model for Cerca OPM-MEG data based on 2 3D head scans: 
%   1) 3D mesh of the participant without any helmet, or a structural MRI
%   2) 3D mesh of the participant wearing helmet
% Plus the stl and sensor positions for the helmet
%
% FORMAT D = spm_opm_opreg(S)
%   S               - input structure
% 
% Required fields of S:
%   S.D               - MEEG object created with spm_opm_create with cerca
%                       data
%   S.headhelmet_fname  - path to headshape file (STL) where the
%                       participant is wearing the helmet. Headhelmet_helmetrefs and
%                       headhelmet_headrefs should be in the coordinate fram of this file.
%   One of:
%       S.headfile        - path to headshape file      - Default:required if
%                                                             sMRI not present
%       S.sMRI            - filepath to structural MRI (only tested with nifti
%                       files). Optional: if empty, the SPM template head 
%                       will be used
%   S.headhelmet_helmetrefs  - n x 3 matrix of reference points on the helmet in headhelmet_fname - Default:required
%                       would suggest using multiple points here as the
%                       registration will be based solely on these points
%                       (no ICP for matching the helmet with the headhelmet
%                       scans)
%   S.headhelmet_headrefs  - n x 3 matrix of reference points on the face in headhelmet_fname  - Default:required
%   One of:
%       S.helmet_stl      - path to helmet stl file
%       S.helmet_helmetrefs - n x 3 matrix of reference points matching the
%                           headhelmet_helmetrefs in the sensor/helmet
%                           coordinate frame. Will be interactively 
%                           selected from helmet_stl if not provided.
% 
% Optional fields of S:
%   S.fiducials       - 3 x 3 matrix of fiducials  - Optional: if not present,
%                       user will be asked to select from headshape file.
%                       Fiducial points ordered [NAS; LPA; RPA] in the
%                       coordinate space of the headshape file, either
%                       headfile or sMRI
%   S.headshape_headrefs - n x 3 matrix of reference points corresponding 
%                       to S.headhelmet_headrefs in the coordinate system
%                       of the headshape used (MRI if S.sMRI is used or
%                       headshape file if using S.headfile). Will be 
%                       interactively selected from MRI/headshape if not provided.
%   S.ICP_headhelm    - 0 or 1 (default). If 1, ICP will be performed
%                       between the head helmet and headshape scans
%   S.affine          - 0 or 1. If 0, rigid transformation between
%                       headshape and scalp template. If 1, affine 
%                       transformation is performed. Default: 1
%   S.meshres         - [1,2,3] for [coarse | normal | fine]. Default: 1
%   S.cortex        - Custom cortical mesh                     - Default: Use inverse normalised cortical mesh
%   S.scalp         - Custom scalp mesh                        - Default: Use inverse normalised scalp mesh
%   S.oskull        - Custom outer skull mesh                  - Default: Use inverse normalised outer skull mesh
%   S.iskull        - Custom inner skull mesh                  - Default: Use inverse normalised inner skull mesh
%   S.voltype       - Volume conducter Model type              - Default: 'Single Shell'
%   S.cut_below_nose - 0 (default) or 1. Only used if S.ICP_heahelm == 1. 
%                       When ICP is performed, only points above the
%                       approximate end of the nose will be used, which may
%                       be useful if the MRI has been defaced.
%
% 1st set of ref points connects a helmet scan to the scan of participant with
% a helmet 
% 2st set of ref points connects the scan of participant with helmet to the scan
% of participant without a helmet 
%
% Output:
%  D       - transformed helmet object
%__________________________________________________________________________
% Copyright (C) 2026

% Tim Tierney
% Meaghan Spedden
% Stephanie Mellor


%- Set defaults
%--------------------------------------------------------------------------
if ~isfield(S, 'affine'),                S.affine = 1; end
if ~isfield(S, 'meshres'),               S.meshres = 1; end
if ~isfield(S, 'ICP_headhelm'),          S.ICP_headhelm = 1; end
if ~isfield(S, 'voltype'),     S.voltype = 'Single Shell';  end
if ~isfield(S, 'scalp'),       S.scalp = [];                end
if ~isfield(S, 'cortex'),      S.cortex = [];               end
if ~isfield(S, 'iskull'),      S.iskull = [];               end
if ~isfield(S, 'oskull'),      S.oskull = [];               end
if ~isfield(S, 'cut_below_nose'), S.cut_below_nose = 0;     end

if isfield(S, 'sMRI')
    template = false;
else
    template = true;
    assert(isfield(S, 'headfile'), ['Headshape file must be provided, either ' ...
        'in sMRI if a structural MRI is available or in headfile if a 3D headshape mesh is used instead']);
end

assert(size(S.headhelmet_helmetrefs, 1) >= 3 && size(S.headhelmet_headrefs, 1) >= 3, 'At least 3 points must be included in each set of reference points.')

%-read and convert meshes to mm
%--------------------------------------------------------------------------
if ~template

    % Select fiducials from MRI if not provided - copied from spm_eeg_inv_datareg_ui
    if ~isfield(S, 'fiducials') || isempty(S.fiducials)
        meeglbl = {'nas', 'lpa', 'rpa'};
        [Finter, Fgraph] = spm('FnUIsetup','Select MRI fiducials', 1);
        fidpnt = zeros(length(meeglbl), 3);
        for ii = 1:length(meeglbl)
            while 1
                figure(Fgraph); clf;
                mri = spm_vol(S.sMRI);
                spm_orthviews('Reset');
                spm_orthviews('Image', mri);
                colormap('gray');
                cameratoolbar('resetcamera')
                cameratoolbar('close')
                rotate3d off;
                if spm_input(['Select ' meeglbl{ii} ' position and click'] , 1,'OK|Retry', [1,0], 1)
                    fidpnt(ii,:)   = spm_orthviews('Pos')';
                    spm_orthviews('Reset');
                    break;
                end
            end
        end
        S.fiducials = fidpnt;
        spm_figure('close',allchild(0));
    end

    % Create surfaces from MRI space
    S.D = spm_eeg_inv_mesh_ui(S.D,1,S.sMRI,S.meshres);
    save(S.D);
    % then fill in custom meshes(if they exist)
    args = [];
    args.D = S.D;
    args.scalp = S.scalp;
    args.cortex = S.cortex;
    args.iskull = S.iskull;
    args.oskull = S.oskull;
    S.D = spm_opm_customMeshes(args);
    save(S.D);

    % Get skin surface from MRI
    mri = ft_read_mri(S.sMRI);
    if ~isfield(mri, 'coordsys')
        mri.coordsys = 'scanras';
    end
    mri = ft_convert_units(mri, 'mm');
    cfg          = [];
    cfg.output   = 'scalp';
    seg          = ft_volumesegment(cfg, mri);

    % create a mesh for the scalp
    cfg             = [];
    cfg.tissue      = 'scalp';
    cfg.numvertices = 100000;
    mri_face        = ft_prepare_mesh(cfg, seg);
    Native = gifti(mri_face);
else
    Native = gifti(S.headfile);
    
    while size(Native.vertices,1) > 500000
        reduction_factor = 0.5;
        Native = gifti(reducepatch(export(Native, 'patch'), reduction_factor));
    end

    % Select fiducials if not provided
    if ~isfield(S, 'fiducials') || isempty(S.fiducials)
        S.fiducials = transpose(spm_mesh_select(Native, {'NAS', 'LPA', 'RPA'}));
    end
end

inmetres = sqrt(sum((max(Native.vertices)-min(Native.vertices)).^2))<10;
if inmetres
Native.vertices=Native.vertices*1000;
end

%%- If not given, manually select the points in the helmet scan which match 
% the helmet points in the headhelmet scan
%--------------------------------------------------------------------------
headhelmet = gifti(S.headhelmet_fname);

if ~isfield(S, 'helmet_helmetrefs')
    marker_style_list = {'o', 's', '^', 'p', 'd'};
    
    headhelmet_reduced = gifti(reducepatch(export(headhelmet, 'patch'), 0.5));
    
    
    figure;
    ax1 = subplot(1, 2, 1); hold on;
    spm_mesh_render(headhelmet_reduced, 'Parent', ax1);
    for ii = 1:size(S.headhelmet_helmetrefs, 1)
        scatter3(ax1, S.headhelmet_helmetrefs(ii,1), S.headhelmet_helmetrefs(ii,2), S.headhelmet_helmetrefs(ii,3), 50, 'filled', marker_style_list{ii});
    end
    set(ax1, 'Visible', 'off');
    
    ax2 = subplot(1,2,2);
    helmet = ft_read_headshape(S.helmet_stl);
    helmet = ft_convert_units(helmet, 'mm');
    helmet = gifti(helmet);
    if size(helmet.vertices, 1) > 1e5
        helmet_reduced = gifti(reducepatch(export(helmet, 'patch'), 0.4));
    else
        helmet_reduced = gifti(reducepatch(export(helmet, 'patch'), 0.7));
    end
    helmet_refs = spm_mesh_select(helmet_reduced, marker_style_list(1:size(S.headhelmet_helmetrefs, 1)), ax2, ax1.ColorOrder(1:size(S.headhelmet_helmetrefs,1),:));
else
    helmet_refs = S.helmet_helmetrefs;
end

%%-  helmet --> head with helmet
%--------------------------------------------------------------------------
helm2headhelm = spm_eeg_inv_rigidreg(S.headhelmet_helmetrefs',helmet_refs);

% helm_in_headhelm = spm_mesh_transform(helmet,helm2headhelm);
% mesh_plot(helm_in_headhelm,headhelmet);

%%- manually select the points in the headshape data which match the head
%%points in the headhelmet scan
%--------------------------------------------------------------------------

if ~isfield(S, 'headshape_headrefs')
    figure;
    ax1 = subplot(1, 2, 1); hold on;
    spm_mesh_render(headhelmet_reduced, 'Parent', ax1);
    for ii = 1:size(S.headhelmet_headrefs, 1)
        scatter3(ax1, S.headhelmet_headrefs(ii,1), S.headhelmet_headrefs(ii,2), S.headhelmet_headrefs(ii,3), 50, 'filled', marker_style_list{ii});
    end
    set(ax1, 'Visible', 'off');
    
    ax2 = subplot(1,2,2);
    head_refs = spm_mesh_select(Native, marker_style_list(1:size(S.headhelmet_headrefs, 1)), ax2, ax1.ColorOrder(1:size(S.headhelmet_headrefs,1),:));
else
    head_refs = S.headshape_headrefs;
end

%-  head with helmet  --> head
%--------------------------------------------------------------------------

headhelm2head = spm_eeg_inv_rigidreg(head_refs,S.headhelmet_headrefs');
% headhelm_in_head = spm_mesh_transform(headhelmet,headhelm2head);
% mesh_plot(headhelm_in_head,Native);

%- templates 
%--------------------------------------------------------------------------
if template
    switch S.meshres
        case 1
            filename  = fullfile(spm('dir'), 'canonical', 'cortex_5124.surf.gii');
        case 2
            filename  = fullfile(spm('dir'), 'canonical', 'cortex_8196.surf.gii');
        case 3
            filename  = fullfile(spm('dir'), 'canonical', 'cortex_20484.surf.gii');
    end
    scalp = gifti(fullfile(spm('dir'), 'canonical','scalp_2562.surf.gii'));
    brain = gifti(fullfile(spm('dir'), 'canonical','cortex_5124.surf.gii'));
    iskull = gifti(fullfile(spm('dir'), 'canonical','iskull_2562.surf.gii'));
    oskull = gifti(fullfile(spm('dir'), 'canonical','oskull_2562.surf.gii'));

    %- head space --> template (6 paramater)
    %--------------------------------------------------------------------------
    
    if ~isfield(S, 'templatefid')
      fid_template = spm_eeg_fixpnt(ft_read_headshape(fullfile(spm('dir'), 'EEGtemplates','fiducials.sfp')));
      fid_template = fid_template.fid.pnt(1:3,:)';
    else
      fid_template = S.templatefid;
    end
    
    head2templatescalp = spm_eeg_inv_rigidreg(fid_template,S.fiducials');
else
    head2templatescalp = eye(4);
    % scalp = gifti(S.D.inv{1}.mesh.tess_scalp);
end
scalpTemplate6 = spm_mesh_transform(Native,head2templatescalp);

%- ICP head with helmet --> head
%--------------------------------------------------------------------------
if S.ICP_headhelm

    % Cut Headhelmet and headshape scans to just face. Do in MNI space then transform back
    fid_mni = spm_eeg_fixpnt(ft_read_headshape(fullfile(spm('dir'), 'EEGtemplates','fiducials.sfp')));
    fid_mni = fid_mni.fid.pnt(1:3,:)';
    head2mni = spm_eeg_inv_rigidreg(fid_mni,S.fiducials');
    origin = mean(fid_mni(:,2:3), 2);
    nas_to_origin_dist = sqrt(sum((fid_mni(:,1) - origin).^2, 1));

    headhelm_mni = spm_mesh_transform(headhelmet, head2mni*headhelm2head);
    head_mni = spm_mesh_transform(Native, head2mni);
    p = double(headhelm_mni.vertices);
    q = double(head_mni.vertices);

    % Cut below approx chin
    if S.cut_below_nose == 1
        cut = origin(3) - 25;
        verts_to_remove_headhelm = p(:,3) < cut;
        verts_to_remove_head = q(:,3) < cut;
    else
        cut = origin(3) - nas_to_origin_dist*0.95;
        verts_to_remove_headhelm = p(:,3) < cut;
        verts_to_remove_head = q(:,3) < cut;
    end

    % Cut above NAS
    cut = fid_mni(3,1);
    verts_to_remove_headhelm = verts_to_remove_headhelm | (p(:,3) > cut);
    verts_to_remove_head = verts_to_remove_head | q(:,3) > cut;

    % Cut behind midpoint
    cut = origin(2);
    verts_to_remove_headhelm = verts_to_remove_headhelm | (p(:,2) < cut);
    verts_to_remove_head = verts_to_remove_head | q(:,2) < cut;

    % Cut infront of nose
    cut = fid_mni(2,1) + 0.8*nas_to_origin_dist;
    verts_to_remove_headhelm = verts_to_remove_headhelm | (p(:,2) > cut);
    verts_to_remove_head = verts_to_remove_head | q(:,2) > cut;

    % Cut to left and right of ears
    cut = fid_mni(1,2) + nas_to_origin_dist*0.1;
    verts_to_remove_headhelm = verts_to_remove_headhelm | (p(:,1) < cut);
    verts_to_remove_head = verts_to_remove_head | q(:,1) < cut;
    cut = fid_mni(1,3) - nas_to_origin_dist*0.1;
    verts_to_remove_headhelm = verts_to_remove_headhelm | (p(:,1) > cut);
    verts_to_remove_head = verts_to_remove_head | q(:,1) > cut;

    % Remove vertices
    p = p(~verts_to_remove_headhelm,:);
    q = q(~verts_to_remove_head,:);

    % Transform back to head coordinates
    p_head = pinv(head2mni)*cat(1, p', ones(1, size(p,1)));
    q_head = pinv(head2mni)*cat(1, q', ones(1, size(q,1)));

    % ICP - Rigid transform, Q = Head, P = Headhelm
    icp_headhelm2head = spm_eeg_inv_icp(q_head(1:3,:), p_head(1:3,:),[],[],[],[],0);
    headhelm2head = icp_headhelm2head*headhelm2head;
end


%- ICP head -> template
%--------------------------------------------------------------------------
if template
    
    %- cut everything below the ears off of scanned mesh
    %--------------------------------------------------------------------------
    p = double(scalpTemplate6.vertices);
    cut = min(fid_template(1:3,3));
    p(p(:,3)<cut,:) =[];
    
    %- cut everything  left and right of scalp mesh
    %--------------------------------------------------------------------------
    ml = min(scalp.vertices);
    mr = max(scalp.vertices);
    cut = (p(:,1)<ml(1)) | (p(:,1)>mr(1)) ;
    p(cut,:) =[];
    
    %- cut everything  behind the mesh
    %--------------------------------------------------------------------------
    ml = min(scalp.vertices);
    mr = max(scalp.vertices);
    cut = (p(:,2)<ml(2)) | (p(:,2)>mr(2)) ;
    p(cut,:) =[];
    
    
    %- affine registration (12 paramater) 
    %--------------------------------------------------------------------------
    hmm = spm_eeg_inv_icp(double(scalp.vertices'),p',[],[],[],[],S.affine);
    head2templatescalp = hmm*head2templatescalp;

end

%-  sensors to template/MRI
%--------------------------------------------------------------------------
sens2temp= head2templatescalp*headhelm2head*helm2headhelm;

%-  Apply transformation to fiducials to get in MEG space (should be
%   replaced if fiducials are ever picked or known from the helmet)
%--------------------------------------------------------------------------

fid = [];
fid.fid.label = {'nas', 'lpa', 'rpa'}';
fid.fid.pnt = S.fiducials;
fid.pnt = [];
fid.fid.pnt = spm_mesh_transform(fid.fid.pnt, inv(headhelm2head*helm2headhelm));
S.D = fiducials(S.D, fid);
save(S.D);

%-  registration
%--------------------------------------------------------------------------
% Everything in the datareg section should be in sensor/helmet coordinates

if template
    S.D.inv{1}.mesh = spm_eeg_inv_mesh([], 1);
    S.D.inv{1}.mesh.Affine = sens2temp;
    S.D.inv{1}.datareg(1).toMNI = sens2temp;
else
    % Get transformation from MRI to MNI M1 = helmet -> MRI = sens2temp
    fid = [];
    fid.fid.label = {'nas', 'lpa', 'rpa'}';
    fid.fid.pnt = S.fiducials;
    fid.pnt = [];
    S.D.inv{1}.datareg(1).fid_mri = ft_transform_geometry(inv(sens2temp), fid);
    S.D.inv{1}.datareg(1).toMNI = S.D.inv{1}.mesh.Affine*sens2temp;
end
S.D.inv{1}.datareg(1).sensors = S.D.sensors('MEG');
S.D.inv{1}.datareg(1).fid_eeg = fiducials(S.D);
S.D.inv{1}.datareg(1).fromMNI = inv(S.D.inv{1}.datareg(1).toMNI);
S.D.inv{1}.datareg(1).modality = 'MEG';

%-  save new meshes
%--------------------------------------------------------------------------
if template
    temp2sens= inv(sens2temp);
    tbrain = spm_mesh_transform(brain,temp2sens);
    save(tbrain, fullfile(path(S.D),['y_','cortex_5124.surf.gii']));
    S.D.inv{1}.mesh.tess_ctx = fullfile(path(S.D),['y_','cortex_5124.surf.gii']);
     
    tscalp = spm_mesh_transform(scalp,temp2sens);
    save(tscalp, fullfile(path(S.D),['y_','scalp_2562.surf.gii']));
    S.D.inv{1}.mesh.tess_scalp  = fullfile(path(S.D),['y_','scalp_2562.surf.gii']);
    
    
    tiskull = spm_mesh_transform(iskull,temp2sens);
    save(tiskull, fullfile(path(S.D),['y_','iskull_2562.surf.gii']));
    S.D.inv{1}.mesh.tess_iskull = fullfile(path(S.D),['y_','iskull_2562.surf.gii']);
    
    toskull = spm_mesh_transform(oskull,temp2sens);
    save(toskull, fullfile(path(S.D),['y_','oskull_2562.surf.gii']));
    S.D.inv{1}.mesh.tess_oskull = fullfile(path(S.D),['y_','oskull_2562.surf.gii']);
    save(S.D)
end

%-  forward model
%--------------------------------------------------------------------------
S.D.inv{1}.forward.voltype = 'Single Shell';
S.D = spm_eeg_inv_forward(S.D);
spm_eeg_inv_checkforward(S.D,1,1);


D=S.D;
save(D);


end