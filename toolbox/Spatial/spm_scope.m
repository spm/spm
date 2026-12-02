function vdm = spm_scope(vol1, vol2, FWHM, reg, rinterp, jac, pref, outdir, VDMprior, vol1_pha, t_readout, TE, PE_dir)
% Susceptibility Correction using Opposite PE
% FORMAT vdm = spm_scope(vol1, vol2, FWHM, reg, save, VDMprior)
% vol1       - path to first image (s) (same phase-encode direction)
% vol2       - path to second image(s) (opposite phase-encode direction)
% fwhm       - Gaussian kernel spatial scales (default: [8 4 2 1 0])
% reg        - Regularisation settings (default: [0 10 100])
%              See spm_field for details:
%               - [1] Penalty on absolute values.
%               - [2] Penalty on the `membrane energy' of the deformation.
%                 This penalises the sum of squares of the gradients of the
%                 values.
%               - [3] Penalty on the `bending energy'. This penalises
%                  the sum of squares of the 2nd derivatives of the parameters.
% rinterp    - Order of B-spline by which the images are sampled. A higher
%              degree provides the better interpolation but it is slower.
% jac        - Option to include jacobian scaling in the process to take
%              into account the changes of intensities due to stretching
%              and compression.
% pref       - string to be prepended to the vdm files.
% outdir     - output directory.
% VDMprior   - Path to VDM prior (and starting estimates)
%
% vdm        - voxel displacement map.
%
% This is a re-implementation of the topup approach in FSL.
%
% Reference:
%
% J.L.R. Andersson, S. Skare, J. Ashburner. How to correct susceptibility
% distortions in spin-echo echo-planar images: application to diffusion
% tensor imaging. Neuroimage, 20(2):870-888, 2003.
% https://doi.org/10.1016/s1053-8119(03)00336-7
%__________________________________________________________________________

% John Ashburner, Nicole Labra Avila
% Copyright (C) 2022 Wellcome Centre for Human Neuroimaging

%-Optional input parameters
%--------------------------------------------------------------------------
if nargin < 3
    FWHM = [8 4 2 1 0];   % Spatial scales
end
if nargin < 4
    reg = [0 10 100];     % Regularisation
end
if nargin < 5
    rinterp = 2;          % Degree of B-spline
end
if nargin < 6
    jac = 1;              % Jacobian scaling
end
if nargin < 7
    pref = 'vdm5_';       % Prefix for files
end
if nargin < 8
    outdir = '';          % Output directory
end
if nargin < 9
    VDMprior=[];
end
if nargin < 10
    vol1_pha='';
end
if nargin < 11
    t_readout=[];
end
if nargin < 12
    TE=[];
end
if nargin < 13
    PE_dir=1;
end

%-Realignment of magnitude inputs
vol1_mean = alignment_stuff(vol1);
vol2_mean = alignment_stuff(vol2);

%-Optional: loading or calculating initial VDM estimate:
hasVDM = exist('VDMprior','var') && ~isempty(VDMprior);
hasPH = exist('vol1_pha','var')   && ~isempty(vol1_pha);

if ~hasVDM && ~hasPH
    % neither VDM prior nor phase provided
    u0 = zeros(size(nifti(vol1_mean).dat),'single');
elseif hasVDM && ~hasPH
    % only VDM prior provided
    Nu0 = nifti(VDMprior);
    u0  = single(Nu0.dat(:,:,:));
elseif ~hasVDM && hasPH
    % only phase provided
    u0 = spm_est_vdm_from_phase(vol1, vol1_mean, vol1_pha, t_readout, TE, PE_dir, outdir) ;
else
    error(sprintf(['Both initial estimate of VDM and phase provided - not sure what to use as VDM prior.' ...
                   'Please provide only one or the other.']));
end


%-Estimate noise level
%--------------------------------------------------------------------------
sd   = spm_noise_estimate(strvcat(vol1_mean, vol2_mean)); % Rice mixture model to estimate image noise


%-Load volumes (mess about with extra stuff to deal with 4D files)
%--------------------------------------------------------------------------
[nam1,ind1] = name_and_number(vol1_mean);
[nam2,ind2] = name_and_number(vol2_mean);
Nii  = nifti(strvcat(nam1,nam2));
f1_0 = single(Nii(1).dat(ind1{:}));
f2_0 = single(Nii(2).dat(ind2{:}));
vx   = sqrt(sum(Nii(1).mat(1:3,1:3).^2)); % Voxel sizes

% Rescale images so they all have the same sum
rescale1 = mean(f1_0(:));
rescale2 = mean(f2_0(:));
f1_0 = f1_0/rescale1;
f2_0 = f2_0/rescale2;
sd   = [sd(1)/rescale1 sd(2)/rescale2];  % Rescale the standard deviations
sig2 = double(sum(sd.^2));               % Variance of difference is sum of variances

if jac == 1
    % Boundary conditions for phase encode direction should be wrapped,
    % whereas the other boundaries should allow free movement. This is
    % possible here, but spm_field (used by scope_basic) does not support
    % mixed boundary conditions.
    ord  = [0 rinterp 0  0 1 0];
else
    ord  = [0 rinterp 0  0 0 0];
end
spm_field('bound',1);                     % Set boundary conditions for spm_field

d    = size(f1_0);

if length(d) ~= length(size(f2_0)) || ~all(size(f2_0) == d)
    error('Incompatible image dimensions.')
end

if length(d) ~= length(size(u0)) || ~all(size(u0) == d)
    error('The dimensions of the initial VDM estimate (supplied or derived from phase images) are incompatible with magnitude images.')
end

u   = u0; % Starting estimates of displacements

% Set the windows figure
FG = spm_figure('GetWin','Graphics');

%-SCOPE
%==========================================================================
for fwhm = FWHM % Loop over spatial scales

    % Smooth the images according to the current spatial scale
    %----------------------------------------------------------------------
    fprintf('%4g:', fwhm);
    f1  = spm_diffeo('bsplinc', f1_0, ord);
    f2  = spm_diffeo('bsplinc', f2_0, ord);

    % Smoothing should really account for the differing boundary conditions
    spm_smooth(f1,f1,[1 1 1]*fwhm); % Note the side effects
    spm_smooth(f2,f2,[1 1 1]*fwhm); % Note the side effects

    if jac==1
        [u,wf1,wf2] = scope_jacobians(u, f1,f2, sig2, vx, reg, ord, 2e-3, 6, FG, fwhm, u0);
    else
        [u,wf1,wf2] = scope_basic(u, f1,f2, sig2, vx, reg, ord, 2e-3, 8, FG, fwhm, u0);
    end
end

if jac==1
    descrip = sprintf('SCOPE: preserve integrals %.3g,%.3g,%.3g',reg);
else
    descrip = sprintf('SCOPE: preserve intensity %.3g,%.3g,%.3g',reg);
end

%-Save distortion-corrected blip reversed images and vdm
%==========================================================================

% wf1 (same PE direction image, average if more than one was entered)
%--------------------------------------------------------------------------
basename = spm_file(vol1_mean,'basename');
oname    = spm_file(basename,'prefix','scope_','ext','.nii');
oname    = fullfile(outdir,oname);
Nio      = nifti;
Nio.dat  = file_array(oname,d,'float32');
Nio.mat  = Nii(1).mat;
Nio.mat0 = Nii(1).mat;
Nio.descrip = [descrip ' Same'];
create(Nio);
Nio.dat(:,:,:) = wf1;

% wf2 (opposite PE image, average if more than one was entered)
%--------------------------------------------------------------------------
basename = spm_file(vol2_mean,'basename');
oname    = spm_file(basename,'prefix','scope_','ext','.nii');
oname    = fullfile(outdir,oname);
Nio      = nifti;
Nio.dat  = file_array(oname,d,'float32');
Nio.mat  = Nii(2).mat;
Nio.mat0 = Nii(2).mat0;
Nio.descrip = [descrip ' Opposite'];
create(Nio);
Nio.dat(:,:,:) = wf2;

% Write vdm file
%--------------------------------------------------------------------------
basename       = spm_file(vol1_mean,'basename');
oname          = spm_file(basename,'prefix',pref,'ext','.nii');
oname          = fullfile(outdir,oname);
Nio            = nifti;
Nio.dat        = file_array(oname,size(u),'float32');
Nio.mat        = Nii(1).mat;
Nio.descrip    = descrip;
create(Nio);
Nio.dat(:,:,:) = u;

vdm = Nio;

end
% ===========================================================================

% ===========================================================================
function vol = alignment_stuff(vol)
%-Check the number of images entered. If there is more
% than one pair, the average image of every group of positive polarities or
% negative polarities are computed with spm_realign.m.  SCOPE is executed
% using the average of each goup of images.
%--------------------------------------------------------------------------
vol = strvcat(vol);
if size(vol,1) > 1
    % Default parameters for spm_realign
    flags_realign.quality = 0.95;
    flags_realign.fwhm    = 2;
    flags_realign.sep     = 2;
    flags_realign.rtm     = 1;
    flags_realign.PW      = '';
    flags_realign.interp  = 2;
    flags_realign.wrap    = [0 0 0];

    % Default parameters for spm_reslice
    flags_reslice.which   = [0 1];
    flags_reslice.interp  = 4;
    flags_reslice.wrap    = [0 0 0];
    flags_reslice.mask    = 1;
    flags_reslice.prefix  = 'r';

    spm_realign(vol,flags_realign);
    spm_reslice(vol,flags_reslice);
    basename = spm_file(vol(1,:),'basename');
    basename = spm_file(basename,'prefix',"mean",'ext','.nii');
    vol      = fullfile(spm_file(vol(1,:),'fpath'),basename);
end
end
% ===========================================================================

% ===========================================================================
function [name,number] = name_and_number(P)
    [pth,nam,ext,num] = spm_fileparts(P);
    name   = fullfile(pth,[nam,ext]);
    if isempty(num)
        number = {':',':',':',1,1,1,1};
    else
        c      = num2cell(str2num(num));
        number = {':',':',':',c{:},1,1,1,1};
    end
end
% ===========================================================================

% ===========================================================================
function [u,wf1,wf2] = scope_basic(u, f1,f2, sig2, vx, reg, ord, tol, nit, FG, fwhm, u0)
% Basic scope, without accounting for jacobian modulation for stretching and compression.
if isempty(u)
    u   = zeros(size(f1));
end
if nargin<12 || isempty(u0),   u0   = zeros(size(u), 'single'); end
if nargin<11 || isempty(fwhm), fwhm = 0;     end
if nargin<10 || isempty(FG),   FG   = 0;     end
if nargin<9  || isempty(nit),  nit  = 10;    end
if nargin<8  || isempty(tol),  tol  = 2e-3;  end
if nargin<7  || isempty(ord),  ord  = [0 1 0 0 0 0]; end
if nargin<6  || isempty(reg),  reg  = [0 10 100]; end
if nargin<5  || isempty(vx),   vx   = [1 1 1]; end

d   = size(f1);
id  = identity2(d);
phi = id;

n_acceptable = 0;
E = 0;

% Iterate until convergence
%----------------------------------------------------------------------
for it = 1:nit

    % Sample the positive polarity image and its gradients in y direction
    phi(:,:,:,2)  = id(:,:,:,2) + u;
    [wf1,~,gf1,~] = spm_diffeo('bsplins',f1,phi,ord);

    % Sample the negative polarity image and its gradients in y direction
    phi(:,:,:,2)  = id(:,:,:,2) - u;
    [wf2,~,gf2,~] = spm_diffeo('bsplins',f2,phi,ord);

    % Regularisation term is \tfrac{1}{2} u^T L u. Compute L u.
    Lu  = spm_field('vel2mom', u-u0, [vx reg], vx(2)^2);

    % Compute cost function. Note the slightly ad hoc treatment of
    % missing data (where one of the phis points outside the FOV).
    % Note that there isn't a clear underlying generative model
    % of the data (so "log-likelihood" is in scare quotes).
    res = 0.5*((wf1 - wf2).^2/sig2 + Lu.*(u-u0));
    msk = isfinite(res);
    Eprev = E;
    E   = sum(res(msk(:)))/sum(msk(:));
    fprintf(' %7.4f', E)

    % Gradient of "log-likelihood" term
    g   = (gf1 + gf2).*(wf1 - wf2)/sig2;

    % Diagonal of Hessian of "log-likelihood" term
    h   = (gf1 + gf2).^2/sig2;

    % Mask out missing data
    msk = ~isfinite(g);
    g(msk) = 0;
    h(msk) = 0;

    g   = g + Lu; % Gradient of "log-likelihood" and log-prior terms

    % Gauss-Newton update
    % u \gets u - (diag(h) + L)\(g + L u)
    u   = u - spm_field(h, g, [vx reg 3 3], vx(2)^2);

    % Check convergence
    if abs(E - Eprev) < tol                 % Stopping criterion
        n_acceptable = n_acceptable + 1;    % Closer to stopping
    else
        n_acceptable = 0;                   % Restart the countdown
    end
    if n_acceptable >= 3, break; end        % Done

    do_display(wf1,wf2,u,[],g, FG, fwhm, it);
end
fprintf('\n');

if nargout>=2
    phi(:,:,:,2) = id(:,:,:,2) + single(u);
    wf1 = spm_diffeo('bsplins', f1, phi, ord);
    phi(:,:,:,2) = id(:,:,:,2) - single(u);
    wf2 = spm_diffeo('bsplins', f2, phi, ord);
end

end
% ===========================================================================

% ===========================================================================
function [u, wf1,wf2] = scope_jacobians(u, f1,f2, sig2, vx, reg, ord, tol, nit, FG, fwhm, u0)
% It include in the process the changes of intensities due to
% stretching and compression.
if isempty(u)
    u   = zeros(size(f1));
end
if nargin<12 || isempty(u0),   u0   = zeros(size(u), 'single'); end
if nargin<11 || isempty(fwhm), fwhm = 0;     end
if nargin<10 || isempty(FG),   FG   = 0;     end
if nargin<9  || isempty(nit),  nit  = 10;    end
if nargin<8  || isempty(tol),  tol  = 2e-3;  end
if nargin<7  || isempty(ord),  ord  = [0 1 0  0 1 0]; end
if nargin<6  || isempty(reg),  reg  = [0 10 100]; end
if nargin<5  || isempty(vx),   vx   = [1 1 1]; end

reg = reg*vx(2)^2; % Adjust to account for phase encode direction voxel size
d   = size(f1);
L   = regop(d, vx, reg, [1 0 1]);
G   = vx(2)*kron(kron(idop(d(3)), diffop(d(2), vx(2), 0)), idop(d(1))); % Difference operator
G   = (G-G')/2; % Gradient operator (c.f. grad in MATLAB)
u   = double(u);
u0  = double(u0);
id  = identity2(d);
phi = id;
filter(d, vx, reg);
E   = Inf;

% Iterate until convergence
%----------------------------------------------------------------------
for it = 1:nit

    phi(:,:,:,2)  = id(:,:,:,2) + single(u);
    [wf1,~,gf1,~] = spm_diffeo('bsplins', f1, phi, ord);

    phi(:,:,:,2)  = id(:,:,:,2) - single(u);
    [wf2,~,gf2,~] = spm_diffeo('bsplins', f2, phi, ord);

    % Deal with potential missing data
    msk = find(~isfinite(wf1) | ~isfinite(wf2));
    wf1(msk) = 0;
    wf2(msk) = 0;
    gf1(msk) = 0;
    gf2(msk) = 0;
    nvox     = numel(u) - numel(msk);

    Gu    = reshape(full(G*u(:)), d);
    Lu    = reshape(full(L*(u(:)-u0(:))), d); % L*u

    b     = wf1.*(1+Gu) - wf2.*(1-Gu);
    Eprev = E;
    E     = b(:)'*b(:)/(2*sig2) + 0.5*((u(:)-u0(:))'*Lu(:));

    fprintf(' %7.4f', E/nvox)
    if (Eprev-E)/nvox < tol, break; end

    % Construct gradient (g) and Hessian (H) for the Gauss-Newton update. Note that
    % the Hessian is only an approximation, but it is positive definite.
    At = spdiags(double(gf1(:).*(1+Gu(:))+gf2(:).*(1-Gu(:))), 0, numel(u), numel(u)) ...
         - double(wf1(:)+wf2(:))'.*G;         % A'
    g   = double(full(At*double(b(:)))/sig2 + Lu(:)); % A'*b + L*u

    % H(i,i) (the diagonal) matches the true Hessian
    % H(i,i+1) & H(i,i-1) do not match
    % H(i,i+2) & H(i,i-2) match the true Hessian
    % H(i,(i+3):end) &  H(i,1:(i-3)) match and are all zero
    H   = (At*At')/double(sig2);
    H   = H + L;          % A'*A + L

    do_display(wf1, wf2, u, Gu, g, FG, fwhm, it);

    % Gauss-Newton update via a preconditioned conjugate gradient.  It
    % would be nicer if SPM's multigrid could handle this form of Hessian
    % - but sadly it can't.  Conjugate gradient is slow and often does not
    % converge.
    [du, ~, ~, ~] = cgs(H, g, 1e-1, 1000, @precon, [], []);
    u(:) = u(:) - full(du(:));
    %fprintf(' (%d,%7.4f,%4d)', flg, relres, numit)
end

fprintf('\n');

if nargout>=2
    jd  = reshape(full(G*u(:)), d);
    phi(:,:,:,2) = id(:,:,:,2) + single(u);
    wf1 = spm_diffeo('bsplins', f1, phi, ord).*(1+jd);
    phi(:,:,:,2) = id(:,:,:,2) - single(u);
    wf2 = spm_diffeo('bsplins', f2, phi, ord).*(1-jd);
end
u = single(u);
end
% ===========================================================================

% ===========================================================================
function do_display(wf1, wf2, u, jd, g, FG, fwhm, it)
% Display SCOPE iterations in Graphics window
if FG==0, return; end
pl = ceil(size(wf1, 3)*0.5);

pic1 = wf1(:,:,pl);
pic2 = wf2(:,:,pl);
picu = u(:,:,pl);
if ~isempty(jd)
    jds  = jd(:,:,pl);
    pic1 = pic1.*(1+jds);
    pic2 = pic2.*(1-jds);
end

sgtitle(['SCOPE! ----> fwhm : ' num2str(fwhm) ' it: ' num2str(it)]);
ax = subplot(3,2,1, 'Parent', FG);
imagesc(ax, pic1');
axis(ax, 'image','xy','off');

ax = subplot(3,2,2, 'Parent',FG);
imagesc(ax, pic2');
axis(ax, 'image','xy','off');

ax = subplot(3,2,3, 'Parent',FG);
imagesc(ax, picu');
axis(ax, 'image','xy','off');
colorbar(ax);
title(ax, 'Displacement');

ax = subplot(3,2,4, 'Parent',FG);
imagesc(ax, (pic1-pic2)');
axis(ax, 'image','xy','off');
colorbar(ax);
title(ax,'Difference');

if ~isempty(g)
    g   = reshape(g, size(u));
    pic = g(:,:,pl);
    ax  = subplot(3,2,5, 'Parent',FG);
    imagesc(ax, pic');
    axis(ax, 'image','xy','off');
    colorbar(ax);
    title(ax, '1st derivatives');
end

drawnow
end
% ===========================================================================

% %==========================================================================
function L = regop(d, vx, reg, bnd)
% Generate the regulaser used by spm_field
    if nargin<4,      bnd = [1 1 1]; end
    if numel(bnd)==1, bnd = [1 1 1]*bnd; end

    d  = [d(:)'  1 1];
    vx = [vx(:)' 1 1];
    Ix = idop(d(1));
    Iy = idop(d(2));
    Iz = idop(d(3));
    Dx = diffop(d(1), vx(1), bnd(1));
    Dy = diffop(d(2), vx(2), bnd(2));
    Dz = diffop(d(3), vx(3), bnd(3));
    L  = [kron(kron(Iz, Iy), Dx);
          kron(kron(Iz, Dy), Ix);
          kron(kron(Dz, Iy), Ix)];
    L  = L'*L;
    L  = reg(1)*kron(kron(Iz, Iy), Ix) + reg(2)*L + reg(3)*(L'*L);
end

% ===========================================================================
% %==========================================================================
function D = diffop(d, vx, bc)
% Sparse matrix representation of difference operation
    if nargin<3, bc = 0; end
    if nargin<2, vx = 1; end
    if d>=2
        D = (sparse(1:d, 1:d, -1, d, d) + sparse(1:d, [2:d 1], 1, d, d))/vx;
        switch bc
        case 0
        case 1
            D(end,:) = 0;
        end
    else
        D = sparse([], [], [], d, d);
    end
end

% ===========================================================================
% %==========================================================================
function I = idop(d)
% Sparse identity transform
    I  = sparse(1:d, 1:d, 1, d, d);
end

% ===========================================================================
% %==========================================================================
function id = identity2(d)
% Identity transform (alternative to concatenating outputs from ndgrid).
    d  = [d(:)' 1 1];
    d  = d(1:3);
    ix = ones(d(1), 1, 'single');
    iy = ones(d(2), 1, 'single');
    iz = ones(d(3), 1, 'single');
    rx = (single(1):single(d(1)))';
    ry = (single(1):single(d(2)))';
    rz = (single(1):single(d(3)))';
    id = reshape([kron(iz, kron(iy, rx))...
                  kron(iz, kron(ry, ix))...
                  kron(rz, kron(iy, ix))], [d 3]);
end

% ===========================================================================
% %==========================================================================
function Fi = filter(d, vx, prm, c)
% Generate a Fourier transform of the Greens function
% for use as a preconditioner in the conjugate gradient
% solver. Note that the preconditioner involves DCTs, rather
% than FFTs, in order to allow more desirable boundary conditions.
    persistent F
    if nargin>=2
      if nargin<4, c = 0.1; end
        bnd = spm_diffeo('bound');
        spm_diffeo('bound', 0)
        d2  = [d 1];
        d2  = d2(1:3);
        d2(d2>1 & [1 0 1]) = d2(d2>1 & [1 0 1])*2;
       %d2  = d;
       %d2(d2>1) = d2(d2>1)*2;
        l = spm_diffeo('kernel', d2(1:3), [vx prm 0 0])/vx(2);
        l(1,1,1) = l(1,1,1) + c;
        F = real(fftn(double(l)));
        F = 1./F(1:d(1),1:d(2),1:d(3));
        spm_diffeo('bound', bnd);
    end
    Fi = F;
end

% ===========================================================================
% %==========================================================================
function v = precon(u)
% Preconditioner for the conjugate gradient solver. c.f. the use of
% the "Hilbert gradient" in Beg's LDDMM paper.
    F   = filter;
    fun = spm_dctdst;
   %v   = fun.idct2n(fun.dct2n(reshape(u, size(F))).*F);
    v   = fun.idct2n(real(ifft(fft(fun.dct2n(reshape(u, size(F)), [1 3]), [], 2).*F, [], 2)), [1 3]);
    v   = v(:);
end

% ===========================================================================
% %==========================================================================

