function [DEM,e] = spm_ADEM_FP(DEM,EFE)
% Dynamic expectation maximisation: Active inversion with EFE
% FORMAT [DEM,e] = spm_ADEM_FP(DEM,EFE)
%
% DEM.G  - generative process
% DEM.M  - recognition  model
% DEM.C  - causes (number of v x number of timesteps)
% DEM.U  - prior expectation of causes
%
% Optional effective free energy structure
%==========================================================================
% EFE.m  - preference expectation
% EFE.C  - preference covariance
% EFE.v  - expected causes (cf, DEM.U; or a function returning paths)
% 
% options for evaluating EFE
%--------------------------------------------------------------------------
% EFE.pred = true/false;                         % predictive mode
% EFE.eval = true/false;                         % evaluate EFE
% EFE.plan = true/false;                         % evaluate paths
% EFE.task = true/false;                         % task relevant EFE
% EFE.gfun = @spm_efe_plot;                      % graphics function
%__________________________________________________________________________
%
% This routine is a refactored version of spm_ADEM. It separates the
% integration used to simulate the world (i.e., generative process), from
% the Bayesian belief-updating under the generative model. And separates
% belief updating from action selection as a minimizer of generalised
% errors; namely, generalised prediction errors in the space of
% observations. Note that the action or actuator evaluates the error
% gradients under the generative process, as opposed to the model. Note
% further, that this implementation passes action to the world, and the
% world returns data or observations. Crucially, these observations are
% returned as a short path or sequence of (each time step of the
% simulation). This path enables the generalised observations to be
% evaluated using temporal embedding.
%
% This version of generalised filtering updates both expectations and
% precisions via solution of the Fokker equation, as in Kalman-Bucy
% filtering. This is necessary for evaluating the path integral of expected
% free energy (EFE) to implement active inference for continuous state
% space models.
% 
% The implicit stochastic control is engaged by specifying a second
% argument, which is a structure specifying various options and the hidden
% causes that generate paths to be evaluated, in terms of the EFE path
% integral. This evaluation invokes a recursive scheme in which this
% routine calls itself in a predictive mode. In a predictive mode, the
% observations are effectively replaced with the expected outcomes under
% posterior beliefs about hidden states and causes. This means that the
% various options provide a flexibility in terms of evaluating EFE for the
% selected path and prospectively evaluating the EFE of paths to be
% selected among.
%
% hierarchical models M(i)
%==========================================================================
%   M(i).g  = y(t)  = g(x,v,P)    {inline function or m-file}
%   M(i).f  = dx/dt = f(x,v,P)    {inline function or m-file}
%
%   M(i).pE = prior expectation of p model-parameters
%   M(i).pC = prior covariances of p model-parameters
%   M(i).hE = prior expectation of h hyper-parameters (cause noise)
%   M(i).hC = prior covariances of h hyper-parameters (cause noise)
%   M(i).gE = prior expectation of g hyper-parameters (state noise)
%   M(i).gC = prior covariances of g hyper-parameters (state noise)
%   M(i).Q  = precision components (input noise)
%   M(i).R  = precision components (state noise)
%   M(i).V  = fixed precision (input noise)
%   M(i).W  = fixed precision (state noise)
%
%   M(i).m  = number of inputs v(i + 1);
%   M(i).n  = number of states x(i)
%   M(i).l  = number of output v(i)
%   M(i).k  = number of action a(i)
%
% hierarchical process G(i)
%--------------------------------------------------------------------------
%   G(i).g  = y(t)  = g(x,v,a,P)    {inline function, string or m-file}
%   G(i).f  = dx/dt = f(x,v,a,P)    {inline function, string or m-file}
%
%   G(i).pE = model-parameters
%   G(i).U  = precision (action)
%   G(i).V  = precision (input noise)
%   G(i).W  = precision (state noise)
%
%   G(1).R  = restriction or rate matrix for action [default: 1];
%   G(i).aP = precision (action)                    [default: exp(-2)]
%
%   G(i).m  = number of inputs v(i + 1);
%   G(i).n  = number of states x(i)
%   G(i).l  = number of output v(i)
%   G(i).k  = number of action a(i)
%
% Returns the following fields of DEM
%==========================================================================
%
% true model-states - u
%--------------------------------------------------------------------------
%   pU.x    = true hidden states
%   pU.v    = true causal states v{1} = response (Y)
%   pU.C    = prior covariance: cov(v)
%   pU.S    = prior covariance: cov(x)
%
% model-parameters - p
%--------------------------------------------------------------------------
%   pP.P    = parameters for each level
%
% hyper-parameters (log-transformed) - h,g
%--------------------------------------------------------------------------
%   pH.h    = cause noise
%   pH.g    = state noise
%
% conditional moments of model-states - q(u)
%--------------------------------------------------------------------------
%   qU.a    = Action
%   qU.x    = Conditional expectation of hidden states
%   qU.v    = Conditional expectation of causal states
%   qU.z    = Conditional prediction errors (v)
%   qU.C    = Conditional covariance: cov(v)
%   qU.S    = Conditional covariance: cov(x)
%
% conditional moments of model-parameters - q(p)
%--------------------------------------------------------------------------
%   qP.P    = Conditional expectation
%   qP.C    = Conditional covariance
%
% conditional moments of hyper-parameters (log-transformed) - q(h)
%--------------------------------------------------------------------------
%   qH.h    = Conditional expectation (cause noise)
%   qH.g    = Conditional expectation (state noise)
%   qH.C    = Conditional covariance
%
% F = log evidence = log marginal likelihood = negative free energy
%__________________________________________________________________________
%
% spm_ADEM implements a variational Bayes (VB) scheme under the Laplace
% approximation to the conditional densities of states (u), parameters (p)
% and hyperparameters (h) of any analytic nonlinear hierarchical dynamic
% model, with additive Gaussian innovations.  It comprises three
% variational steps (D,E and M) that update the conditional moments of u, p
% and h respectively
%
%                D: qu.u = max <L>q(p,h)
%                E: qp.p = max <L>q(u,h)
%                M: qh.h = max <L>q(u,p)
%
% where qu.u corresponds to the conditional expectation of hidden states x
% and causal states v and so on.  L is the ln p(y,u,p,h|M) under the model
% M. The conditional covariances obtain analytically from the curvature of
% L with respect to u, p and h.
%
% The D-step is embedded in the E-step because q(u) changes with each
% sequential observation.  The dynamical model is transformed into a static
% model using temporal derivatives at each time point.  Continuity of the
% conditional trajectories q(u,t) is assured by a continuous ascent of F(t)
% in generalised coordinates.
%__________________________________________________________________________
 
% Copyright (C) Karl Friston


% check model, data, priors and unpack
%--------------------------------------------------------------------------
DEM   = spm_ADEM_set(DEM);
M     = DEM.M;
G     = DEM.G;
C     = DEM.C;
U     = DEM.U;

% Posterior or predictive posterior? (for evaluating EFE)
%--------------------------------------------------------------------------
NY    = 1;
if nargin == 1
    EFE.pred = false;
    EFE.eval = false;
    EFE.plan = false;
end

% check whether to print 
%--------------------------------------------------------------------------
try
    db = DEM.db;
catch
    db = 1;
end

% find or create a DEM figure
%--------------------------------------------------------------------------
if db
    Fdem = spm_figure('GetWin','DEM');
end
 

% ensure embedding dimensions are compatible
%--------------------------------------------------------------------------
G(1).E.n = M(1).E.n;
G(1).E.d = M(1).E.d;

% order parameters (d = n = 1 for static models) and checks
%==========================================================================
d    = M(1).E.d + 1;                      % embedding order of q(v)
n    = M(1).E.n + 1;                      % embedding order of q(x)
s    = M(1).E.s;                          % smoothness - s.d. (bins)

% number of states and parameters - generative model
%--------------------------------------------------------------------------
nY   = size(C,2);                         % number of samples
nl   = size(M,2);                         % number of levels
nv   = sum(spm_vec(M.m));                 % number of v (causal states)
nx   = sum(spm_vec(M.n));                 % number of x (hidden states)
ny   = M(1).l;                            % number of y (inputs)
nc   = M(end).l;                          % number of c (prior causes)
nu   = nv*d + nx*n;                       % number of generalised states
 
% number of states and parameters - generative process
%--------------------------------------------------------------------------
gr   = sum(spm_vec(G.l));                 % number of v (outputs)
ga   = sum(spm_vec(G.k));                 % number of a (active states)
gx   = sum(spm_vec(G.n));                 % number of x (hidden states)
gy   = G(1).l;                            % number of y (inputs)
na   = ga;                                % number of a (action)
 
% number of iterations
%--------------------------------------------------------------------------
try nE = M(1).E.nE; catch, nE = 16; end
try nM = M(1).E.nM; catch, nM = 8;  end
try dt = M(1).E.dt; catch, dt = 1;  end

% initialise regularisation parameters
%--------------------------------------------------------------------------
te    = 4;                                % log integration time for E-Step

% precision (roughness) of generalised fluctuations
%--------------------------------------------------------------------------
iV    = spm_DEM_R(n,s);
iG    = spm_DEM_R(n,s);

% time-delay operators (absorb motor delays into motor gain matrix)
%--------------------------------------------------------------------------
try
    nG = norm(iG);
    iG = iG*spm_DEM_T(n,-M(1).Ta);
    iG = iG*nG/norm(iG);
end
try
    Ty = spm_DEM_T(n,-M(1).Ty);
    Ty = kron(Ty,speye(ny,ny));
end
 
% precision components Q{} requiring VL estimators (M-Step)
%==========================================================================
Q     = {};
for i = 1:nl
    q0{i,i} = sparse(M(i).l,M(i).l);
    r0{i,i} = sparse(M(i).n,M(i).n);
end
Q0    = kron(iV,spm_cat(q0));
R0    = kron(iV,spm_cat(r0));
for i = 1:nl
    for j = 1:length(M(i).Q)
        q          = q0;
        q{i,i}     = M(i).Q{j};
        Q{end + 1} = blkdiag(kron(iV,spm_cat(q)),R0);
    end
    for j = 1:length(M(i).R)
        q          = r0;
        q{i,i}     = M(i).R{j};
        Q{end + 1} = blkdiag(Q0,kron(iV,spm_cat(q)));
    end
end
 
 
% and fixed components P
%--------------------------------------------------------------------------
Q0    = kron(iV,spm_cat(spm_diag({M.V})));
R0    = kron(iV,spm_cat(spm_diag({M.W})));
Qp    = blkdiag(Q0,R0);
nh    = length(Q);                           % number of hyperparameters
iR    = [zeros(1,ny),ones(1,nv),ones(1,nx)]; % for empirical priors
iR    = kron(speye(n,n),diag(iR)); 

% restriction or rate matrices - in terms of precision
%--------------------------------------------------------------------------
q0{1} = G(1).U;
Q0    = kron(iG,spm_cat(q0));
R0    = kron(iG,spm_cat(r0));
iG    = blkdiag(Q0,R0);

% fixed priors on action (a)
%--------------------------------------------------------------------------
try
    aP = G(1).aP;
catch
    aP = exp(0);
end
 
% hyperpriors
%--------------------------------------------------------------------------
ph.h  = spm_vec({M.hE M.gE});             % prior expectation of h
ph.c  = spm_cat(spm_diag({M.hC M.gC}));   % prior covariances of h
qh.h  = ph.h;                             % conditional expectation
qh.c  = ph.c;                             % conditional covariance
ph.ic = spm_inv(ph.c);                    % prior precision
 
% priors on parameters (in reduced parameter space)
%==========================================================================
pp.c  = cell(nl,nl);
qp.p  = cell(nl,1);
for i = 1:(nl - 1)
 
    % eigenvector reduction: p <- pE + qp.u*qp.p
    %----------------------------------------------------------------------
    qp.u{i}   = spm_svd(M(i).pC);                    % basis for parameters
    M(i).p    = size(qp.u{i},2);                     % number of qp.p
    qp.p{i}   = sparse(M(i).p,1);                    % initial qp.p
    pp.c{i,i} = qp.u{i}'*M(i).pC*qp.u{i};            % prior covariance
    
    try
        qp.e{i} = qp.p{i} + qp.u{i}'*(spm_vec(M(i).P) - spm_vec(M(i).pE));
    catch
        qp.e{i} = qp.p{i};                           % initial qp.e
    end
 
end
Up    = spm_cat(spm_diag(qp.u));
 
% initialise and augment with confound parameters B; with flat priors
%--------------------------------------------------------------------------
np    = sum(spm_vec(M.p));                  % number of model parameters
pp.c  = spm_cat(pp.c);
pp.ic = spm_inv(pp.c);
 
% initialise conditional density q(p) (for D-Step)
%--------------------------------------------------------------------------
qp.e  = spm_vec(qp.e);
qp.c  = sparse(np,np);
 
% cell arrays for D-Step; e{i + 1} = (d/dt)^i[e] = e[i]
%==========================================================================
try

    % if generalised densities over u = (x,v) are supplied
    %----------------------------------------------------------------------
    qu = EFE.qu;
    pu = EFE.pu;

    % and their priors
    %----------------------------------------------------------------------
    Mx = EFE.Mx;
    Mv = EFE.Mv;
    Px = EFE.Px;
    Pv = EFE.Pv;

catch

    % initialise otherwise
    %----------------------------------------------------------------------
    qu.x      = cell(n,1);
    qu.x      = cell(n,1);
    qu.v      = cell(n,1);
    qu.a      = cell(1,1);
    qu.y      = cell(n,1);
    qu.u      = cell(n,1);
    pu.v      = cell(n,1);
    pu.x      = cell(n,1);
    pu.z      = cell(n,1);
    pu.w      = cell(n,1);
    pu.a      = cell(n,1);
    pu.y      = cell(n,1);

    [qu.x{:}] = deal(sparse(nx,1));
    [qu.v{:}] = deal(sparse(nv,1));
    [qu.a{:}] = deal(sparse(na,1));
    [qu.y{:}] = deal(sparse(ny,1));
    [qu.u{:}] = deal(sparse(nc,1));
    [pu.v{:}] = deal(sparse(gr,1));
    [pu.x{:}] = deal(sparse(gx,1));
    [pu.z{:}] = deal(sparse(gr,1));
    [pu.w{:}] = deal(sparse(gx,1));
    [pu.a{:}] = deal(sparse(na,1));
    [pu.y{:}] = deal(sparse(ny,1));

    % initialise cell arrays for deep (hierarchical) models
    %----------------------------------------------------------------------
    qu.x{1}   = spm_vec({M(1:end - 1).x});
    qu.v{1}   = spm_vec({M(1 + 1:end).v});
    qu.a{1}   = spm_vec({G.a});
    pu.x{1}   = spm_vec({G.x});
    pu.v{1}   = spm_vec({G.v});

    % priors over states (x,v)
    %--------------------------------------------------------------------------
    Mx    = qu.x(1:n);
    Mv    = qu.v(1:d);
    xP    = spm_cat(spm_diag({M(1:end).xP}));
    vP    = spm_cat(spm_diag({M(2:end).vP}));
    Px    = kron(iV(1:n,1:n),xP);
    Pv    = kron(iV(1:d,1:d),vP);

end

% priors over states (u = x,v) and action a
%--------------------------------------------------------------------------
Pu    = spm_cat(spm_diag({Px Pv}));
Pa    = spm_speye(na,na)*aP;

% derivatives for Jacobian of D-step
%--------------------------------------------------------------------------
Dx    = kron(spm_speye(n,n,1),spm_speye(nx,nx,0));
Dv    = kron(spm_speye(d,d,1),spm_speye(nv,nv,0));
Dc    = kron(spm_speye(d,d,1),spm_speye(nc,nc,0));
Da    = kron(spm_speye(1,1,1),sparse(na,na));
Du    = spm_cat(spm_diag({Dx,Dv}));
Dq    = spm_cat(spm_diag({Dx,Dv,Dc}));
Da    = spm_cat(spm_diag({Da}));

Dx    = kron(spm_speye(n,n,1),spm_speye(gx,gx,0));
Dv    = kron(spm_speye(n,n,1),spm_speye(gr,gr,0));
Dp    = spm_cat(spm_diag({Dv,Dx,Dv,Dx}));
dfdw  = kron(speye(n,n),speye(gx,gx));
dydv  = kron(speye(n,n),speye(gy,gr));
 
% and null blocks
%--------------------------------------------------------------------------
dVdc  = sparse(d*nc,1);
 
% gradients and curvatures for conditional uncertainty
%--------------------------------------------------------------------------
dWdu  = sparse(nu,1);
dWduu = sparse(nu,nu);
 
% preclude unnecessary iterations
%--------------------------------------------------------------------------
if ~np && ~nh, nE = 1; end

% test for breask
%--------------------------------------------------------------------------
if ~isfield(DEM,'break')
    DEM.break = 'false';
end
 
% Iterate DEM
%==========================================================================
F      = -Inf;
for iE = 1:nE
    
    % get time and clear persistent variables in evaluation routines
    %----------------------------------------------------------------------
    tic; clear spm_DEM_eval

    % create innovations (and add causes)
    %======================================================================
    [z,w]  = spm_DEM_z(G,nY);
    z{end} = z{end} + C;
    Z      = spm_cat(z(:));
    W      = spm_cat(w(:));

    % E-Step: (with embedded D-Step)
    %======================================================================
 
    % [re-]set accumulators for E-Step
    %----------------------------------------------------------------------
    dFdp  = zeros(np,1);
    dFdpp = zeros(np,np);
    EE    = sparse(0);
    ECE   = sparse(0);
    EiSE  = sparse(0);
    qp.ic = sparse(0);
    Hqu.c = sparse(0);
 
    % [re-]set precisions using [hyper]parameter estimates
    %----------------------------------------------------------------------
    iS    = Qp;
    for i = 1:nh
       iS = iS + Q{i}*exp(qh.h(i));
    end
    
    % precision for empirical priors
    %----------------------------------------------------------------------
    iP    = iR*iS*iR;
    
    % [re-]set states & their derivatives
    %----------------------------------------------------------------------
    try
        qu = qU(1);
        pu = pU(1);
    end
 
    % D-Step: (nY samples)
    %======================================================================
    for iY = 1:nY
        
        % Generative process (world or generative process)
        %==================================================================
        
        if ~EFE.pred

            % pass action to pu.a (i.e., world)
            %xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            pu.a(1) = qu.a(1);

            % random fluctuations
            %--------------------------------------------------------------
            t     = iY;
            pu.z  = spm_DEM_embed(Z,n,t,dt);
            pu.w  = spm_DEM_embed(W,n,t,dt);

            % generative process in terms of state dependent gradients
            %--------------------------------------------------------------
            [pu,dg,df] = spm_ADEM_diff(G,pu);

            % and Jacobian
            %--------------------------------------------------------------
            Dgdv  = kron(spm_speye(n,n,1),dg.dv);
            Dgdx  = kron(spm_speye(n,n,1),dg.dx);
            dfdv  = kron(spm_speye(n,n,0),df.dv);
            dfdx  = kron(spm_speye(n,n,0),df.dx);
            dFduu = spm_cat(...
                {Dgdv Dgdx  Dv   []  ;
                dfdv  dfdx  []   dfdw;
                []    []    Dv   []  ;
                []    []    []   Dx});


            % generate a short path Y (in dt/n intervals)
            %--------------------------------------------------------------
            Y     = zeros(ny,n);
            for t = 1:n

                % states and fluctuations
                %----------------------------------------------------------
                u     = {pu.v{1:n} pu.x{1:n} pu.z{1:n} pu.w{1:n}};

                % gradient
                %----------------------------------------------------------
                dFdu  = Dp*spm_vec(u);

                % update
                %----------------------------------------------------------
                du    = spm_dx(dFduu,dFdu,dt/n);
                u     = spm_unvec(spm_vec(u) + du,u);

                % save process for plotting
                %----------------------------------------------------------
                pu.v(1:n) = u((1:n));
                pu.x(1:n) = u((1:n) + n);
                pu.z(1:n) = u((1:n) + n + n);
                pu.w(1:n) = u((1:n) + n + n + n);

                % and recover observables
                %----------------------------------------------------------
                for i = 1:n
                    y       = spm_unvec(pu.v{i},{G.v});
                    pu.y{i} = y{1};
                end

                % accumuate paths of obervations
                %----------------------------------------------------------
                Y(:,t) = pu.y{1};

            end

            % recover generalised obervation from path Y
            %xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            pu.y = spm_DEM_embed_path(Y,n,n,dt/n);

        end

        % Generative model (e.g., DRONE)
        %==================================================================
        
        % pass generalised response to qu.y
        %------------------------------------------------------------------
        qu.y = pu.y;
        
        % sensory delays
        %------------------------------------------------------------------
        try qu.y = spm_unvec(Ty*spm_vec(qu.y),qu.y); end

        % evaluate generative model
        %------------------------------------------------------------------
        qu.u     = spm_DEM_embed(U,n,iY,dt);
        [E,dE,D] = spm_DEM_eval(M,qu,qp);

        % states and conditional modes
        %------------------------------------------------------------------
        u     = {qu.x{1:n} qu.v{1:d} qu.u{1:d}};

        % prediction errors
        %------------------------------------------------------------------
        Ex    = spm_vec(qu.x{1:n}) - spm_vec(Mx); 
        Ev    = spm_vec(qu.v{1:d}) - spm_vec(Mv);

        % remove likelihood errors for predictive density
        %-----------------------------------------------------------------
        i     = any(dE.dy,2);
        if EFE.pred
            E(i) = 0;
        end

        % gradients
        %------------------------------------------------------------------
        K     = 1;
        dVdu  = -dE.du'*iS*E - Pu*[Ex; Ev] - dWdu/2;
        dVdu  = spm_vec({K*dVdu; K*dVdc});
        dFdu  = dVdu + Dq*spm_vec(u);
 
        % Jacobian
        %------------------------------------------------------------------
        dVduu = -dE.du'*iS*dE.du - Pu - dWduu/2;
        dVduc = -dE.du'*iS*dE.dc;
        dFduu = spm_cat(...
                {Du + K*dVduu K*dVduc;
                 []             Dc });
 
        % update
        %------------------------------------------------------------------
        du    = spm_dx(dFduu,dFdu,dt);
        u     = spm_unvec(spm_vec(u) + du,u);
 
        % and save posterior expectations
        %------------------------------------------------------------------
        qu.x(1:n) = u((1:n));
        qu.v(1:d) = u((1:d) + n);

        % replace posterior with prior expectation if predicting
        %------------------------------------------------------------------
        if EFE.pred
            qu.x(1:n) = Mx;
        end


        % Action (e.g., ACTUATOR)
        %==================================================================
        if ~EFE.pred

            % action
            %--------------------------------------------------------------
            u     = {qu.a{1:1}};

            % change in error w.r.t. action
            %--------------------------------------------------------------
            Dfdx  = 0;
            for i = 1:n
                Dfdx = Dfdx + kron(spm_speye(n,n,-i),df.dx^(i - 1));
            end

            % gradient dE/da
            %--------------------------------------------------------------
            dfda  = kron(spm_speye(n,1,0),df.da);
            dgda  = kron(spm_speye(n,1,0),dg.da);
            dgdx  = kron(spm_speye(n,n,0),dg.dx);

            dE.dv = dE.dy*dydv;
            dE.da = dE.dv*(dgda + dgdx*Dfdx*dfda);

            dVda  = -dE.da'*iG*E  - Pa*spm_vec(qu.a{1:1});
            dFdu  = spm_vec(dVda) + Da*spm_vec(u);

            % Jacobian
            %--------------------------------------------------------------
            dVdaa = -dE.da'*iG*dE.da - Pa;
            dFduu = spm_cat({dVdaa});

            % update action
            %--------------------------------------------------------------
            du    = spm_dx(dFduu,dFdu,dt);
            u     = spm_unvec(spm_vec(u) + du,u);

            % and save action
            %--------------------------------------------------------------
            qu.a(1:1) = u(1:1);

        end

        % conditional covariance of states {u}
        %==================================================================
        qu.c   = spm_inv(dE.du'*iS*dE.du + Pu + dWduu/2);
        pu.c   = spm_inv(dE.du'*iP*dE.du + Pu + dWduu/2);
        Hqu.c  = Hqu.c + spm_logdet(qu.c);

        % and conditional precision
        %------------------------------------------------------------------
        if nh
            ECEu  = dE.du*qu.c*dE.du';
            ECEp  = dE.dp*qp.c*dE.dp';
        end

        % save at qu(t)
        %==================================================================
        qE{iY} = E;
        qC{iY} = qu.c;
        pC{iY} = pu.c;
        qU(iY) = qu;
        pU(iY) = pu;
 
        % uncertainty about parameters dWdv, ... ; W = ln(|qp.c|)
        %==================================================================
        if np
            for i = 1:nu
                CJp(:,i)   = spm_vec(qp.c*dE.dpu{i}'*iS);
                dEdpu(:,i) = spm_vec(dE.dpu{i}');
            end
            dWdu  = CJp'*spm_vec(dE.dp');
            dWduu = CJp'*dEdpu;
        end
        
        % Gradients and curvatures for E-Step: W = tr(C*J'*iS*J)
        %==================================================================
        if np && iY > d
            for i = 1:np
                CJu(:,i)   = spm_vec(qu.c*dE.dup{i}'*iS);
                dEdup(:,i) = spm_vec(dE.dup{i}');
            end
            dWdp  = CJu'*spm_vec(dE.du');
            dWdpp = CJu'*dEdup;
 
            % Accumulate; dF/dP = <dL/dp>, dF/dpp = ...
            %--------------------------------------------------------------
            dFdp  = dFdp  - dWdp/2  - dE.dp'*iS*E;
            dFdpp = dFdpp - dWdpp/2 - dE.dp'*iS*dE.dp;
            qp.ic = qp.ic           + dE.dp'*iS*dE.dp;            
        end
 
        % accumulate SSE
        %------------------------------------------------------------------
        EiSE = EiSE + E'*iS*E;
        
        % and quantities for M-Step
        %------------------------------------------------------------------
        if nh
            EE  = E*E'+ EE;
            ECE = ECE + ECEu + ECEp;
        end

        % evaluate objective function (F)
        %==================================================================
        if nE == 1
            J(iY) = - trace(E'*iS*E)/2  ...      % states (u)
                + spm_logdet(qu.c)  ...          % entropy q(u)
                + spm_logdet(iS)/2;              % entropy - error
        end

        % Bayesian belief-updating
        %==================================================================

        % update prior expectation
        %--------------------------------------------------------------
        Mx    = qu.x(1:n);                       % update state expectation
        Mv    = qu.v(1:d);                       % update cause expectation
        fx{1} = D.f;
        for i = 2:n
            fx{i} = D.dfdx*qu.x{i} + D.dfdv*qu.v{i};
        end
        dfdx  = kron(spm_speye(n,n),D.dfdx);
        dx    = spm_dx(dfdx,spm_vec(fx),dt);
        Mx    = spm_unvec(spm_vec(Mx) + dx,Mx);

        % update prior covariance
        %------------------------------------------------------------------
        i     = 1:(n*nx);                        % indices of states
        Cx    = qu.c(i,i);                       % update prior covariance
        S     = spm_inv(iS);                     % volitility 
        i     = i + (ny + nv)*n;                 % indices of states                
        Cw    = S(i,i);                          % update diffusion
        for i = 1:64
            JCx = dfdx*Cx;
            dC  = (JCx + JCx' + Cw)*dt/64;
            j   = diag(Cx) + diag(dC);
            if all(j > 0), Cx  = Cx + dC; else, break, end
        end
        Px    = spm_inv(Cx);                     % predictive prior
        Pu    = spm_cat(spm_diag({Px Pv}));      % precision

        % expected free energy (EFE): e(t) and efe
        %------------------------------------------------------------------
        if EFE.eval

            % Get states {qu.v{1}, qu.x{1}}
            %--------------------------------------------------------------
            i     = 1:ny;
            j     = 1:nx;
            c_s   = S(i,i);
            if isfield(EFE,'Cx')

                % preferences in state-space
                %----------------------------------------------------------
                m_q = D.f(j);
                c_q = Cx(j,j);
                m_p = spm_vec(EFE.mx);
                c_p = EFE.Cx;
            else
                
                % preferences in sensor-space
                %----------------------------------------------------------
                m_q = D.g(i);
                c_q = D.dgdx(i,:)*Cx(j,j)*D.dgdx(i,:)' + S(i,i);
                m_p = spm_vec(EFE.m);
                c_p = EFE.C;
            end


            % task relevance
            %--------------------------------------------------------------
            if EFE.task
                R   = spm_svd(inv(c_p),1/128);
                m_q = R'*m_q;
                m_p = R'*m_p;
                c_q = R'*c_q*R;
                c_p = R'*c_p*R;

                if ~isfield(EFE,'Cx')
                    c_s = R'*c_s*R;
                end
            end

            % risk and ambiguity
            %--------------------------------------------------------------
            ambiguity = spm_logdet(c_s)/2;
            entropy   = spm_logdet(c_q)/2;
            risk      = spm_kl_normal(m_q,c_q,m_p,c_p);
            e(iY)     = risk + ambiguity;

            efe.risk(iY)      = risk;
            efe.ambiguity(iY) = ambiguity;
            efe.cost(iY)      = risk + entropy;
            efe.eig(iY)       = entropy - ambiguity;
            
        end

        % Planning
        %==================================================================
        if EFE.plan

            % if at the end of the current path
            %--------------------------------------------------------------
            if  iY == NY
            
                % get next sigma (control) paths
                %----------------------------------------------------------
                if isa(EFE.v,'function_handle')
                    v   = EFE.v(qu);
                else
                    v   = EFE.v;
                end
                if numel(EFE.v)

                    % assemble structures for predictive filtering
                    %------------------------------------------------------
                    N      = size(v{1},2);
                    EF     = zeros(N,numel(v));
                    PFE    = EFE;
                    PEM.G  = DEM.G;              % generative process
                    PEM.M  = DEM.M;              % recognition  model
                    PEM.db = 0;                  % preclude graphics
                    PFE.qu = qu;
                    PFE.pu = pu;
                    PFE.Mx = Mx;
                    PFE.Mv = Mv;
                    PFE.Px = Px;
                    PFE.Pv = Pv;


                    % Evaluate EFE for each path
                    %------------------------------------------------------
                    PFE.pred = true;
                    PFE.eval = true;
                    PFE.plan = false;
                    for i = 1:numel(v)
                        PEM.C   = v{i};          % not used
                        PEM.U   = v{i};          % policy
                        PFE.v   = {};
                        [QEM,e] = spm_ADEM_FP(PEM,PFE);
                        EF(:,i) = e(:);

                        % hidden states for plotting
                        %--------------------------------------------------
                        EX(:,:,i) = QEM.qU.x{1};
                    end

                    % Bayesian (prior model) selection of hidden cause
                    %------------------------------------------------------
                    CF     = cumsum(EF);
                    CF     = -log(spm_softmax(-CF'))';
                    [e,i]  = min(CF,[],'all');
                    [N,i]  = ind2sub(size(CF),i);

                    % place in prior over future causes
                    %------------------------------------------------------
                    t      = iY + (1:N);
                    U(:,t) = v{i}(:,1:N);

                    % graphics (if requested)
                    %------------------------------------------------------
                    if isa(EFE.gfun,'function_handle')
                        EFE.gfun(EF,EX);
                    end

                else
                    N = T;
                end

                % next planning point
                %----------------------------------------------------------
                NY  = iY + N;

            end
        end


        % break
        %------------------------------------------------------------------
        if eval(DEM.break), break; end
       
        
    end % sequence (nY)
 
    % E-step: update expectation (p)
    %======================================================================

     % augment with priors
    %----------------------------------------------------------------------
    dFdp   = dFdp  - pp.ic*qp.e;
    dFdpp  = dFdpp - pp.ic;
    qp.ic  = qp.ic + pp.ic;
    qp.c   = spm_inv(qp.ic);

    % update conditional expectation
    %----------------------------------------------------------------------
    dp     = spm_dx(dFdpp,dFdp,{te});
    qp.e   = qp.e + dp;
    qp.p   = spm_unvec(qp.e,qp.p);
 
 
    % M-step - hyperparameters (h = exp(l))
    %======================================================================
    mh     = zeros(nh,1);
    dFdh   = zeros(nh,1);
    dFdhh  = zeros(nh,nh);
    for iM = 1:nM
 
        % [re-]set precisions using [hyper]parameter estimates
        %------------------------------------------------------------------
        iS    = Qp;
        for i = 1:nh
            iS = iS + Q{i}*exp(qh.h(i));
        end
        S     = spm_inv(iS);
        dS    = ECE + EE - S*nY;
         
        % 1st-order derivatives: dFdh = dF/dh
        %------------------------------------------------------------------
        for i = 1:nh
            dPdh{i}        =  Q{i}*exp(qh.h(i));
            dFdh(i,1)      = -trace(dPdh{i}*dS)/2;
        end
 
        % 2nd-order derivatives: dFdhh
        %------------------------------------------------------------------
        for i = 1:nh
            for j = 1:nh
                dFdhh(i,j) = -trace(dPdh{i}*S*dPdh{j}*S*nY)/2;
            end
        end
 
        % add second order terms; noting dP/dh(i)h(i) = dP/dh(i)
        %------------------------------------------------------------------
        dFdhh = dFdhh + diag(dFdh);

        % hyperpriors
        %------------------------------------------------------------------
        qh.e  = qh.h  - ph.h;
        dFdh  = dFdh  - ph.ic*qh.e;
        dFdhh = dFdhh - ph.ic;
 
        % update ReML estimate of parameters
        %------------------------------------------------------------------
        dh    = spm_dx(dFdhh,dFdh);
        qh.h  = qh.h + dh;
        mh    = mh   + dh;
 
        % conditional covariance of hyperparameters
        %------------------------------------------------------------------
        qh.c  = -spm_inv(dFdhh);
 
        % convergence (M-Step)
        %------------------------------------------------------------------
        if (dFdh'*dh < 1e-2) || (norm(dh,1) < exp(-8)), break, end
 
    end % M-Step
 
    % evaluate objective function (F)
    %======================================================================
    L   = - trace(EiSE)/2  ...               % states (u)
        - trace(qp.e'*pp.ic*qp.e)/2  ...     % parameters (p)
        - trace(qh.e'*ph.ic*qh.e)/2  ...     % hyperparameters (h)
        + Hqu.c/2             ...            % entropy q(u)
        + spm_logdet(qp.c)/2  ...            % entropy q(p)
        + spm_logdet(qh.c)/2  ...            % entropy q(h)
        - spm_logdet(pp.c)/2  ...            % entropy - prior p
        - spm_logdet(ph.c)/2  ...            % entropy - prior h
        + spm_logdet(iS)*nY/2 ...            % entropy - error
        - n*ny*nY*log(2*pi)/2;
    
    
    % if F is increasing, save expansion point and derivatives
    %----------------------------------------------------------------------
    if L > F(end) || iE < 3
   
        % save model-states (for each time point)
        %==================================================================
        for t = 1:length(qU)
 
            % states
            %--------------------------------------------------------------
            a     = spm_unvec(qU(t).a{1},{G.a});
            v     = spm_unvec(pU(t).v{1},{G.v});
            x     = spm_unvec(pU(t).x{1},{G.x});
            z     = spm_unvec(pU(t).z{1},{G.v});
            w     = spm_unvec(pU(t).w{1},{G.x});
            for i = 1:nl
                try
                    PU.v{i}(:,t) = spm_vec(v{i});
                    PU.z{i}(:,t) = spm_vec(z{i});
                end
                try
                    PU.x{i}(:,t) = spm_vec(x{i});
                    PU.w{i}(:,t) = spm_vec(w{i});
                end
                try
                    QU.a{i}(:,t) = spm_vec(a{i});
                end
            end
 
            % conditional modes
            %--------------------------------------------------------------
            v     = spm_unvec(qU(t).v{1},{M(1 + 1:end).v});
            x     = spm_unvec(qU(t).x{1},{M(1:end - 1).x});
            z     = spm_unvec(qE{t}(1:(ny + nv)),{M.v});
            w     = spm_unvec(qE{t}((1:nx) + (ny + nv)*n),{M.x});
            for i = 1:(nl - 1)
                if M(i).m, QU.v{i + 1}(:,t) = spm_vec(v{i}); end
                if M(i).l, QU.z{i}(:,t)     = spm_vec(z{i}); end
                if M(i).n, QU.x{i}(:,t)     = spm_vec(x{i}); end
                if M(i).n, QU.w{i}(:,t)     = spm_vec(w{i}); end
            end
            QU.v{1}(:,t)  = spm_vec(qU(t).y{1}) - spm_vec(z{1});
            QU.z{nl}(:,t) = spm_vec(z{nl});
 
            % and conditional covariances
            %--------------------------------------------------------------
            i       = (1:nx);
            QU.S{t} = qC{t}(i,i);
            PU.S{t} = pC{t}(i,i);
            i       = (1:nv) + nx*n;
            QU.C{t} = qC{t}(i,i);
            PU.C{t} = pC{t}(i,i);
        end
 
        % save conditional densities
        %------------------------------------------------------------------
        B.QU  = QU;
        B.PU  = PU;
        B.qp  = qp;
        B.qh  = qh;
 
        % decrease regularisation
        %------------------------------------------------------------------
        F(iE) = L;
        te    = min(te + 1,8);
 
    else
 
        % otherwise, return to previous expansion point and break
        %------------------------------------------------------------------
        QU    = B.QU;
        PU    = B.PU;
        qp    = B.qp;
        qh    = B.qh;
 
        % increase regularisation
        %------------------------------------------------------------------
        F(iE) = F(end);
        te    = min(te - 1,0);
        
    end
 
    % report and break if convergence
    %======================================================================
    if db

        figure(Fdem)
        spm_DEM_qU(QU)
        if np
            subplot(nl,4,4*nl)
            bar(full(Up*qp.e))
            xlabel({'parameters';'{minus prior}'})
            axis square, grid on
        end
        if length(F) > 2
            subplot(nl,4,4*nl - 1)
            plot(F - F(1))
            xlabel('updates')
            title('log-evidence')
            axis square, grid on
        end
        drawnow
        
        % report (EM-Steps)
        %------------------------------------------------------------------
        str{1} = sprintf('ADEM: %i (%i)',iE,iM);
        str{2} = sprintf('F:%.4e',full(L - F(1)));
        str{3} = sprintf('p:%.2e',full(dp'*dp));
        str{4} = sprintf('h:%.2e',full(mh'*mh));
        str{5} = sprintf('(%.2e sec)',full(toc));
        
        fprintf('%-16s%-16s%-14s%-14s%-16s\n',str{:})
    end
    
    if (norm(dp,1) < exp(-8)) && (norm(mh,1) < exp(-8)), break, end
 
end
 
% assemble output arguments
%==========================================================================

% conditional moments of model-parameters (rotated into original space)
%--------------------------------------------------------------------------
qP.P   = spm_unvec(Up*qp.e + spm_vec(M.pE),M.pE);
qP.C   = Up*qp.c*Up';
qP.V   = spm_unvec(diag(qP.C),M.pE);
 
% conditional moments of hyper-parameters (log-transformed)
%--------------------------------------------------------------------------
qH.h   = spm_unvec(qh.h,{{M.hE} {M.gE}});
qH.g   = qH.h{2};
qH.h   = qH.h{1};
qH.C   = qh.c;
qH.V   = spm_unvec(diag(qH.C),{{M.hE} {M.gE}});
qH.W   = qH.V{2};
qH.V   = qH.V{1};
 
% Fill in DEM with response and its causes
%--------------------------------------------------------------------------
DEM.pP.P = {G.pE};            % parameters encoding process

DEM.M  = M;                   % generative model
DEM.U  = U;                   % causes
DEM.Y  = PU.v{1};             % response

DEM.pU = PU;                  % prior moments of model-states
DEM.qU = QU;                  % conditional moments of model-states
DEM.qP = qP;                  % conditional moments of model-parameters
DEM.qH = qH;                  % conditional moments of hyper-parameters
 
DEM.F  = F;                   % [-ve] Variational Free energy
try
    DEM.J = J;                % [-ve] Free energy (over samples)
end
try
    DEM.EFE = efe;            % Expected Free energy (under elected paths)
end 

return


function dgdx = spm_dgdx(g,x,v,P,C)    % not used
% FORMAT dgdx = spm_dgdx(g,x,v,P,C)
%--------------------------------------------------------------------------
% g   - g(x,v,P)
% x   - states
% v   - causes
% P   - parameters
%--------------------------------------------------------------------------
% returns numerical average gradient of g w.r.t. x between +/- s.d./16
%__________________________________________________________________________
[u,e] = spm_svd(C,0);
s     = sqrt(diag(e))/16;
for i = 1:numel(s)
    xi        = spm_unvec(spm_vec(x) + u(:,i)*s(i),x);
    xj        = spm_unvec(spm_vec(x) - u(:,i)*s(i),x);
    dgdu(:,i) = g(xi,v,P) - g(xj,v,P);
    dgdu(:,i) = dgdu(:,i)/(2*s(i));
end
dgdx  = dgdu*u';

return








