function ADEM_search
% Search and rescue demo
%__________________________________________________________________________
% This routine illustrates the evaluation and use of the path integral of
% expected free energy under continuous state-space models. It uses a
% search and rescue task that can be regarded as the continuous homologue
% of the two-step T maze task used in discrete active inference. The
% essence of these tasks is that information about the payoff of one
% location, bandit or choice is available from another. This means that
% sequential policy optimisation requires a belief-based scheme. The scheme
% here is framed in terms of search and rescue, where a drone has to find a
% lifeboat based upon three sensor modalities. The first is the range of
% the lifeboat from three beacons with known positions. The second is an
% IMU or GPS signal that reports the drone’s position. Finally, the drone
% is equipped with a downward pointing camera that reports the proportion
% of its field of view that has been classified as a lifeboat (i.e.,
% between zero and one).
%
% This is a non-linear model because the signals from the beacons depend
% upon the proximity of the drone. In other words, a full bearing can only
% be obtained by visiting a beacon (to resolve uncertainty tangential to
% the line of sight from the beacon to the lifeboat). Because there are
% three beacons, the drone can, in principle, triangulate precisely the
% location of the boat to maximise expected information gain. Gaussian
% prior preferences are specified with a mean of unity and a precision that
% can be above or below unity; inducing rescue or search behaviours,
% respectively. The simulations allow for multiple distractor boats and
% obstacles to make the problem more less challenging.
%
% This routine calls a Bayesian filtering version of generalised filtering
% (i.e., spm_DEM_FP). The key aspect of this scheme is that the prior
% expectation and precision are updated using solutions to the Fokker
% equation, endowing it with the functional form of a Kalman-Bucy filter;
% for continuous states that are sampled discretely. In this example,
% things are simplified — to reproduce optimal stochastic control – by
% working with just two generalised coordinates of motion and omitting
% state-dependent noise. This means that the expected free energy reduces
% to path integral or KL control.
%__________________________________________________________________________

% Copyright (C) Karl Friston

rng(0)

% hidden states, causes and parameters
%==========================================================================
% x    - hidden states:
%  x.d.x    - position (drone)  (Km)
%  v.t.x    - position (target) (Km)
%
% v    - hidden causes: attracting points
%  v.d.x    - position (drone)  (Km)
%
% g    - sensor modalities:
%   g(:) - bearing of target   (radars) (radians)
%   g(:) - position x (IMU)             (Km)
%   g(:) - position y (IMU)             (Km)
%   g(:) - detector   (IR)              (a.u.)
%--------------------------------------------------------------------------

% Generative model
%==========================================================================
% Specify the number of beacons, distractors and obstacles
%--------------------------------------------------------------------------
n    = 3;                                     % number of radar
o    = 3;                                     % number of obstacles
m    = 3;                                     % number of targets
p    = exp(0);                                % preference variance

% And various options
%--------------------------------------------------------------------------
task  = false;       % task relevant restriction on EFE
state = false;       % specify preferences in latent state space
moves = false;       % move relative to current position
pre   = false;       % Open loop control with preplanned search
%__________________________________________________________________________

% parameters
%--------------------------------------------------------------------------
P.d.s = 1/2;                                  % max speed (drone) per min
P.r.x = [ 4,-4, 0; 4, 4,-4];                  % position (radars)
P.t.x = [ 3,-1,-1;-3, 1,-2];                  % position (targets)
P.o.x = [ 0, 4, 2,-2; 2,-6, 0,-2];            % position (obstacles)

P.r.x = P.r.x(:,1:n);                         % position (radars)
P.t.x = P.t.x(:,flip(1:m));                   % position (targets)
P.o.x = P.o.x(:,1:o);                         % position (obstacles)

% hidden states (initial)
%--------------------------------------------------------------------------
x.d.x = [0; 4];                               % position (drone)
x.t.x = P.t.x - P.t.x;                        % position (target[s])
v.d.x = x.d.x;                                % attractor (drone)

% precisions of observation noise
%--------------------------------------------------------------------------
V.rad = zeros(1,n*m) + exp(2);                % bearing (radars)
V.imu = zeros(2,1)   + exp(4);                % drone (IMU)
V.b   = zeros(1,m)   + exp(2);                % detector (IR)

% precisions (for action): restricted to IMU signals
%--------------------------------------------------------------------------
U     = spm_zeros(V);                         % action precision
U.imu = U.imu + exp(6);                       % position (IMU)

% generative model for ADEM
%==========================================================================

% order of generalised motion (and smoothness)
%--------------------------------------------------------------------------
N     = 300;                                  % epoch length
dt    = 1/2;                                  % time step (minutes)
E.s   = 1/2;                                  % smoothness
E.n   = 1;                                    % order (states)
E.d   = 0;                                    % order (causes)
E.dt  = dt;                                   % time step

% level 1: dynamics of hidden states
%--------------------------------------------------------------------------
M(1).f  = @fx_M;                              % fx (model)
M(1).g  = @gx_M;                              % gx (model)
M(1).x  = x;                                  % hidden states
M(1).V  = spm_vec(V);                         % error precision (signal)
M(1).W  = exp(2);                             % error precision (dynamics)
M(1).pE = P;                                  % parameters
M(1).xP = exp(-2);                            % prior precision
M(1).E  = E;

% level 2: hidden cause
%--------------------------------------------------------------------------
M(2).v  = v;                                  % hidden causes
M(2).V  = exp(16);                            % hidden causes

% generative process
%==========================================================================
x.t.x   = P.t.x;                              % initalise target[s]

% first level
%--------------------------------------------------------------------------
G(1).f  = @fx_G;                              % fx (process)
G(1).g  = @gx_G;                              % gx (process)
G(1).x  = x;                                  % hidden states
G(1).V  = exp(16);                            % error precision (errors)
G(1).W  = exp(16);                            % error precision (motion)
G(1).U  = spm_vec(U);                         % error precision (action)
G(1).pE = P;                                  % parameters

% second level
%--------------------------------------------------------------------------
G(2).v  = v;                                  % hidden causes
G(2).a  = [0; 0];                             % action
G(2).V  = exp(16);

% Initial search: control as inference
%--------------------------------------------------------------------------
C0    = zeros(2,N);
C     = [sin(2*pi*(1:N)/N);
         cos(6*pi*(1:N)/N)]*8;

% Assemble DEM structure
%--------------------------------------------------------------------------
DEM.G = G;                                     % generative process
DEM.M = M;                                     % generative model
DEM.C = C0;                                    % latent causes
DEM.U = C;                                     % priors over latent causes
DEM   = spm_ADEM_set(DEM);                     % initialise


% Pre-planned search driven by DEM.U = C
%==========================================================================
if pre

    % solve 
    % ---------------------------------------------------------------------
    DEM = spm_ADEM_FP(DEM);

    % show results
    % ---------------------------------------------------------------------
    spm_figure('GetWin','ADEM'); clf
    spm_DEM_qU(DEM.qU,DEM.pU)
    subplot(2,2,1), title({'Sensor signals', 'prediction and error'},'FontSize',16)
    subplot(2,2,2), title({'State estimation', 'hidden states'},'FontSize',16)

    % create movie of radar tracking and intial approach
    % ---------------------------------------------------------------------
    spm_figure('GetWin','Figure 1'); clf
    spm_graphics_intercept(DEM)
    return

end

% Full search and rescue: planning as inference
%==========================================================================

% specify predictive priors (i.e., preferences) and paths (i.e., policies)
%--------------------------------------------------------------------------
m_p   = spm_zeros(DEM.M(1).v);      m_p(end) = 1;
c_p   = spm_zeros(DEM.M(1).v) + 16; c_p(end) = p;
EFE.m = m_p;                                   % preference expectation
EFE.C = diag(exp(c_p));                        % preference covariance

% and over states
%--------------------------------------------------------------------------
if state
    nx    = spm_length(DEM.M(1).x);
    rho   = 1 - 1/6;
    c_p   = eye(nx,nx);
    c_p(1,end -1) = rho;
    c_p(2,end   ) = rho;
    c_p(end -1,1) = rho;
    c_p(end, 2  ) = rho;
    EFE.mx = zeros(nx,1);                      % preference expectation
    EFE.Cx = p*c_p;                            % preference covariance
end

% Initialise flags for evaluating EFE
%--------------------------------------------------------------------------
EFE.pred = false;                              % use observations
EFE.eval = true;                               % evaluate EFE
EFE.plan = true;                               % evaluate paths
EFE.task = task;                               % task relevant EFE
EFE.gfun = @spm_efe_plot;                      % graphics function

% control (sigma) paths
%--------------------------------------------------------------------------
if moves
    EFE.v = @spm_salience;                     % salince maps (paths)
else
    EFE.v = @spm_efe;                          % belief-based (function)
end

% illustrate flows
%--------------------------------------------------------------------------
spm_figure('GetWin','Flows'); clf
v.d.x    = P.t.x(:,end);                       % fixed point
spm_search_flows(M(1).f,x,v,P), hold on

% plot goal and obstacles
%--------------------------------------------------------------------------
plot(v.d.x(2,1),v.d.x(1,1),'.g','MarkerSize',32)
for i = 1:size(P.o.x,2)
    plot(P.o.x(2,i),P.o.x(1,i),'*r','MarkerSize',16)
end
xlabel('latitude (km)'), ylabel('longitude (km)'),
title('Flows','FontSize',14)

% solve
%==========================================================================
DEM = spm_ADEM_FP(DEM,EFE);

% show results
%--------------------------------------------------------------------------
spm_figure('GetWin','ADEM'); clf
spm_DEM_qU(DEM.qU,DEM.pU)
subplot(2,2,1), title({'Sensor signals', 'prediction and error'},'FontSize',16)
subplot(2,2,2), title({'State estimation', 'hidden states'},'FontSize',16)

% create movie of search and rescue
%--------------------------------------------------------------------------
spm_figure('GetWin','Figure 1'); clf
spm_graphics_intercept(DEM)

return


% model functions (subroutines)
%__________________________________________________________________________

function f = fx_G(x,v,a,P)
% FORMAT f = fx_G(x,v,a,P)
% equations of motion for generative process
%--------------------------------------------------------------------------
%  x.d.x    - position (drone)
%--------------------------------------------------------------------------

% f.d.x - changes in position (drone)
%--------------------------------------------------------------------------
f.d.x = tanh(a);

% f.d.x - changes in position (target)
%--------------------------------------------------------------------------
f.t.x = P.t.x - x.t.x;

return

function f = fx_M(x,v,P)
% FORMAT f = fx_M(x,v,P)
% equations of motion for model
%--------------------------------------------------------------------------
%  x.d.x - position (drone)
%--------------------------------------------------------------------------

% f.d.x  - changes in position (drone)
%--------------------------------------------------------------------------
dv    = v.d.x - x.d.x;
rv    = dv'*dv;
f.d.x = P.d.s*dv/sqrt(rv + 1);

% obstacles (solenoidal flow : Q*s; s = dV/dx; V = 1/(b*d'*d + a);
%--------------------------------------------------------------------------
a     = 2/3;
b     = 1/2;
Q     = [0, 1;-1, 0];
for i = 1:size(P.o.x,2)
    do    = P.o.x(:,i) - v.d.x;
    dx    = P.o.x(:,i) - x.d.x;
    db    = dx*b;
    r     = db'*db;
    s     = -2*db/(r + a)^2;
    if dv'*dv > do'*do
        f.d.x = f.d.x + P.d.s*Q*s;
    end
end


% f.d.x  - changes in position (target)
%--------------------------------------------------------------------------
f.t.x =  x.t.x - x.t.x;

return


function g = gx_G(x,v,a,P)
% FORMAT g = gx_G(x,v,a,P)
% observation function (process)
%--------------------------------------------------------------------------
g     = gx_M(x,v,P);

return

function g = gx_M(x,v,P)
% FORMAT g = gx_M(x,v,P)
% observation function (model)
%--------------------------------------------------------------------------
%   g(1) - bearing of target (radar)   (radians)
%   g(.) - position x (IMU)             (Km)
%   g(.) - position y (IMU)             (Km)
%   ...
%--------------------------------------------------------------------------
g   = gx_radar(x,v,P);

%   g - position (IMU)
%--------------------------------------------------------------------------
g(end + 1) = x.d.x(1);
g(end + 1) = x.d.x(2);

%   g - IR gimble
%--------------------------------------------------------------------------
d         = x.t.x - x.d.x;                     % displacement
for i = 1:size(d,2)
    r          = d(:,i)'*d(:,i);
    g(end + 1) = exp(-r/3);

end

return

function g = gx_radar(x,v,P)
% FORMAT g = gx_radar(x,v,P)
% observation function (radar)
%--------------------------------------------------------------------------
% modulated bearing of target (radians)
%--------------------------------------------------------------------------
n     = size(P.r.x,2);
m     = size(x.t.x,2);
g     = [];
for i = 1:n
    for j = 1:m

        %   g(i,1) - bearing of target (radar)
        %--------------------------------------------------------------------------
        dt         = x.t.x(:,j) - P.r.x(:,i);
        dd         = x.d.x      - P.r.x(:,i);
        g(end + 1) = atan2(dt(1),dt(2))*exp(-dd'*dd/2);

    end
end


return


% end of model functions
%__________________________________________________________________________

function spm_graphics_intercept(DEM)
% FORMAT spm_graphics_intercept(DEM)
%--------------------------------------------------------------------------
pP = DEM.pP.P{1};                              % prior over parameters
px = DEM.pU.x{1};                              % prior over states
pv = DEM.pU.v{2};                              % posterior over causes
qx = DEM.qU.x{1};                              % posterior over states
T  = size(pv,2);                               % number of timse steps
nr = size(pP.r.x,2);                           % number of radar
nm = size(pP.t.x,2);                           % number of targets
no = size(pP.o.x,2);                           % number of obstacles

R  = 10;
xi = linspace(-R,R,128);
qd = spm_combinations({xi,xi});

subplot(2,1,1)
draw  = fix(linspace(1,T,16));
for t = 1:T

    % plot targets and drone (inferred)
    %----------------------------------------------------------------------
    hold off
    x     = spm_unvec(qx(:,t),DEM.M(1).x);
    p     = spm_inv(DEM.qU.S{t});
    im    = 0;
    for i = 1:nm
        j  = (1:2) + i*2;
        pe = full(p(j,j));
        qe = qd' - x.t.x(:,i);
        qc = sum((pe*qe).*qe);
        qc = reshape(exp(-qc/2),128,128);
        im = im + qc;
    end
    hold off, imagesc(xi,xi,im), hold on
    for i = 1:nm
        plot(x.t.x(2,i),x.t.x(1,i),'.m','MarkerSize',32)
    end

    plot(x.d.x(2),x.d.x(1),'om','MarkerSize',16)
    axis([-1 1 -1 1]*R), axis square
    xlabel('latitude (km)','FontSize',14)
    ylabel('longitude (km)','FontSize',14),
    title('Search path','FontSize',16)

    % plot radar
    %----------------------------------------------------------------------
    for i = 1:nr
        plot(pP.r.x(2,i),pP.r.x(1,i),'^g','MarkerSize',16), hold on
    end


    % plot obstacles
    %----------------------------------------------------------------------
    for i = 1:no
        plot(pP.o.x(2,i),pP.o.x(1,i),'*r','MarkerSize',16), hold on
    end

    % plot targets and drone (actual)
    %----------------------------------------------------------------------
    x     = spm_unvec(px(:,t),DEM.G(1).x);
    for i = 1:nm
        plot(x.t.x(2,i),x.t.x(1,i),'.w','MarkerSize',16)
    end

    % target and drone positions
    %----------------------------------------------------------------------
    xt(:,t) = x.t.x(:,end);                    % true position (target)
    xd(:,t) = x.d.x;                           % true position (drone)
    plot(x.d.x(2,end),x.d.x(1,end),'ow','MarkerSize',8)
    drawnow

    % save frame
    %----------------------------------------------------------------------
    if ~isfield(DEM,'EFE') && ismember(t,draw)
       % pause;
    end
    M(t) = getframe(gca);
    
end

% save movie
%--------------------------------------------------------------------------
set(gca,'Userdata',[])
set(gca,'Userdata',{M,8})
set(gca,'ButtonDownFcn','spm_DEM_ButtonDownFcn')

% plot trajectories
%--------------------------------------------------------------------------
plot(xt(2,:),xt(1,:),':r','Linewidth',1), hold on
plot(xd(2,:),xd(1,:),':w','Linewidth',2), hold on

if isfield(DEM,'EFE')

    % plot and EFE decomposition
    %----------------------------------------------------------------------
    subplot(4,1,3), hold off
    plot(DEM.EFE.eig),  hold on
    plot(-(DEM.EFE.cost - DEM.EFE.cost(1))), hold on
    xlabel('Time','FontSize',14)
    ylabel('Natural units','FontSize',14), spm_axis tight
    title('Expected information gain and value','FontSize',16)
    legend({'information gain','value'},'FontSize',12)
    legend('boxoff')
    drawnow

end

return

function spm_efe_plot(EF,EX)
% FORMAT spm_efe_plot(EF,EX)
%--------------------------------------------------------------------------
% graphics for EFE and salience maps
%__________________________________________________________________________
spm_figure('GetWin','EFE'); clf

CF     = cumsum(EF);
EF     = -log(spm_softmax(-EF'))';
EF     = min(EF,64);
CF     = -log(spm_softmax(-CF'))';
CF     = min(CF,64);

[~,i]  = min(CF,[],'all');
[N,~]  = ind2sub(size(CF),i);

subplot(2,2,1), hold off
plot(EF), axis square
xlabel('Time','FontSize',14)
ylabel('EFE (Nats/sec)','FontSize',14)
title('Expected free energy','FontSize',16)

subplot(2,2,3), hold off
plot(CF), hold on
plot([N,N],[min(CF,[],'all') max(CF,[],'all')],':k'), axis square
xlabel('Time','FontSize',14)
ylabel('EFE (Nats)','FontSize',14)
title('Path integrals','FontSize',16)

% paths
%--------------------------------------------------------------------------
subplot(2,2,2), hold off
for j = 1:size(EX,3)
    plot(EX(2,:,j),EX(1,:,j)), hold on
end
axis([-1 1 -1 1]*16), axis square, axis ij
xlabel('latitude (km)','FontSize',14)
ylabel('longitude (km)','FontSize',14),
title('Paths','FontSize',16)

% normalise path integral for image format
%--------------------------------------------------------------------------
N     = size(EX,2);
PF    = EF;
PF    = PF/std(PF(:));
PF(:) = spm_softmax(-PF(:));
PF    = PF/max(PF(:));
subplot(2,2,4)
hold off
for i = 1:N
    for j = 1:size(EX,3)
        plot(EX(2,i,j),EX(1,i,j),'.',...
            'MarkerSize',16,...
            'Color',[1,1,1]*(1 - PF(i,j))), hold on
    end
    axis([-1 1 -1 1]*16), axis square, axis ij
    xlabel('latitude (km)','FontSize',14)
    ylabel('longitude (km)','FontSize',14)
    title('EFE Salience map','FontSize',16)
    drawnow
end

return

function spm_search_flows(f,x,v,P)
% FORMAT spm_search_flows(f,x,v,P)
%--------------------------------------------------------------------------
% plot flows
%__________________________________________________________________________
R     = 10;
xi    = linspace(-R,R,32);
X     = spm_combinations({xi,xi});
for i = 1:size(X,1)
    x.d.x  = X(i,:)';
    dxdt   = f(x,v,P);
    V(i,:) = dxdt.d.x';
end
subplot(2,1,1)
quiver(X(:,2),X(:,1),V(:,2),V(:,1),'off')
axis ij, axis square
xlabel('latitude (km)'), ylabel('longitude (km)'),
title('Flow')


function v = spm_efe(qu)
% FORMAT v = spm_efe(qu)
%--------------------------------------------------------------------------
% online specification of control (sigma) paths
%__________________________________________________________________________
N     = 48;                                     % path length
x     = qu.x{1}(1:2);                           % current location
w     = exp(-(0:(N - 1)).^2/(2*(2^2)));

% posterior belief about target
%--------------------------------------------------------------------------
Pt    = qu.x{1}(end - 1:end);

% places of interest (radars)
%--------------------------------------------------------------------------
Pr    = [4,-4, 0; 4, 4,-4];
P     = [Pt, Pr];

% control (sigma) paths
%--------------------------------------------------------------------------
for i = 1:size(P,2)
    for t = 1:N
        v{i}(:,t) = x*w(t) + P(:,i)*(1 - w(t));
    end
end

return

function v = spm_salience(qu)
% FORMAT v = spm_salience(qu)
%--------------------------------------------------------------------------
% online specification of control (sigma) paths - lots of endpoints
%__________________________________________________________________________
N     = 64;                                   % path length
n     = 16;                                    % number of sigma paths
x     = qu.x{1}(1:2);                         % current location
w     = exp(-(0:(N - 1)).^2/(2*(2^2)));
for i = 1:n
     theta  = 2*pi*i/n;
     P(1,i) = N*sin(theta);
     P(2,i) = N*cos(theta);
end
for i = 1:n
    for t = 1:N
        v{i}(:,t) = x*w(t) + P(:,i)*(1 - w(t));
    end
end

return











