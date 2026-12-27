function DEM_demo_contact_lens
% This demo illustrates tracking under the contact lens problem: The
% contact lens refers to the non-Gaussian uncertainty induced by nonlinear
% measurements. Here it is illustrated in terms of tracking the motion of a
% target in Cartesian coordinates, given the distance to target (range) and
% direction as measurements. The problem is to accumulate information over
% time about the target location under random fluctuations on the velocity
% (technically this is a constant acceleration model). Comparative
% evaluations are made with Extended Kalman filtering.
%
% A key observation, illustrated in this demo, is that a very fast
% coordinate descent in a moving frame of reference — supplied by
% generalise coordinates of motion — can outperform conventional Kalman
% filtering. To illustrate this, try changing the contribution of free
% energy gradients (relative to the generalised prediction); namely,
% M(1).E.K.
%
% See: X. Tian, Y. Bar-Shalom, Coordinate Conversion and Tracking for Very
% Long Range Radars. IEEE Transactions on Aerospace and Electronic Systems,
% AES-45(3):1073-1088, July 2009.
%__________________________________________________________________________
 
% Karl Friston
% Copyright (C) 2008-2022 Wellcome Centre for Human Neuroimaging
 
 
% non-linear generative model
%==========================================================================
rng(1)
 
% The problem: states = [x(1) x(2)]; causes = [v(1) v(2)]
%--------------------------------------------------------------------------
x        = [1e4 1e4 -8 -2]';   % initial states: location = 10km,  10km
                               %                 velocity = -8m/s, -2m/s
V        = [1e-2 4];           % observation precision (inverse variance) 
                               % standard deviation of range: 1/sqrt(V(1)) = 10m
                               % standard deviation of angle: 1/sqrt(V(2)) = .5 mrad
s        = 1/2;                % smoothness of fluctuations
w        = 8;                  % precision of fluctuations in motion
W        = [512 512 w w];      % standard deviation of velocity: 1/sqrt(w) = .3536 m/s^2
                               
% preliminaries
%--------------------------------------------------------------------------
N        = 256;                % length of sequence
t        = 1:N;                % time (seconds)
M(1).E.s = s;                  % smoothness of fluctuations
M(1).E.n = 2;                  % order of generalised coordinates
M(1).E.K = 64;                 % rate of generalized gradient descent
 
% Level 1: Hidden states = [x(1) x(2) v(1) v(2)];
%--------------------------------------------------------------------------
M(1).f   = @(x,v,P) [x(3); x(4); 0; 0];
M(1).g   = @(x,v,P) [sqrt(x(1)^2 + x(2)^2); 1000*atan(x(2)/x(1))];
M(1).x   = x;
M(1).V   = diag(V);            % precision of observation noise
M(1).W   = diag(W);            % precision of fluctuations on hidden states
 
   
% create data
%==========================================================================
DEM    = spm_DEM_generate(M,N);
 

% Comparative inversions (variants of generalised filtering)
%==========================================================================

% reset initial position and bearing
%--------------------------------------------------------------------------
DEM.M(1).x = [1e4/2; 1e4/2; 0; 0];

% DEM and EKF
%--------------------------------------------------------------------------
DEM     = spm_DEM(DEM);
PEM     = spm_DEM_FP(DEM);
[EKF,S] = spm_ekf(DEM.M,DEM.Y);
 
spm_figure('Getwin','DEM');
spm_DEM_qU(DEM.qU,DEM.pU)
subplot(2,2,2), set(gca,'YLim',[-64,64])

spm_figure('Getwin','PEM');
spm_DEM_qU(PEM.qU,PEM.pU)
subplot(2,2,2), set(gca,'YLim',[-64,64])
 
% show prediction errors
%==========================================================================
spm_figure('GetWin','Figure 1');
 
D(1,:) = sqrt(sum((DEM.pU.x{1}([1 2],:) - DEM.qU.x{1}([1 2],:)).^2));
D(2,:) = sqrt(sum((DEM.pU.x{1}([1 2],:) - PEM.qU.x{1}([1 2],:)).^2));
D(3,:) = sqrt(sum((DEM.pU.x{1}([1 2],:) - EKF([1 2],:)).^2));
D(4,:) = sqrt(sum((DEM.pU.x{1}([3 4],:) - DEM.qU.x{1}([3 4],:)).^2));
D(5,:) = sqrt(sum((DEM.pU.x{1}([3 4],:) - PEM.qU.x{1}([3 4],:)).^2));
D(6,:) = sqrt(sum((DEM.pU.x{1}([3 4],:) - EKF([3 4],:)).^2));

for i = 1:N
    E         = DEM.pU.x{1}(:,i) - DEM.qU.x{1}(:,i);
    NEES(1,i) = E'*spm_inv(S{i})*E;
    E         = DEM.pU.x{1}(:,i) - PEM.qU.x{1}(:,i);
    NEES(2,i) = E'*spm_inv(S{i})*E;
    E         = DEM.pU.x{1}(:,i) - EKF(:,i);
    NEES(3,i) = E'*spm_inv(S{i})*E;
end


% plot errors
%--------------------------------------------------------------------------
subplot(2,2,1)
plot(t,log(D(1:3,:)))
title('log(location error (m))','Fontsize',16)
xlabel('time (secs)')
ylabel('log distance from target')
axis square
legend('DEM','FP','EKF')
 
subplot(2,2,2)
plot(t,log(D(4:6,:)))
title('log(speed error (m/s))','Fontsize',16)
xlabel('time (secs)')
ylabel('log distance from target')
axis square
legend('DEM','FP','EKF')

% plot trajectories
%--------------------------------------------------------------------------
subplot(2,2,3)
plot(DEM.qU.x{1}(1,:),DEM.qU.x{1}(2,:)), hold on
plot(PEM.qU.x{1}(1,:),PEM.qU.x{1}(2,:)), hold on
plot(EKF(1,:),EKF(2,:)), hold on
plot(DEM.pU.x{1}(1,:),DEM.pU.x{1}(2,:)), hold off

title('location (m)','Fontsize',16)
xlabel('x')
ylabel('y')
axis square
legend('DEM','FP','EKF','true')

% plot NEES
%--------------------------------------------------------------------------
subplot(2,2,4)
plot(t,log(NEES))
title('log(NSE)','Fontsize',16)
xlabel('time (secs)')
axis square
legend('DEM','FP','EKF')
drawnow

return


