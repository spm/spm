function DEM_demo_GF_and_KF
% A demonstration of generalised and Kalman filtering where the number of
% hidden states exceeds the number of variables observed. The metrics of
% performance are the mean sum of squared error (MSE) and the SSE
% normalized by the posterior precision (NSE). The results of a single time
% series analysis are shown first and then the simulations are repeated
% under linear and nonlinear observation models to compare the relative
% performance of DEM and EKF. The superiority of DEM (generalised
% filtering) over Kalman filtering rests on smooth random fluctuations
% (here s = 2). For comparison two versions are shown, with and without
% covariance updating: DEM and KBF, respectively.
%__________________________________________________________________________
 
% Karl Friston
% Copyright (C) 2008-2022 Wellcome Centre for Human Neuroimaging
 

% linear generative model
%==========================================================================
rng(1)
 
% The problem: A simple linear convolution model with parameters
%--------------------------------------------------------------------------
n       = 8;                  % number of hidden states
m       = 4;                  % number of observations
P.f     = full(toeplitz(sparse([1 2],1,[-2 1],n,1)));
P.g     = spm_dctmtx(m,n);    % Jacobian and observer matrices

% preliminaries
%--------------------------------------------------------------------------
N        = 128;               % length of sequence
t        = 1:N;               % time
M(1).E.s = 2;                 % smoothness of fluctuations
M(1).E.n = 2;                 % order of generalised coordinates
M(1).E.linear = 1; 
 
% Level 1: 
%--------------------------------------------------------------------------
M(1).f   = @(x,v,P) P.f*x;
M(1).g   = @(x,v,P) P.g*x;
M(1).x   = zeros(n,1);
M(1).pE  = P;
M(1).V   = exp(4);            % precision of observation noise
M(1).W   = exp(2);            % precision of fluctuations on hidden states
 
   
% create data
%==========================================================================
DEM      = spm_DEM_generate(M,N);
 
% Comparative inversions (variants of generalised filtering)
%==========================================================================
 
% DEM and EKF
%--------------------------------------------------------------------------
DEM     = spm_DEM(DEM);
FEM     = spm_DEM_FP(DEM);
[EKF,S] = spm_ekf(DEM.M,DEM.Y);
  
spm_figure('Getwin','DEM ');
spm_DEM_qU(DEM.qU,DEM.pU)
spm_figure('Getwin','DEM_FP');
spm_DEM_qU(FEM.qU,DEM.pU)

% show prediction errors
%==========================================================================
spm_figure('Getwin','Figure 1');
 
MSE(1,:) = mean((DEM.pU.x{1} - DEM.qU.x{1}).^2);
MSE(2,:) = mean((DEM.pU.x{1} - EKF).^2);
MSE(3,:) = mean((FEM.pU.x{1} - FEM.qU.x{1}).^2);
 
for i = 1:N
    E         = DEM.pU.x{1}(:,i) - DEM.qU.x{1}(:,i);
    NEES(1,i) = E'*spm_inv(DEM.qU.S{i})*E;
    E         = DEM.pU.x{1}(:,i) - EKF(:,i);
    NEES(2,i) = E'*spm_inv(S{i})*E;
    E         = FEM.pU.x{1}(:,i) - FEM.qU.x{1}(:,i);
    NEES(3,i) = E'*spm_inv(FEM.qU.S{i})*E;
end

% plot MSE
%--------------------------------------------------------------------------
subplot(2,2,1)
plot(t,MSE)
title('MSE','Fontsize',16)
xlabel('time','Fontsize',12)
ylabel('mean square error','Fontsize',12)
axis square
legend('DEM','EKF','KBF')
 
% plot NEES
%--------------------------------------------------------------------------
subplot(2,2,2)
plot(t,NEES)
title('NSE','Fontsize',16)
xlabel('time','Fontsize',12)
ylabel('normalised error','Fontsize',12)
axis square
legend('DEM','EKF','KBF')
drawnow
 
% plot trajectories
%--------------------------------------------------------------------------
spm_figure('Getwin','Figure 2');
subplot(2,1,1)
plot(t,DEM.pU.x{1}(1,:),t,DEM.qU.x{1}(1,:),t,EKF(1,:),t,FEM.qU.x{1}(1,:))
title('First hidden state','Fontsize',16)
xlabel('time','Fontsize',12)
axis square
legend('true','DEM','EKF','KBF')
drawnow


% repeat several times with and without a nonlinear observer
%==========================================================================
N     = 64;                   % length of sequence
for i = 1:32
    
    % DEM and EKF (linear)
    %----------------------------------------------------------------------
    M(1).E.linear = 1;
    M(1).g  = @(x,v,P) P.g*x;
    DEM     = spm_DEM_generate(M,N);
    DEM     = spm_DEM(DEM);
    FEM     = spm_DEM_FP(DEM);
    EKF     = spm_ekf(DEM.M,DEM.Y);
    
    % mean square error
    %----------------------------------------------------------------------
    mse(i,1) = mean(mean((DEM.pU.x{1} - DEM.qU.x{1}).^2));
    mse(i,2) = mean(mean((DEM.pU.x{1} - EKF).^2));
    mse(i,3) = mean(mean((FEM.pU.x{1} - FEM.qU.x{1}).^2));

    
    % DEM and EKF (nonlinear)
    %----------------------------------------------------------------------
    M(1).E.linear = 0;
    M(1).g  =  @(x,v,P) tanh(P.g*x);
    DEM     = spm_DEM_generate(M,N);
    DEM     = spm_DEM(DEM);
    FEM     = spm_DEM_FP(DEM);
    EKF     = spm_ekf(DEM.M,DEM.Y);

    % mean square error
    %----------------------------------------------------------------------
    mse(i,4) = mean(mean((DEM.pU.x{1} - DEM.qU.x{1}).^2));
    mse(i,5) = mean(mean((DEM.pU.x{1} - EKF).^2));
    mse(i,6) = mean(mean((FEM.pU.x{1} - FEM.qU.x{1}).^2));

end

% show prediction errors
%==========================================================================
spm_figure('Getwin','Figure 1');

t = 1:N;
 
% plot trajectories
%--------------------------------------------------------------------------
subplot(2,2,3)
plot(t,DEM.pU.x{1}(1,:),t,DEM.qU.x{1}(1,:),t,EKF(1,:),t,FEM.qU.x{1}(1,:))
title('First hidden state','Fontsize',16)
xlabel('time','Fontsize',12)
axis square
legend('true','DEM','EKF','KBF')

% plot MSE
%--------------------------------------------------------------------------
subplot(2,2,4)
plot([1 2 3],mse(:,[1 3 2]),'k.:','MarkerSize',16), hold on
plot([4 5 6],mse(:,[4 6 5]),'r.:','MarkerSize',16), hold off
title('linear (black) and nonlinear (red)','Fontsize',16)
set(gca,'XTick',[1 2 3 4 5 6],'Xlim',[0 7],'XTickLabel',...
    {'DEM','KBF','EKF','DEM','KBF','EKF'})
ylabel('mean square error','Fontsize',12)
axis square

Y      = mse(:,2) - mse(:,3);
[F,df] = spm_ancova(ones(size(Y)),[],Y)
Y      = mse(:,5) - mse(:,6);
[F,df] = spm_ancova(ones(size(Y)),[],Y)
Y      = mse(:,4) - mse(:,6);
[F,df] = spm_ancova(ones(size(Y)),[],Y)


return

