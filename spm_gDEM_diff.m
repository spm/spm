function [dgdxx] = spm_gDEM_diff(M,u)
% Evaluatea second order derivatives of likelihood mapping
% FORMAT [dgdxx] = spm_gDEM_diff(M,u)
%
% M    - generative model
%
% u.v - causal states
% u.x - hidden states
%__________________________________________________________________________

% Karl Friston
% Copyright (C) 2008-2022 Wellcome Centre for Human Neuroimaging

% partition states {x,v}
%--------------------------------------------------------------------------
v     = spm_unvec(u.v{1},{M(1 + 1:end).v});
x     = spm_unvec(u.x{1},{M(1:end - 1).x});

% Derivatives for Hessian
%==========================================================================
 
% evaluate first level only
%----------------------------------------------------------------------
i     = 1;
dgdxx = spm_diff(M(i).g,x{i},v{i},M(i).pE,[1,1]);
if iscell(dgdxx)
    ng    = size(dgdxx{1},1);
    nx    = numel(dgdxx);
    dgdxx = reshape(full(spm_vec(dgdxx)),ng,nx,nx);
end




