function [g,Hess,HessDiagElement] = calcRayleighDCInvGradHess(ObsInfo,ModelInfo,m0,fValue0,misfitType)
%   Summary of this function goes here.
%   [g,Hess,HessDiagElement] = calcRayleighDCInvGradHess(ObsInfo,ModelInfo,m0,fValue0,misfitType)
%   Detailed explanation goes here.
%   The function is for calculating the gradient and Hessian matrix of
%   the misfit function of rayleigh wave dispersion inversion.
%   The simple difference is used to calculate the gradient and Hessian
%   matrix of the misfit function. The Hessian matrix is assumed to be a
%   diagonally-dominant matrix.
%   
%
%   IN      
%        ObsInfo: the struct about the observed information, it consists of
%                 following fields, 'f' (frequency axis vector), 'pv'
%                 (observed phase velocity values matrix, each column represents
%                 a Rayleigh wave mode, 0-elements are the unobserved data point)
%                 'Wd' (it shares the same shape as the observed data pv),
%                 'modeSN' (it is a row vector, it represents the Rayleigh 
%                 wave mode numerical order).
%      ModelInfo: the struct about the model information during the inversion,
%                 it consists of following fields,'Bound' (searching bound
%                 for each paramter, it's n*2 matrix, n is the number of
%                 reconstructed parameter), 'Ini' (initial model of the inverion)
%                 'den' (density of the inversion, it remains a constant),
%                 'vpdvs' (the ratio of P-wave and S-wave velocity for each
%                 layer, it's also a row vector.).
%             m0: the current model point, it's a row vector.
%        fValue0: the misfit function value of the current model point m0.
%     misfitType: the misfit function type string, "L1" and "L2" can be selected.
%    
%                
%  OUT   
%          g: the gradient of the misfit function at current model point m0.
% Hess: the Hessian matrix of the misfit function at current model point
%       m0,it is considered as a diagonally-dominant matrix.
% HessDiagElement:the diagonal elements of the Hessian matrix.
% 
%
%  Author(s): Yan Yingwei
%  Copyright: 2021-2025 
%  Revision:  1.0  Date: 11/23/2021
%
%  Department of Earth and Space Sciences, Southern University of Science 
%  and Technology (SUSTech).

modeSN = ObsInfo.modeSN;
f = ObsInfo.f;
pvObserved = ObsInfo.pv;
Wd = ObsInfo.Wd;
den = ModelInfo.den;
vpdvs = ModelInfo.vpdvs;

[M,~] = size(pvObserved);
maxModeSN = max(modeSN);
n = length(m0);
g = zeros(n,1);
Hess = zeros(n,n);
numLayer = floor((n+1+0.2)/2);
pvPredicted = zeros(M,maxModeSN);
delta = 0.005;

for i=1:n
    pvPredicted(:,:) = 0;
    mTemp = m0;
    mTemp(i) = m0(i)+delta*m0(i);
    VSTemp = mTemp(1:numLayer);
    HTemp = mTemp(numLayer+1:end);
    VPTemp = vs2vp(VSTemp,vpdvs);
    pvPredictedCal = calcmulti(f,VSTemp,HTemp,VPTemp,den);
    [M1,N1] = size(pvPredictedCal);
    if (N1<maxModeSN)
        pvPredicted(1:M1,1:N1) = pvPredictedCal;
    else
        pvPredicted(1:M1,1:maxModeSN) = pvPredictedCal(:,1:maxModeSN);
    end
    fValueR = calcMisfitOfDCInv(pvObserved,pvPredicted,modeSN,Wd,misfitType);
    
    pvPredicted(:,:) = 0;
    mTemp = m0;
    mTemp(i) = m0(i)-delta*m0(i);
    VSTemp = mTemp(1:numLayer);
    HTemp = mTemp(numLayer+1:end);
    VPTemp = vs2vp(VSTemp,vpdvs);
    pvPredictedCal = calcmulti(f,VSTemp,HTemp,VPTemp,den);
    [M1,N1] = size(pvPredictedCal);
    if (N1<maxModeSN)
        pvPredicted(1:M1,1:N1) = pvPredictedCal;
    else
        pvPredicted(1:M1,1:maxModeSN) = pvPredictedCal(:,1:maxModeSN);
    end
    fValueL = calcMisfitOfDCInv(pvObserved,pvPredicted,modeSN,Wd,misfitType);
    g(i) = (fValueR-fValueL)/(2*delta*m0(i));
    Hess(i,i) = (fValueR+fValueL-2*fValue0)/(delta*m0(i)*delta*m0(i));
end

HessDiagElement = diag(Hess);
end

