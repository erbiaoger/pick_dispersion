function [mInv,fValueSequence,mAccepted] = rayleighDCPSDIter(ObsInfo,ModelInfo,InvParameterInfo)
%   Summary of this function goes here.
%   [mInv,fValueSequence,mAccepted] = rayleighDCPSDIter(ObsInfo,ModelInfo,InvParameterInfo)
%   Detailed explanation goes here.
%   The function is for inverting the fundamental/multimodal Rayleigh wave 
%   dispersion curves by preconditioned steepest-descent method.
%
%   IN      
%        ObsInfo: the struct about the observed information, it consists of
%                 following fields, 'f' (frequency axis row vector), 'pv'
%                 (observed phase velocity values matrix, each column represents
%                 a Rayleigh wave mode, 0-elements are the unobserved data point)
%                 'Wd' (it shares the same shape as the observed data 'pv'),
%                 'modeSN' (it is a row vector, it represents the Rayleigh 
%                 wave mode numerical order).
%      ModelInfo: the struct about the model information during the inversion,
%                 it consists of following fields,'Bound' (searching bound
%                 for each paramter, it's n*2 matrix, n is the number of
%                 reconstructed parameter), 'Ini' (initial model of the inverion)
%                 'den' (density of the inversion, it remains a constant),
%                 'vpdvs' (the ratio of P-wave and S-wave velocity for each
%                 layer, it's also a row vector.).
%InvParameterInfo: it's a struct about the inversion parameter setting, it 
%                consists of following fields, 'theta' (balance operator vector
%                about the Hessian operator, it is a row vector), 'alpha',
%                (it is trial step-length vector for inversion, it reflects 
%                the percent perturbation about the current model), 'maxIter'
%                (the maximum iterations of inversion),'misfitType' (the choice
%                of type for misfit function, 'L1' and 'L2' are the alternative 
%                choice).
%                
%
%  OUT   
%          mInv: the inverted result after iterations.
% fValueSequence: the misfit function values of the iterations.
%      mAccepted: the accepted models of each iteration.
% 
% 
% EXAMPLE
%
%   f = 5:100;
%   m = [150 450 10];den = [2000 2000];pv = calcmulti(f,m(1:2),m(3),2.45*m(1:2),den);
%   pvObserved = pv(:,1);
%   Wd = ones(length(f),1);
%  
%   ObsInfo.f = f;
%   ObsInfo.pv = pvObserved;
%   ObsInfo.Wd = Wd;
%   ObsInfo.modeSN = [1];
%   ModelInfo.Bound = [50 500;50 1000;0.5 30];
%   ModelInfo.Ini = [300 300 5];
%   ModelInfo.den = den;
%   ModelInfo.vpdvs = 2.45*ones(1,2);
%   InvParameterInfo.theta = [1e-6 1e-5 1e-4 1e-3 1e-2 1e-1 1.1 10];
%   InvParameterInfo.alpha = [1 2 4 8 16 32 64 128];
%   InvParameterInfo.maxIter = 30;
%   InvParameterInfo.misfitType = 'L2';
%   [mInv,fValueSequence,mAccepted] = rayleighDCPSDIter(ObsInfo,ModelInfo,InvParameterInfo);
%
%
%  References: 
%  Yan, Y., Wang, Z., Li, J., Huai, N., Liang, Y., Song, S., Zhang, J., 
%  & Zhang, L. 2020. Elastic SH- and Love-wave Full-Waveform Inversion for 
%  shallow shear wave velocity with a preconditioned technique, Journal of 
%  Applied Geophysics, 173, 103947, 
%  https://doi.org/10.1016/j.jappgeo.2020.103947.
% 
%  You can find the principles of our method in any book about optimization 
%  methods. 
%
%  History:
%          1) Adopting the percent step-length for updating the model
%          parameters at 2/10/2022.
%
%  Author(s): Yan Yingwei
%  Copyright: 2021-2025 
%  Revision:  2.0  Date: 3/2/2022
%
%  Department of Earth and Space Sciences, Southern University of Science 
%  and Technology (SUSTech).


%% input parameter verification, when the input parameter is 2
if nargin==2
    InvParameterInfo.theta = [1e-6 1e-5 1e-4 1e-3 1e-2 1e-1 1.1 10];
    InvParameterInfo.alpha = [0.01 0.02 0.04 0.08 0.16 0.32];
    InvParameterInfo.maxIter = 30;
    InvParameterInfo.misfitType = 'L2';
end
%% read the input parameter
freq = ObsInfo.f;         % frequency axis vector (Hz), a row vector
pvObserved = ObsInfo.pv;  % the observed phase velocity values matrix
[M,N] = size(pvObserved); % the shape of variable 'pvObserved'

modeSNState = isfield(ObsInfo,'modeSN');
if modeSNState
    modeSN= ObsInfo.modeSN; % the numerical order of Rayleigh wave mode
else
    modeSN = 1:N;
    ObsInfo.modeSN = modeSN;
end

WdInputState = isfield(ObsInfo,'Wd');
if WdInputState
    Wd = ObsInfo.Wd;   % the weighted matrix of observed data,size is [M,N]
else
    Wd = ones(M,N);
    ObsInfo.Wd = Wd;
end

maxModeSN = max(modeSN);

ModelBoundConstraint = ModelInfo.Bound; % searching bound of parameters
mCurrIni = ModelInfo.Ini; % intial model, as [S-wave velocity vector, thickness vector]

vpdvsInputState = isfield(ModelInfo,'vpdvs');
if vpdvsInputState
    vpdvs = ModelInfo.vpdvs; % the ratio vector of P-wave and S-wave velocity for each layer
else
    nn = floor((length(mCurrIni)+1+0.1)/2);
    vpdvs = 2.45*ones(1,nn);
    ModelInfo.vpdvs = vpdvs;
end

denInputState = isfield(ModelInfo,'den');
if denInputState
    den = ModelInfo.den; % constant density vector during the inversion
else
    nn = floor((length(mCurrIni)+1+0.1)/2);
    den = 2000*ones(1,nn);
    ModelInfo.den = den;
end

theta = InvParameterInfo.theta;   % balance factor of Hessian matrix
alpha = InvParameterInfo.alpha;  % trial S-wave velocity step-length
maxIter = InvParameterInfo.maxIter; % maximum iterations
misfitType = InvParameterInfo.misfitType; % misfit function type,'L1' or 'L2'
%% inversion by iterations
lTheta = length(theta);
lAlpha = length(alpha);
n = length(mCurrIni);
mAccepted = zeros(maxIter,n);
mCurrSearch = zeros(lTheta*lAlpha,n);
fCurrSearchValue = zeros(lTheta*lAlpha,1);
numLayer = floor((n+1+0.2)/2);   % the number of layers

% slopeV2H = (max(ModelBoundConstraint(numLayer+1:end,2))-min(ModelBoundConstraint(numLayer+1:end,1)))/(max(ModelBoundConstraint(1:numLayer,2))-min(ModelBoundConstraint(1:numLayer,1)));
% alphaH = slopeV2H*alphaV; % trial thickness step-length

fValueSequence = zeros(maxIter+1,1);
k = 0;
VSIni = mCurrIni(1:numLayer);
HIni = mCurrIni(numLayer+1:end);
VPIni = vs2vp(VSIni,vpdvs);
pvPredictedCal = calcmulti(freq,VSIni,HIni,VPIni,den);


pvPredicted = zeros(M,maxModeSN);
[M1,N1] = size(pvPredictedCal);

if (N1<maxModeSN)
    pvPredicted(1:M1,1:N1) = pvPredictedCal;
else
    pvPredicted(1:M1,1:maxModeSN) = pvPredictedCal(:,1:maxModeSN);
end
fCurrValue = calcMisfitOfDCInv(pvObserved,pvPredicted,modeSN,Wd,misfitType);
fValueSequence(k+1) = fCurrValue;

fprintf('The %d iteration: current objective function value is %f.\n',k,fCurrValue);

balanceFactor = 1e-8;
for k=1:maxIter
    % calculate the gradient and the diagonal elements of Hessian matrix at
    % current model point
    [gk,~,HessDiagElementK] = calcRayleighDCInvGradHess(ObsInfo,ModelInfo,mCurrIni,fCurrValue,misfitType);
%     HessDiagElementK = abs(HessDiagElementK);
    % the maximum absolute value of the diagonal elements of Hessian matrix
    maxAbsHessDiagElement = max(abs(HessDiagElementK));
    fCurrSearchValue(:,:) = 0;
    currMinVS = min(mCurrIni(1:numLayer));
    currMinH = min(mCurrIni(numLayer+1:end));
    % loop for theta, balance factor of the Hessian diagonal elements
    for iTheta=1:lTheta
        dk = -gk./(HessDiagElementK+theta(iTheta)*maxAbsHessDiagElement);
        dk(1:numLayer) = dk(1:numLayer)./(max(abs(dk(1:numLayer)))+balanceFactor);
        dk(numLayer+1:end) = dk(numLayer+1:end)./(max(abs(dk(numLayer+1:end)))+balanceFactor);
        dk = dk';
        % loop for step-length
        for jAlpha=1:lAlpha
            pvPredicted(:,:) = 0;
            mTemp = mCurrIni;
            mTemp(1:numLayer) = mTemp(1:numLayer)+alpha(jAlpha)*currMinVS*dk(1:numLayer);
            mTemp(numLayer+1:end) = mTemp(numLayer+1:end)+alpha(jAlpha)*currMinH*dk(numLayer+1:end);
            mTemp = rebound(mTemp,ModelBoundConstraint);
            mCurrSearch((iTheta-1)*lAlpha+jAlpha,:) = mTemp;
            
            VSTemp = mTemp(1:numLayer);HTemp = mTemp(numLayer+1:end);
            VPTemp = vs2vp(VSTemp,vpdvs);
            
            try
                % Some very strange models may not be able to search the
                % phase velocity solution (the strange models need very small
                % phase velocity search interval)
                % but, we can handle
                pvPredictedCal = calcmulti(freq,VSTemp,HTemp,VPTemp,den);
                [M1,N1] = size(pvPredictedCal);
                
                if (N1<maxModeSN)
                    pvPredicted(1:M1,1:N1) = pvPredictedCal;
                else
                    pvPredicted(1:M1,1:maxModeSN) = pvPredictedCal(:,1:maxModeSN);
                end
                fCurrSearchValue((iTheta-1)*lAlpha+jAlpha) = calcMisfitOfDCInv(pvObserved,pvPredicted,modeSN,Wd,misfitType);
            catch
                % the misfit value of the strange model is set as inf.
                fCurrSearchValue((iTheta-1)*lAlpha+jAlpha) = inf;
            end
        end
    end
    % choose the optimal model of the current iteration
    [~,I] = min(fCurrSearchValue);
    if fCurrSearchValue(I)<fCurrValue  % current iteration is successful 
        mCurrIni = mCurrSearch(I,:);
        fCurrValue = fCurrSearchValue(I);
        fValueSequence(k+1) = fCurrValue;
        mAccepted(k,:) = mCurrIni;
    else  % current iteration has failed, the inversion is terminated, and the program returns.
        mInv = mCurrIni;
        fValueSequence = fValueSequence(1:k);
        mAccepted = mAccepted(1:k-1,:);
        return;
    end
    fprintf('The %d iteration: current objective function value is %f.\n',k,fCurrValue);
end
mInv = mCurrIni;
end

