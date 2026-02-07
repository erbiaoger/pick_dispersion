function fValue = calcMisfitOfDCInv(pvObserved,pvPredicted,modeSN,Wd,misfitType)
%   Summary of this function goes here.
%   fValue = calcMisfitOfDCInv(pvObserved,pvPredicted,modeSN,Wd,misfitType)
%   Detailed explanation goes here.
%   The function is for calculating the misfit function value.
%   
%
%   IN      
%     pvObserved: the obeserved phase velocity matrix, each column
%                 represents the surface wave phase velocity of specific
%                 mode,the observed phase velocity values of all mode share
%                 the same frequency axis, the 0-elements in the matrix are
%                 the unobserved data point.
%    pvPredicted: it is the predicted phase velocity value calculated from
%                 the trial model. 
%         modeSN: the numerical order vector of all surface wave mode, it's
%                 a row vector, the order counts from 1, "1" represents the
%                 fundamental mode.
%             Wd: the weighted matrix for the observed phase velocity
%                 values, it has the same shape with pvObserved.
%     misfitType: the misfit function type string, "L1" and "L2" can be selected.
%    
%                
%  OUT   
%         fValue: the misfit function value.
% 
%
%  Author(s): Yan Yingwei
%  Copyright: 2021-2025 
%  Revision:  1.0  Date: 11/23/2021
%
%  Department of Earth and Space Sciences, Southern University of Science 
%  and Technology (SUSTech).

if nargin==4
    misfitType = 'L2';
elseif nargin==3
    misfitType = 'L2';
    [M,N] = size(pvObserved);
    Wd = ones(M,N);
end

fValue = 0;
weightSum = 0;
[~,N] = size(pvObserved);
if strcmp(misfitType,'L2')
    for j=1:N
        [I,~] = find(pvObserved(:,j)~=0);
        weightSum = weightSum+sum(Wd(I,j).*Wd(I,j));
        fValue = fValue+sum((pvPredicted(I,modeSN(j))-pvObserved(I,j)).*(pvPredicted(I,modeSN(j))-pvObserved(I,j)).*Wd(I,j).*Wd(I,j));
    end
    fValue = sqrt(fValue/weightSum);
elseif strcmp(misfitType,'L1')
    for j=1:N
        [I,~] = find(pvObserved(:,j)~=0);
        weightSum = weightSum+sum(Wd(I,j));
        fValue = fValue+sum(abs(pvPredicted(I,modeSN(j))-pvObserved(I,j)).*Wd(I,j));
        fValue = fValue/weightSum;
    end
elseif strcmp(misfitType,'W1')
    p=2;
    for j=1:N
        [I,~] = find(pvObserved(:,j)~=0);
%         u_samples = Wd(I,j).*pvObserved(I,j);
%         v_samples = Wd(I,j).*pvPredicted(I,modeSN(j));
%         fValue = fValue+ws_distance(u_samples, v_samples, p);
         [~, fval] = emd((Wd(I,j).*pvObserved(I,j))', (Wd(I,j).*pvPredicted(I,modeSN(j)))', 1, 1, @gdf);
         fValue = fValue+fval;
    end
%     cc = 0;
%     for j=1:N
%         [I,~] = find(pvObserved(:,j)~=0);
%         dataPointNum = length(I)+1;
%         pvObserved=pvObserved(I,j);
% %         maxPV = max(pvObserved(I,j));
% %         pvObserved = pvObserved./maxPV;
% %         pvPredicted(I,modeSN(j)) = pvPredicted(I,modeSN(j))./maxPV;
%         cc = mean(pvObserved);
%         pvObserved_s = [cc;pvObserved(I,j)];
%         pvObserved_s = pvObserved_s-cc;
%         pvObserved_s = abs(pvObserved_s);
% %         pvObserved_s(pvObserved_s<0) = exp(cc*pvObserved_s);
% %         pvObserved_s(pvObserved_s>0) = pvObserved_s+1/cc;
%         
% %         pvObserved_s = abs((pvObserved_s - cc)/ss).*abs((pvObserved_s - cc)/ss);
%         pvPredicted_s = [cc;pvPredicted(I,modeSN(j))];
%         pvPredicted_s =  pvPredicted_s-cc;
%         pvPredicted_s = abs(pvPredicted_s);
% %         for i=2:dataPointNum
% %             if pvObserved_s(i)<0
% %                 pvObserved_s(i) =  abs(pvObserved_s(i))*1/i;
% %             elseif pvObserved_s(i)>0
% %                 pvObserved_s(i) = abs(pvObserved_s(i))*i;
% %             end
% %             if pvPredicted_s(i)<0
% %                 pvPredicted_s(i) =  abs(pvPredicted_s(i))*1/i;
% %             elseif pvObserved_s(i)>0
% %                 pvPredicted_s(i) = pvPredicted_s(i)*i;
% %             end
% %         end
% %         pvPredicted_s(pvPredicted_s<0) = exp(cc* pvPredicted_s(pvPredicted_s<0));
% %         pvPredicted_s(pvPredicted_s>0) = pvPredicted_s(pvPredicted_s>0)+1/cc;
% %         pvPredicted_s = abs((pvPredicted_s-cc)/ss).*abs((pvPredicted_s-cc)/ss);
%         
%         pvObserved_sSum = sum(pvObserved_s);
%         pvObserved_sPDF = pvObserved_s/pvObserved_sSum;
%         pvObserved_sCDF = zeros(dataPointNum,1);
%         sObserved = 0;
%         
% %         pvPredicted_sSum = sum(pvPredicted_s);
%         pvPredicted_sPDF = pvPredicted_s/pvObserved_sSum;
%         pvPredictedB_sCDF = zeros(dataPointNum,1);
%         sPredicted = 0;
%         
%         for i=2:dataPointNum
%             sObserved = sObserved+pvObserved_sPDF(i);
%             pvObserved_sCDF(i) = sObserved;
%             sPredicted = sPredicted+pvPredicted_sPDF(i);
%             pvPredictedB_sCDF(i) = sPredicted;
%         end
%         v = 1:dataPointNum; v = v';
%         [I,~] = find(pvPredictedB_sCDF<=1.0);
%         
%         T = interp1(pvObserved_sCDF,v,pvPredictedB_sCDF(I),'linear','extrap');
%         fValue = fValue+sum((abs(v(I)-T).*pvPredicted_sPDF(I)))+abs(v(I(end))-T(end))*abs(pvPredictedB_sCDF(end)-1);
%     end
% elseif strcmp(misfitType,'W2')
%     cc = 0;
%     for j=1:N
%         [I,~] = find(pvObserved(:,j)~=0);
%         dataPointNum = length(I)+1;
%         pvObserved_s = [cc;pvObserved(I,j)];
%         pvPredicted_s = [cc;pvPredicted(I,modeSN(j))];
%         
%         pvObserved_sSum = sum(pvObserved_s);
%         pvObserved_sPDF = pvObserved_s/pvObserved_sSum;
%         pvObserved_sCDF = zeros(dataPointNum,1);
%         sObserved = 0;
%         
%         pvPredicted_sPDF = pvPredicted_s/pvObserved_sSum;
%         pvPredictedB_sCDF = zeros(dataPointNum,1);
%         sPredicted = 0;
%         
%         for i=2:dataPointNum
%             sObserved = sObserved+pvObserved_sPDF(i);
%             pvObserved_sCDF(i) = sObserved;
%             sPredicted = sPredicted+pvPredicted_sPDF(i);
%             pvPredictedB_sCDF(i) = sPredicted;
%         end
%         v = 1:dataPointNum; v = v';
%         [I,~] = find(pvPredictedB_sCDF<=1.0);
%         
%         T = interp1(pvObserved_sCDF,v,pvPredictedB_sCDF(I),'linear','extrap');
%         fValue = fValue+sum(((v(I)-T).*(v(I)-T).*pvPredicted_sPDF(I)))+(v(I(end))-T(end))*(v(I(end))-T(end))*abs(pvPredictedB_sCDF(end)-1);
%     end
end
end

