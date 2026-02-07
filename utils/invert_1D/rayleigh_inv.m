clear;               % 清空matlab工作空间
addpath('.\Code')
currDir = 'F:\LH\program\invert_1D\'; 
filePath = strcat(currDir);
fileName = strcat(filePath,'build_1Dmodel_outcrop.mat');
load(fileName);
seismo_v_d=datas;
[nt,ng,ns]=size(seismo_v_d);  
%% mute
% vv=300;taper=nt;
% vv1=700;
% % m=0;
% %for is=1:
%     for is=1
%         i=1;
%  [seismo_v_m(:,:,is),~]=GW_mute(seismo_v_d(:,:,is),taper,gx,sx(i),400,vv,dt,20);
%  [seismo_v_m(:,:,is),~]=GW_mute1(seismo_v_m(:,:,is),taper,gx,sx(i),50,vv1,dt,20);
%     end
%% auto pick dispersion curves 
%注意频散能量图在各个频率必须存在极大值，不然会报错
vmin=100;
vmax=1000;
dv=1;
np=vmax-vmin+1;
df=1;
fmin=25;
fmax=80;
f=fmin:df:fmax;
m=0;
M=1;
FK=0;
offset=18;
dx=1;
sx=1:dx:ns;
gx=1:dx:ng;
ini=zeros(1,ns);%0表示自动选初始值

% fp=[8,30;
%     20,45;
%     21,36;
%     37,60;
%     ];%手动选初始值[炮,起始频率]
% [nini,~]=size(fp);
% for i=1:nini
%     ini(fp(i,1))=find(abs(f-fp(i,2))<df/10,1);
% end

for is=find(sx<=gx(ng-offset-m+1))
%     [cr_1(:,is),m2(:,:,is)]=RTobst(seismo_v_d(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,nt,ng,dx,offset,m,FK,M);
[cr_0(:,is),m3(:,:,is)]=RTobst_fdccc(seismo_v_d(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,nt,ng,dx,offset,m,FK,M,ini);
% [cr_0c(:,is),m3c(:,:,is)]=RTobst_fdc(seismo_v_d(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,nt,ng,dx,offset,m,FK,M,ini);
end 
cr_0=rgpick1(cr_0,m3,f,vmin,vmax);
cr_0=rgpick2(cr_0,m3,f,vmin,vmax);
%%

%% 基于预处理最速下降法反演实测的瑞雷波基阶频散曲线
%反演速度跟f长度负相关
%% 加载测量的基阶面波相速度
obsData = cr_0;
[nf,nc]=size(obsData);
maxIter = 80;        % 最大迭代次数为80 
pvPredicted=nan(nf,nc);

ObsInfo=struct('f',{},'pvObserved',{},'Wd',{},'modeSN',{});
ModelInfo=struct('Bound',{},'mIni',{},'den',{},'vpdvs',{});
InvParameterInfo=struct('theta',{},'alpha',{},'maxIter',{},'misfitType',{});
for i=1:nc

% ks=1;
ks(i)=find((obsData(:,i)-vmax)<0,1);%删除部分低频点
f1 = f(ks(i):end) ;        % 输入的频率一定是一个行向量!!!
pvObserved = obsData(ks(i):end,i);           % 基阶瑞雷波相速度，列向量

% 反演中的数据权重矩阵，默认所有数据权重相同，都为 1
Wd = ones(size(pvObserved)); 
modeSN = [1];                   % 阶次标识，1代表只反演基阶

%% 设置初始模型
numLayer = 5;                  % 地层划分为20层
den = 2000*ones(1,numLayer);    % 密度向量
vpdvs = 2.45*ones(1,numLayer);  % 反演过程中每层的纵横波速比
lambdaFundamentalMax = pvObserved(1)/f1(1);  % 最大波长

% 建立初始模型和设置模型参数的边界
mIni = [(pvObserved(1)+pvObserved(end))/0.88/2*ones(1,numLayer),0.5*lambdaFundamentalMax/(numLayer-1)*ones(1,numLayer-1)];
vsUBound = max(max(pvObserved))/0.88*2.5;
vsDBound = 50;
Bound = [vsDBound*ones(numLayer,1),vsUBound*ones(numLayer,1);0.005*lambdaFundamentalMax*ones(numLayer-1,1),2*lambdaFundamentalMax*ones(numLayer-1,1)];

%% 设置反演参数
% 预处理最速下降法中的平衡因子，不要取1和0！！！
theta = [1e-6 1e-5 1e-4 1e-3 1e-2 1e-1 1.1 10]; % 比较合理的设置
% 百分比扰动步长的候选参数，横波速度与厚度同时反演
alpha = [0.005 0.01 0.02 0.04 0.08];

misfitType = 'L2';   % 目标函数类型选为基于L2范数类型，也可以选择L1型

%% 设置用以反演的结构体
ObsInfo(i).f = f1;
ObsInfo(i).pv = pvObserved;
ObsInfo(i).Wd = Wd;
ObsInfo(i).modeSN = modeSN;
ModelInfo(i).Bound = Bound;
ModelInfo(i).Ini = mIni;
ModelInfo(i).den = den;
ModelInfo(i).vpdvs = vpdvs;
InvParameterInfo(i).theta = theta;
InvParameterInfo(i).alpha = alpha;
InvParameterInfo(i).maxIter = maxIter;
InvParameterInfo(i).misfitType = misfitType;


end
%% 反演
global n_mode;
n_mode = 1;
tic
parfor i=1:nc
[mInv(:,i),fValue,~] = rayleighDCPSDIter(ObsInfo(i),ModelInfo(i),InvParameterInfo(i));
end
t0 = toc;
fprintf('反演时间为% f 秒\n', t0);
% lfValue=length(fValue);
% ob(1:lfValue,i)=fValue;

for i=1:nc
VSInv = mInv(1:numLayer,i)';
HInv = mInv(numLayer+1:end,i)';
pvPredicted(ks(i):end,i)= calcmulti(ObsInfo(i).f,VSInv,HInv,ModelInfo(i).vpdvs.*VSInv,ModelInfo(i).den);
end


%%
% numLayer = 5;   
ptNum=nc;

X = zeros(ptNum*numLayer,1); % 横向位置
Y = zeros(ptNum*numLayer,1); % 垂直位置，深度
Z = zeros(ptNum*numLayer,1); % 反演的横波速度

% dx = 1; % 测点间的距离，点距，单位 m
for i=1:ptNum
    for j=1:numLayer
        X((i-1)*numLayer+j) = (i-1)*dx;
        Y((i-1)*numLayer+j) = sum(mInv(numLayer+1:numLayer+j-1,i));
        Z((i-1)*numLayer+j) = mInv(j,i);
    end
end
% for i=1:ptNum
% ()
% end
[VSTomo,gridX,gridY] = kriging(X,Y,Z);

nd=fix(max(Y));%最大深度
ndp=fix(min(Y(numLayer:numLayer:end)));%画图深度
 for ii=1:nc
vs(:,i)=interp1(Y((ii-1)*numLayer+1:numLayer*ii),Z((ii-1)*numLayer+1:numLayer*ii),1:nd);
vsp(:,i)=interp1(Y((ii-1)*numLayer+1:numLayer*ii),Z((ii-1)*numLayer+1:numLayer*ii),1:nd,'previous');
% inv_dayall(:,qi(jj):qi(jj)+dayall(jj)-1)=cr_0;
 end

%% plot
figure
h=pcolor(round(offset*dx/2):ds:(nc-1)*ds+round(offset*dx/2),1:ndp,smooth2a(vsp(1:ndp,:),2,2));
% h=pcolor(round(offset*dx/2):ds:(nc-1)*ds+round(offset*dx/2),1:ndp,vsp(1:ndp,:));
shading interp;
set(h,'alphadata',isnan(vsp))
set(gca,'Ydir','reverse')
ylabel(' Depth (m)','FontSize',15);   
xlabel(' Distance （m） ','FontSize',15);
colormap(jet)
set(gca,'FontSize',15);
title(' ')
% annotation('textbox',[.00 .8 .1 .2],'String','(a)','EdgeColor','none','FontSize',15)
c=colorbar;
% caxis([0 10])
c.Label.String = 'Vs(m/s)';
c.FontSize=15; 
set(c.Label,'Position',[ 0.5 max(c.Limits)*1.07 ],'Rotation',360,'FontSize',15);
set(gcf,'Position',[240 200 1500 420])
set(gca,'LooseInset',get(gca,'TightInset'))
set(gca, 'LooseInset', [0,0,0.04,0]);
set(gca,'Layer','top');

figure
h=pcolor(round(offset*dx/2):ds:(nc-1)*ds+round(offset*dx/2),1:ndp,smooth2a(vs(1:ndp,:),1,2));
% h=pcolor(round(offset*dx/2):ds:(nc-1)*ds+round(offset*dx/2),1:ndp,vs(1:ndp,:));
shading interp;
set(h,'alphadata',isnan(vs))
set(gca,'Ydir','reverse')
ylabel(' Depth (m)','FontSize',15);   
xlabel(' Distance （m） ','FontSize',15);
colormap(jet)
set(gca,'FontSize',15);
title(' ')
% annotation('textbox',[.00 .8 .1 .2],'String','(a)','EdgeColor','none','FontSize',15)
c=colorbar;
% caxis([0 10])
c.Label.String = 'Vs(m/s)';
c.FontSize=15; 
set(c.Label,'Position',[ 0.5 max(c.Limits)*1.07 ],'Rotation',360,'FontSize',15);
set(gcf,'Position',[240 200 1500 420])
set(gca,'LooseInset',get(gca,'TightInset'))
set(gca, 'LooseInset', [0,0,0.04,0]);
set(gca,'Layer','top');


%% 绘制网格化后的横波速度拟2D剖面
% pvPredicted=zeros(length(obsData.f),24);
% for i=1:24
%     VSInv = mInv(1:numLayer,i)';HInv = mInv(numLayer+1:end,i)';
% pvPredicted(ks(i):end,i)= calcmulti(f(ks(i):end),VSInv,HInv,vpdvs.*VSInv,den);
% end
figure;
pcolor(gridX,gridY,VSTomo');shading interp;
set(gca,'Ydir','reverse');c=colorbar;
colormap(jet)
title(' ')
xlabel(' Day ');ylabel('Depth (m)');
set(get(c,'title'), 'string','Vs (m/s)')
set(gcf,'Position',[640 558 800 420],'Renderer','painters')
set(gca,'FontSize',15);
set(gca,'LooseInset',get(gca,'TightInset'))
set(gca, 'LooseInset', [0,0,0.04,0]);
% 
% % imgaussfilt
figure
hp=imagesc(round(offset*dx/2):ds:(nc-1)*ds+round(offset*dx/2),f,pvPredicted);
set(hp,'alphadata',~isnan(cr_01((ks:end),:)))
set(gca,'Ydir','normal')
ylabel(' Frequency(Hz)','FontSize',15);   xlabel('  Distance （m） ','FontSize',15);
colormap(jet)
set(gca,'FontSize',15);
title(' ')
% annotation('textbox',[.00 .8 .1 .2],'String','(a)','EdgeColor','none','FontSize',15)
c=colorbar;
% caxis([116 544])
% caxis([87 533.7])
% caxis([95 575])
c.Label.String = 'V (m/s)';
c.FontSize=15; 
set(c.Label,'Position',[ 0.5 max(c.Limits)*1.08 ],'Rotation',360,'FontSize',15);
% set(gcf,'Position',[640 558 560 420])
set(gcf,'Position',[640 558 800 420])
set(gca,'LooseInset',get(gca,'TightInset'))
set(gca, 'LooseInset', [0,0,0.04,0]);
% 
figure
cr_01=nan(nf,nc);
for i=1:nc
    cr_01(ks(i):end,i)=(obsData(ks(i):end,i));
end
h=imagesc(round(offset*dx/2):ds:(nc-1)*ds+round(offset*dx/2),f,cr_01((ks:end),:));
set(h,'alphadata',~isnan(cr_01((ks:end),:)))
set(gca,'Ydir','normal')
ylabel(' Frequency(Hz)','FontSize',15);   xlabel('  Distance （m） ','FontSize',15);
colormap(jet)
set(gca,'FontSize',15);
title(' ')
% annotation('textbox',[.00 .8 .1 .2],'String','(a)','EdgeColor','none','FontSize',15)
c=colorbar;
% caxis([116 544])
% caxis([87 533.7])
% caxis([95 575])
c.Label.String = 'V (m/s)';
c.FontSize=15; 
set(c.Label,'Position',[ 0.5 max(c.Limits)*1.08 ],'Rotation',360,'FontSize',15);
% set(gcf,'Position',[640 558 560 420])
set(gcf,'Position',[640 558 800 420])
set(gca,'LooseInset',get(gca,'TightInset'))
set(gca, 'LooseInset', [0,0,0.04,0]);
%% 为绘图准备数据
% VSIni = mIni(1:numLayer);HIni = mIni(numLayer+1:end);
% VSInv = mInv(1:numLayer);HInv = mInv(numLayer+1:end);
% pvPredicted = calcmulti(f,VSInv,HInv,vpdvs.*VSInv,den);
% 
% VSIniSta = [VSIni(1) VSIni]; depthIniSta = zeros(1,numLayer+1);
% VSInvSta = [VSInv(1) VSInv]; depthInvSta = zeros(1,numLayer+1);
% for i=2:numLayer
%     depthIniSta(i) = sum(HIni(1:i-1));
%     depthInvSta(i) = sum(HInv(1:i-1));
% end
% depthIniSta(end) = 10;depthInvSta(end) = 10;
% [VSIniSta,depthIniSta] = stairs(VSIniSta,depthIniSta);
% [VSInvSta,depthInvSta] = stairs(VSInvSta,depthInvSta);
% 
% %% 绘制频散曲线拟合和反演的1D横波速度剖面
% figure;
% subplot(1,2,1);
% plot(f,pvObserved,'r','marker','.','markersize',6,'linestyle','none');
% hold on;
% plot(f,pvPredicted,'k-');
% legend('Observed','Predicted');
% xlabel('Frequency (Hz)');ylabel('Phase velocity (m/s)');
% title('Comparison of the observed and predicted values');
% subplot(1,2,2);
% h = plot(VSIniSta,depthIniSta,'b-',VSInvSta,depthInvSta,'k-');
% set(gca,'YDir','reverse'); xlim([200, 700]);
% legend(h,'Initial','Inverted');
% xlabel('S-wave velocity (m/s)');ylabel('Depth (m)');
% title('Initial and inverted result');