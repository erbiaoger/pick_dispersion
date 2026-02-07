% n = 0:15;
% x = 0.84.^n;
% y = circshift(x,5);
% [c,lags] = xcorr(x,y);
% stem(lags,c)
% 
% cc=xcorr(seismo_v_d(:,:,1));
% 
% imagesc(cc(:,1:169));
 load('data_model3.mat')
 for is=1:43
 seismo_v_d(:,:,is)=norm_trace(seismo_v_d(:,:,is));
 end
for i=1:170
    cc(:,i)=xcov(seismo_v_d(:,i,1),(seismo_v_d(:,1,1)));
end
for i=1:170
    ccx(:,i)=xcorr(seismo_v_d(:,i,1),(seismo_v_d(:,1,1)));
end
ccc=ccx(1300:end-200,:);
%% 
dx=1;M=4;
vmin=300;
vmax=1500;
np=vmax-vmin+1;
df=0.2;
fmin=10;
fmax=80;
f=fmin:df:fmax;
dt=0.0003;
% data=seismo_v_d;
% [nt,ng,ns]=size(data);
m=0;FK=0;offset=170;
[a,b,c]=size(seismo_v_d);  

for is=1
% [cr_0(:,is),m3]=RTobst(ccc(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,a,b,dx,offset,m,FK,M);
[cr_0d(:,is),m3d]=RTobst(seismo_v_d(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,a,b,dx,offset,m,FK,M);
end 
offset=10;
for is=1
% [cr_0(:,is),m3]=RTobst(ccc(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,a,b,dx,offset,m,FK,M);
[cr_0d10(:,is),m3d10]=RTobst(seismo_v_d(:,:,is),is,df,dt,np,vmin,vmax,fmin,fmax,a,b,dx,offset,m,FK,M);
end 
%%
offset=10;
[data4]=SCG(seismo_v_d,offset,0,4);
data=data4(1300:end-200,165:end,41);
dx=1;M=4;
vmin=300;
vmax=1500;
np=vmax-vmin+1;
df=0.2;
fmin=10;
fmax=80;
f=fmin:df:fmax;
dt=0.0003;
% data=seismo_v_d;
[nt,ng,ns]=size(data);
m=0;FK=0;
% offset=6;
[a,b]=size(data);  
for is=1
[cr_0c(:,is),m3c]=RTobst(data(:,:),is,df,dt,np,vmin,vmax,fmin,fmax,a,b,dx,offset,m,FK,M);
end 
% for is=1:41
% imagesc(seismo_v_d(:,:,is))
% pause(0.3)
% end 
%%
figure
plot(f,cr_0d,'k-','LineWidth',1.5) 
hold on
plot(f,cr_0d10,'b-','LineWidth',1.5) 
plot(f,cr_0c,'r-','LineWidth',1.5) 
ylabel('Phase velocity (m/s)','FontSize',15);
xlabel('Frequency (Hz)','FontSize',15)
 set(gca,'FontSize',15);
 xlim([fmin,fmax])
legend(['\fontname{Times New Roman}MASW170' ],['\fontname{Times New Roman}MASW10'],['\fontname{Times New Roman}SCG-MASW'])