function [idx,que]=pickini(ml,ini,vini)
[a,b]=size(ml);
chazhi=ones(b,1);
idx=zeros(1,b);
idx(ini)=vini;
%% left of ini
% if idx(ini)>a-3
%  dvmax(ini)=a;
% else
% [~,mlmax]=findpeaks(-ml(idx(ini):a,ini));
%    if isempty(mlmax)
%      dvmax(ini)=a;
%    else
%      dvmax(ini)=idx(ini)+min(mlmax);
%    end
% end
%     if idx(ini)<3
%      dvmin(ini)=1;
%     else
%      [~,mlmin]=findpeaks(-ml(1:idx(ini),ini));
%        if isempty(mlmin)
%         dvmin(ini)=1;
%        else
%         dvmin(ini)=max(mlmin);
%        end
%     end
% for ixml=ini-1:-1:1
% if idx(ixml+1)==a
% idx(ixml)=a;
% dvmax(ixml)=dvmax(ixml+1);
% dvmin(ixml)=dvmin(ixml+1);
% else
%     if idx(ixml+1)>a-3
%      dvmax(ixml)=a;
%     else
%     [~,mlmax]=findpeaks(-ml(idx(ixml+1):a,ixml));
%        if isempty(mlmax)
%          dvmax(ixml)=a;
%        else
%          dvmax(ixml)=idx(ixml+1)+min(mlmax);
%        end
%     end
%         if idx(ixml+1)<3
%          dvmin(ixml)=1;
%         else
%          [~,mlmin]=findpeaks(-ml(1:idx(ixml+1),ixml));
%            if isempty(mlmin)
%             dvmin(ixml)=1;
%            else
%             dvmin(ixml)=max(mlmin);
%            end
%         end
%  [~,id]=max(ml(dvmin(ixml):dvmax(ixml),ixml));
%  idx(ixml)=dvmin(ixml)+id-1;
% end
% end
%% left of ini
[~,lomax1]=findpeaks(ml(:,ini));
for ixml=ini-1:-1:1
    [~,lomax2]=findpeaks(ml(:,ixml));
    m=length(lomax1);
    if lomax2
        n=length(lomax2);
        cost=nan(m,n);
        for i=1:m
            for j=1:n
                cost(i,j)=abs(lomax1(i)-lomax2(j));
            end
        end
        lj1=zeros(1,m);
        lj2=zeros(1,n);
        for i=1:m
            [~,lj1(i)]=min(cost(i,:));
        end
        for j=1:n
            [~,lj2(j)]=min(cost(:,j));
        end
        ljj1=zeros(1,m);
        ljj2=zeros(1,n);
        for i=1:m
            if lj2(lj1(i))==i
                ljj1(i)=lj1(i);
            end
        end
        for j=1:n
            if lj1(lj2(j))==j
                ljj2(j)=lj2(j);
            end
        end
        ljj1(ljj1==0)=[];
        ljj2(ljj2==0)=[];
        ind1=find(lomax1(ljj2)==idx(ixml+1));
        if ind1
            idx(ixml)=lomax2(ljj1(ind1));
            lomax1=lomax2;
        else
            %         idx(ixml)=idx(ixml-1);
            chazhi(1:ixml)=0;
            break
        end
    else
        chazhi(1:ixml)=0;
        break
    end
end
%% right of ini
[~,lomax1]=findpeaks(ml(:,ini));
for ixml=ini+1:b
    [~,lomax2]=findpeaks(ml(:,ixml));
    m=length(lomax1);
    if lomax2
        n=length(lomax2);
        cost=nan(m,n);
        for i=1:m
            for j=1:n
                cost(i,j)=abs(lomax1(i)-lomax2(j));
            end
        end
        lj1=zeros(1,m);
        lj2=zeros(1,n);
        for i=1:m
            [~,lj1(i)]=min(cost(i,:));
        end
        for j=1:n
            [~,lj2(j)]=min(cost(:,j));
        end
        ljj1=zeros(1,m);
        ljj2=zeros(1,n);
        for i=1:m
            if lj2(lj1(i))==i
                ljj1(i)=lj1(i);
            end
        end
        for j=1:n
            if lj1(lj2(j))==j
                ljj2(j)=lj2(j);
            end
        end
        ljj1(ljj1==0)=[];
        ljj2(ljj2==0)=[];
        ind1=find(lomax1(ljj2)==idx(ixml-1));
        if ind1
            idx(ixml)=lomax2(ljj1(ind1));
            lomax1=lomax2;
        else
            %         idx(ixml)=idx(ixml-1);
            chazhi(ixml:b)=0;
            break
        end
    else
        chazhi(ixml:b)=0;
        break
    end
end
que=find(chazhi==1);
% cr_0(que)=idx(que);
% idxc=interp1(que,idx(que),1:b,'linear');
% cr_0=interp1(find(~isnan(idxc)),idxc(~isnan(idxc)),1:b,'nearest','extrap');
end