

function [x1,locs_all1]=peaks1(dataim)
[~,b]=size(dataim);
pks_all1=[];locs_all1=[];x1=[];
for i=1:b
    [pks1,locs1]=findpeaks(dataim(:,i));
    pks_all1 = [pks_all1;pks1];
    x1 = [x1;i*ones(length(locs1),1)];
    locs_all1 = [locs_all1;locs1];
end
end