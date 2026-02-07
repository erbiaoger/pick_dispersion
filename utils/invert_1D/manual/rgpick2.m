function[cr_0]=rgpick2(cr_0,m3,f,vmin,vmax)
[yy,xx]=size(cr_0);

x=1:xx;
figure(1)
imagesc(x,f,cr_0(:,:))
ylabel('Frequency(Hz)');xlabel('Shots(#)')
title(' ');
colormap(jet)
c=colorbar;
c.Label.String = 'V(m/s)';
c.FontSize=15;
set(gca,'FontSize',15);
set(gcf,'Position',[200 570 1500 420])
set(gca,'LooseInset',get(gca,'TightInset'))
set(gca, 'LooseInset', [0,0,0.04,0]);
while 1
    [xtr,ytr]=getpoint(' (shot)', ' (Hz)');
    if strcmp(xtr,'no') && strcmp(ytr,'no')
        close(1)
        break
    else
        trnum = round((xtr-x(1))/(x(2)-x(1)))+1;
        % tr = cr_0(:,trnum);
        
        figure(2)
        hh=pcolor(f,vmin:vmax,m3(:,:,trnum));
        shading interp
        set(gca,'Ydir','normal')
        colormap(jet)
        ylabel('Phase velocity(m/s)');xlabel('Frequency(Hz)')
        hold on
        [x1,locs_all1]=peaks1(m3(:,:,trnum));
        scatter(f(x1),locs_all1+vmin-1,20,'r')
        %      h=plot(f,cr_0(:,trnum),'k--','LineWidth',1.5);
        chazhi=ones(1,yy);
        for i=1:yy
            [~,locs1]=findpeaks(m3(:,i,trnum));
            if ~ismember(cr_0(i,trnum),locs1+vmin-1)
                chazhi(i)=0;
            end
        end
        
        if sum(chazhi)<yy
            h=scatter(f(chazhi==1),cr_0(chazhi==1,trnum),30,'k','+','LineWidth',1.5);
            h1=scatter(f(chazhi==0),cr_0(chazhi==0,trnum),30,'w','x','LineWidth',1.5);
        else
            h=scatter(f(chazhi==1),cr_0(chazhi==1,trnum),30,'k','+','LineWidth',1.5);
            h1=[];
        end
        title(['Amplitude spectrum of shot ' num2str(trnum) ]);
        set(gca,'FontSize',15);
        set(gcf,'Position',[200 50 1500 420])
        set(gca,'LooseInset',get(gca,'TightInset'))
        set(gca, 'LooseInset', [0,0,0.04,0]);
        
        while 1
            %     pause(0.25)
            
            [fini,vini,button]=getpoint(' (Hz)',' (m/s)');
            if strcmp(fini,'no') && strcmp(vini,'no')
                close(2)
                break
            else
                xnum = round((fini-f(1))/(f(2)-f(1)))+1;
                [~,lomax0]=findpeaks(m3(:,xnum,trnum));
                [~,idx]=min(abs(lomax0-vini+vmin-1));
                ynum=lomax0(idx);
                cr_1=ynum;
                cha=xnum;
                
                delete(h)
                delete(h1)
                if button == 1
                    cr_0(cha,trnum) =cr_1+vmin-1;
                    chazhi(cha)=1;
                else
                    if cr_0(cha,trnum) == cr_1+vmin-1
                        chazhi(cha)=0;
                    end
                end
                if sum(chazhi)<2
                    cr_0(:,trnum)=(vmin+vmax)/2*ones(yy,1);
                else
                    chamin=find(chazhi==1,1);
                    ad=0;
                    if chamin>1 %用很多if 判断a是否是1
                        dan=m3(cr_0(chamin-1)-vmin+1:end,chamin-1,trnum);
                        if length(dan)>=2
                            difdan=dan(2:end)-dan(1:end-1);
                            if difdan>0
                                ad=1;
                            end
                        else
                            ad=1;
                        end
                    end
                    if ad==1 %%最小插值点上一个点的区间是单调递增的
                        cr_0(:,trnum)=interp1(find(chazhi==1),cr_0(chazhi==1,trnum),1:yy,'linear');
                        cr_0(:,trnum)=interp1(find(~isnan(cr_0(:,trnum))),cr_0(~isnan(cr_0(:,trnum)),trnum),1:yy,'nearest','extrap');
                        cr_0(1:chamin-1,trnum)=vmax;
                        %用最大值
                    else
                        
                        cr_0(:,trnum)=interp1(find(chazhi==1),cr_0(chazhi==1,trnum),1:yy,'linear');
                        cr_0(:,trnum)=interp1(find(~isnan(cr_0(:,trnum))),cr_0(~isnan(cr_0(:,trnum)),trnum),1:yy,'nearest','extrap');
                    end
                end
                if sum(chazhi)<yy
                    
                    %           h=plot(f(chazhi==1),cr_0(chazhi==1,trnum),'k--','LineWidth',1.5);
                    h=scatter(f(chazhi==1),cr_0(chazhi==1,trnum),30,'k','+','LineWidth',1.5);
                    h1=scatter(f(chazhi==0),cr_0(chazhi==0,trnum),30,'w','x','LineWidth',1.5);
                    
                else
                    h1=[];
                    %        h=plot(f,cr_0(:,trnum),'k--','LineWidth',1.5);
                    h=scatter(f(chazhi==1),cr_0(chazhi==1,trnum),30,'k','+','LineWidth',1.5);
                end
            end
        end
        imagesc(x,f,cr_0(:,:))
        ylabel('Frequency(Hz)');xlabel('Shots(#)')
        title(' ');
        colormap(jet)
        c=colorbar;
        c.Label.String = 'V(m/s)';
        c.FontSize=15;
        set(gca,'FontSize',15);
        set(gcf,'Position',[200 570 1500 420])
        set(gca,'LooseInset',get(gca,'TightInset'))
        set(gca, 'LooseInset', [0,0,0.04,0]);
        
    end
end
