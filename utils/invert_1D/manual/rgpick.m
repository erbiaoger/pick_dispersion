function[cr_0]=rgpick(cr_0,m3,f,vmin,vmax)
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
        hh=imagesc(f,vmin:vmax,m3(:,:,trnum));
        set(gca,'Ydir','normal')
        colormap(jet)
        ylabel('Phase velocity(m/s)');xlabel('Frequency(Hz)')
        hold on
        [x1,locs_all1]=peaks1(m3(:,:,trnum));
        scatter(f(x1),locs_all1+vmin-1,10,'r')
        h=plot(f,cr_0(:,trnum),'k--','LineWidth',1.5);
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
                [cr_1,cha ]=pickini(m3(:,:,trnum),xnum,ynum);
                delete(h)
                if button == 1
                    cr_0(cha,trnum) =cr_1(cha)+vmin-1;
                    
                else
                    que=cr_0(cha,trnum) == cr_1(cha)'+vmin-1;
                    chazhi=1:yy;
                    chazhi1=chazhi;
                    chazhi1(cha(que))=[];
                    if length(chazhi1)<2
                        cr_0(:,trnum)=(vmin+vmax)/2*ones(yy,1);
                    else
                        cr_0(:,trnum)=interp1(chazhi1,cr_0(chazhi1,trnum),chazhi,'linear');
                        cr_0(:,trnum)=interp1(find(~isnan(cr_0(:,trnum))),cr_0(~isnan(cr_0(:,trnum)),chazhi),chazhi,'nearest','extrap');
                    end
                end
                h=plot(f,cr_0(:,trnum),'k--','LineWidth',1.5);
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
