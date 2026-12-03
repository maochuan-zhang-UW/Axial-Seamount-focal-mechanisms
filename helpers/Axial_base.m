alpha=1;
doColor = false;
scale = 100;
if alpha>=0
  axial_lava2011
  for i=1:length(lava)
    if doColor
      fill(lava(i).xy(:,1),lava(i).xy(:,2),[.6 .9 .9],'edgecolor','none','facealpha',alpha)
    else
      fill(lava(i).xy(:,1),lava(i).xy(:,2),[.95 .95 .95],'edgecolor','none','facealpha',alpha)
    end
  end
  for i=1:length(hole)
    fill(hole(i).xy(:,1),hole(i).xy(:,2),[1 1 1],'edgecolor','none','facealpha',alpha)
  end
end

axial_lava2015
for i=1:length(flow2015)
  if doColor
    fill(flow2015(i).lon,flow2015(i).lat,[.9 .6 .9],'edgecolor','none','facealpha',abs(alpha))
  else
    fill(flow2015(i).lon,flow2015(i).lat,[.8 .8 .8],'edgecolor','none','facealpha',abs(alpha))
  end
end

axial_calderaRim
%plot(calderaRim(:,1),calderaRim(:,2),'-k','linewidth',1)
plot(calderaRim(:,1),calderaRim(:,2),'-k','linewidth',2)
axial_sills
%plot(sills.xy(:,1),sills.xy(:,2),'--k','linewidth',0.5)
% plot(sills.center(1),sills.center(2),'+k','markersize',18,'linewidth',2)
% 
% axial_inflation
% plot(inflation.xy(:,1),inflation.xy(:,2),'xk','markersize',18,'linewidth',2)

station = axial_stationsNewOrder;
hStation = plot([station.lon],[station.lat],'sk','markerfacecolor','k','markersize',max(6,min(18,6*scale/40)));

hold on;
fiss=importdata([[fm4root '/external/FM/02-data/Alldata/'] ...
    'Fissures2015/JdF_Axial_Clague/Axial-2015-fissures-points-geo-v2.txt']);
fiss=[fiss.data];
ind=unique(fiss(:,1));
for i=1:length(ind)
    ind_p=find(fiss(:,1)==ind(i));
    fiss_p=fiss(ind_p,:);
    plot(fiss_p(:,2),fiss_p(:,3),'k-',LineWidth=1);
    hold on;
end
hold on;
% lava=importdata(['data/external/FM/02-data/Alldata/' ...
%     'Fissures2015/JdF:Axial_Clague/Axial-2015-lava-points-geo-v2.txt']);
% hold on;
% lava=[lava.data];
% ind=unique(lava(:,2));
% for i=1:length(ind)
%     ind_p=find(lava(:,2)==ind(i));
%     lava_p=lava(ind_p,:);
%     plot(lava_p(:,3),lava_p(:,4),'g',LineWidth=2);
%     hold on;
% end

fiss=importdata([[fm4root '/external/FM/02-data/Alldata/'] ...
    'Fissures2011/JdF_Axial_Clague/Axial-2011-fissures-points-geo-v2.txt']);
fiss=[fiss.data];
ind=unique(fiss(:,1));
for i=1:length(ind)
    ind_p=find(fiss(:,1)==ind(i));
    fiss_p=fiss(ind_p,:);
    plot(fiss_p(:,2),fiss_p(:,3),'k-',LineWidth=1);
    hold on;
end
hold on;
%clear;

fiss=load([fm4root '/external/FM/02-data/Alldata/Axial-1998-Fissures.txt']);
ind=unique(fiss(:,1));
for i=1:length(ind)
    ind_p=find(fiss(:,1)==ind(i));
    fiss_p=fiss(ind_p,:);
    plot(fiss_p(:,2),fiss_p(:,3),'k-',LineWidth=1);
    hold on;
end
hold on;