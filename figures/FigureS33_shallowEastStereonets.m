
%=======================================================================
% Plot focal mechanisms for Before, During, After using one file
%=======================================================================
clc; clear; close all;

% === Basic parameters ===
fields = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
projects = {'Before','During','After'};
sizefac = 0.03;
start = 1;

% === Load ONE dataset ===
load([fm4root '/02-data/G_FM/G_2015Erp_polished.mat']);
% This file contains: event1, event2, event3

% === Define eruption phases ===
date_BF = datenum(2015, 4, 24, 8, 0, 0);
date_DR = datenum(2015, 5, 19);

% === Split events into 3 periods ===
idx_BF = [event1.time] < date_BF;
idx_DR = [event1.time] >= date_BF & [event1.time] <= date_DR;
idx_AF = [event1.time] > date_DR;


event1_groups = {event1(idx_BF), event1(idx_DR), event1(idx_AF)};
event2_groups = {event2(idx_BF), event2(idx_DR), event2(idx_AF)};
event3_groups = {event3(idx_BF), event3(idx_DR), event3(idx_AF)};


% === Initialize figure ===
hFig1 = figure('Color', 'w');
set(hFig1, 'Position', [200 200 1400 800]);
t = tiledlayout(3,10,'TileSpacing','compact','Padding','compact');
n = 1;
titles = {'Before eruption','During eruption','After eruption'};

for gp = 1:length(projects)
    e1 = event1_groups{gp};
    e2 = event2_groups{gp};
    e3 = event3_groups{gp};

    % --- Filter region and quality ---
    e1([e1.lat] > 45.95 | [e1.lat] < 45.94) = [];
    e1([e1.lon] > -129.98 | [e1.lon] < -130.00) = [];
    e1([e1.mechqual] == 'D') = [];
    e1([e1.mechqual] == 'C') = [];
    %e1([e1.mechqual] == 'B') = [];
    e1([e1.polmisfit] > 1) = [];
    e1([e1.faultType] == 'U') = [];
    e1([e1.depth] > 1.2) = [];

    % --- Separate by fault type ---
    SS = e1([e1.faultType] == 'S');
    NF = e1([e1.faultType] == 'N');
    RF = e1([e1.faultType] == 'R');

    % --- Select subset and define display order ---
    listss1=[2 4 16 18];
    switch gp
        case 1  % Before eruption: SS–N–R
            orderList = [SS(1:min(4,end)), NF(2:min(5,end)), RF(2:3:5)];
        case 2  % During eruption: SS–R–N
            orderList = [SS(listss1), RF(1:min(4,end)), NF(1:min(2,end))];
        case 3  % After eruption: SS–N–R
            orderList = [SS(5:min(8,end)), NF(1:min(4,end)), RF(1:min(2,end))];
    end

    % --- Match across event sets ---
    ids1 = [orderList.id];

[tf2, loc2] = ismember(ids1, [e2.id]);
e2sel = e2(loc2(tf2));

[tf3, loc3] = ismember(ids1, [e3.id]);
e3sel = e3(loc3(tf3));

    %ids1 = [orderList.id];
    
    % [~, ia2] = intersect([e2.id], ids1,'stable');
    % [~, ia3] = intersect([e3.id], ids1,'stable');
    % e2sel = e2(ia2);
    % e3sel = e3(ia3);

    % === Plot in your specified order ===
    for i = 1:length(orderList)
        ax = nexttile((gp-1)*10 + i);
        %subplot(3,10,(gp-1)*10+i)
        if ~isempty(orderList(i).avfnorm)
            plot_filled_mech_mc(orderList(i).avfnorm(1,:), ...
                orderList(i).avslip(1,:), orderList(i).color);
            hold on
        end

        % Polarity overlays
        jNeg = find(e3sel(i).pol < 0);
        plot_focal_base2(e3sel(i).azi(jNeg), e3sel(i).takeoff(jNeg), -e3sel(i).pol(jNeg), ...
            cell2mat(e3sel(i).sta'), e3sel(i).s2ppred(jNeg)*0.06+0.02, [1 1 0], [], 3);
        jPos = find(e3sel(i).pol > 0);
        plot_focal_base2(e3sel(i).azi(jPos), e3sel(i).takeoff(jPos), e3sel(i).pol(jPos), ...
            cell2mat(e3sel(i).sta'), e3sel(i).s2ppred(jPos)*0.06+0.02, [0 0.5 1], [], 3);

        axis equal off
        if i == 1
            title(ax, titles{gp}, 'FontSize', 22, 'FontWeight', 'bold');
        end
        %title(orderList(i).faultType, 'FontSize', 10)
    end
end


%sgtitle('Focal Mechanisms Ordered by Fault Type (Before, During, After 2015 Eruption)', 'FontSize', 14, 'FontWeight', 'bold');

% %=======================================================================
% % 3D Location plot
% %=======================================================================
% figure;
% scatter3(location(:,1),location(:,2),location(:,3),10,'k');
% hold on;
% 
% axial_calderaRim;
% [calderaRim(:,2), calderaRim(:,1)] = latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));
% plot(calderaRim(:,2), calderaRim(:,1),'k','LineWidth',3);
% 
% sta = axial_stationsNewOrder;
% sta = sta(1:7);
% for i = 1:length(sta)
%     [sta(i).x, sta(i).y] = latlon2xy_no_rotate(sta(i).lat, sta(i).lon);
%     plot(sta(i).x, sta(i).y,'s','MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',10);
%     text(sta(i).x, sta(i).y, sta(i).name(3:end))
% end
% 
% grid on; axis equal; view(2);
% set(gca,'FontSize',16)
% xlabel('X km'); ylabel('Y km');
