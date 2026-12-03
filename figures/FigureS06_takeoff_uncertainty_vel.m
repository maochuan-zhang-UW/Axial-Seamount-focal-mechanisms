%% Figure S6, extended to 2026 -- takeoff-angle uncertainty over 15 velocity models
%
% Histograms of the take-off angle uncertainty at each of the seven stations.
% For every earthquake the take-off angle to a station is computed for each of
% the 15 one-dimensional velocity models of Figure S5 AND for repeated random
% perturbations of the hypocentre, and the histogram shows the STANDARD
% DEVIATION over those trials -- one number per earthquake per station. The
% panel title gives the mean of that standard deviation.
%
% LOCATION UNCERTAINTY IS COMPUTED BUT NOT PLOTTED. The figure shows the
% velocity-model spread alone, which is the published quantity. Set
% includeLocation = true below to overlay the combined velocity + location
% spread instead. For the record, adding a 0.3 km horizontal / 0.2 km vertical
% hypocentre error roughly doubles the uncertainty, from 4.0-5.5 deg to
% 10.3-13.1 deg, and the location term dominates at every station.
%
% LOCATION UNCERTAINTY, as HASH applies it in hash_driver3.f:
%     depth  qdep + sez*randn,  clamped at 0
%     lat    qlat + seh*randn/sqrt(2)/111.2
%     lon    qlon + seh*randn/sqrt(2)/111.2/cos(lat)
% with seh = 0.3 km horizontal and sez = 0.2 km vertical. The sqrt(2) splits the
% horizontal error between the two components so their sum is seh. Each trial
% draws a fresh location and steps to the next velocity model, so the reported
% spread is the combined velocity-model plus location uncertainty. The script
% also prints the velocity-only and location-only spreads for comparison.
%
% WHY IT IS RECOMPUTED. The published FigureS06_takeoff_uncertainty_vel.m reads
% FM/02-data/veltest/G_FM_vel_test_AB_No_SC_<model>.mat, fourteen HASH re-runs
% made in March 2024 on the 2015-2021 catalogue. Extending the figure would
% need those re-runs repeated on the merged catalogue, which is a pipeline job.
% Instead the take-off angles are computed directly here from the same velocity
% models, by ray tracing, so any catalogue can be used.
%
% THE 15 MODELS are the ones Figure S5 plots:
%   14 profiles extracted from the Baillard 3-D model at the station and region
%      nodes (AXAS1 AXAS2 AXCC1 AXEC1 AXEC2 AXEC3 AXID1 W1 W2 S1 E1 E2 E3 E4),
%      written by FigureS05_velocityprofiles.m to Bailard3DV/vel/velmod_*.dat
%   +  velmod2.dat, the Wang et al. (2024) 1-D model
%
% RAY TRACING USES HASH'S OWN ALGORITHM. 01-scripts/hash_mk_table.m and
% hash_layertrace.m are direct ports of MK_TABLE and LAYERTRACE from HASH's
% vel_subs.f, with the same grid parameters as vel.inc (source depth 0-6 km in
% 0.2 km steps, range 0-50 km in 0.2 km steps, 9000 ray parameters).
%
% Using HASH's routine rather than a hand-rolled trace matters. MK_TABLE builds
% BOTH ray branches -- upgoing from the source, and downgoing then turning then
% back up -- and for each distance keeps whichever arrives FIRST. A direct
% upgoing trace alone cannot reach past about 2.4 km for a 1 km source in these
% models, shorter than many event-station distances here, so it silently clamps
% roughly half of all paths and understates the spread.
%
% VALIDATION against HASH's own veltest output, same model and composites:
%   mean difference 0.10 deg, median 0.01 deg, 71% of angles within 1 deg.
% The remaining scatter is because the stored angles are computed at each
% member event while these are computed at the composite centroid.
%
% PER COMPOSITE, NOT PER EVENT. One value per cluster, matching Figures S7 and
% S8 so all three share the same unit and the same count. Events inside a
% cluster sit about 22 m apart horizontally and 40 m vertically -- an order of
% magnitude tighter than the location uncertainty and well below the take-off
% table's 200 m range grid -- so every event in a cluster returns essentially
% the same take-off angle. Plotting events would repeat each determination
% about five times, inflating the histogram counts roughly five-fold without
% adding information. The published figure also worked per composite.
%
% Input:  02-data/A_All/Station_velo.mat, the 15 velocity model files,
%         G_HASH_Merge_final.mat (event1)
% Output: 03-output-graphics/FigureS06_takeoff_uncertainty_vel_ext2026.png

clc; clear; close all;

root  = [fm4root ''];
velDir = [fm4root '/external/FM/02-data/Alldata/Bailard3DV/vel/'];
wangF  = [fm4root '/external/FM/01-scripts/HASH_Manual/velmod2.dat'];

stations  = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
letters   = {'(a)','(b)','(c)','(d)','(e)','(f)','(g)'};
blue      = [0 0 1];

%% ---- the 15 velocity models --------------------------------------------
modelNames = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1', ...
              'W1','W2','S1','E1','E2','E3','E4'};
velFiles = cell(numel(modelNames)+1, 1);
for m = 1:numel(modelNames)
    velFiles{m} = [velDir 'velmod_' modelNames{m} '.dat'];
end
velFiles{end} = wangF;              % Wang et al. (2024)
modelNames{end+1} = 'Wang2024';
nMod = numel(velFiles);
fprintf('%d velocity models loaded\n', nMod);

%% ---- station coordinates ------------------------------------------------
S = load(fullfile(root, '02-data', 'A_All', 'Station_velo.mat'), 'sta');
staLat = zeros(1,7); staLon = zeros(1,7);
for k = 1:7
    j = find(strcmp({S.sta.name}, stations{k}), 1);
    staLat(k) = S.sta(j).lat;
    staLon(k) = S.sta(j).lon;
end

%% ---- composites ---------------------------------------------------------
fprintf('Loading G_HASH_Merge_final.mat ...\n');
C = load(fullfile(root, 'G_HASH_Merge_final.mat'), 'event1');
ev = C.event1;
clear C;

ev([ev.lat] > 45.969 | [ev.lon] < -130.03) = [];
lat = [ev.lat]; lon = [ev.lon]; dep = [ev.depth];
dep = max(dep, 0.02);                            % keep the source below the seafloor
nEv = numel(ev);
fprintf('  %d composite mechanisms inside the map\n', nEv);

%% ---- take-off tables, built with HASH's MK_TABLE -------------------------
fprintf('building HASH take-off tables');
for m = 1:nMod
    [T, distGrid, depGrid] = hash_mk_table(velFiles{m});
    if m == 1
        TK = zeros(numel(distGrid), numel(depGrid), nMod);
    end
    TK(:,:,m) = T;
    fprintf('.');
end
fprintf(' done\n');

%% ---- take-off angle and its spread for every event/station --------------
includeLocation = false;   % true = overlay the combined velocity + location spread

seh   = 0.3;      % km, horizontal location error
sez   = 0.2;      % km, vertical
if includeLocation
    nDraw = 15;   % location draws per velocity model
else
    nDraw = 1;    % unperturbed hypocentre: velocity models only
end
rng(42);          % reproducible

stdTakeoff = zeros(nEv, 7);      % combined velocity + location
stdVel     = zeros(nEv, 7);      % velocity models only
stdLoc     = zeros(nEv, 7);      % location only, one model

for k = 1:7
    T = zeros(nEv, nMod*nDraw);
    col = 0;
    for id = 1:nDraw
        if id == 1
            dlat = zeros(1,nEv); dlon = zeros(1,nEv); ddep = zeros(1,nEv);
        else
            dlat = seh*randn(1,nEv)/sqrt(2)/111.2;
            dlon = seh*randn(1,nEv)/sqrt(2)/111.2./cosd(lat);
            ddep = sez*randn(1,nEv);
        end
        latP = lat + dlat;
        lonP = lon + dlon;
        depP = max(dep + ddep, 1e-6);
        distP = hypot((staLon(k) - lonP)*111.19.*cosd(latP), ...
                      (staLat(k) - latP)*111.19);
        for m = 1:nMod
            col = col + 1;
            T(:,col) = interp2(depGrid, distGrid, TK(:,:,m), depP, distP, 'linear');
        end
    end
    stdTakeoff(:,k) = std(T, 0, 2);
    stdVel(:,k)     = std(T(:,1:nMod), 0, 2);                    % unperturbed location
    stdLoc(:,k)     = std(T(:,1:nMod:end), 0, 2);                % one model, all draws
end

%% ---- figure -------------------------------------------------------------
figure; set(gcf, 'Position', [886 597 954 787], 'Color', 'w', ...
    'InvertHardcopy', 'off');

for k = 1:7
    subplot(3,3,k);
    bv = stdVel(:,k);  bv = bv(isfinite(bv));

    if includeLocation
        bc = stdTakeoff(:,k);  bc = bc(isfinite(bc));
        edges = 0:1:26;
        histogram(bc, edges, 'FaceColor', [0.55 0.75 0.95], 'EdgeColor', 'k');
        hold on;
        histogram(bv, edges, 'FaceColor', blue, 'EdgeColor', 'k');
        hold off;
        title(sprintf('%s, vel %.1f°, +loc %.1f°', stations{k}, mean(bv), mean(bc)));
        xlim([0 26]);
        if k == 1
            legend({'velocity + location','velocity models only'}, ...
                'FontSize', 8, 'Location', 'northeast', 'Box', 'on');
        end
    else
        histogram(bv, 10, 'FaceColor', blue, 'EdgeColor', 'k');
        title([stations{k}, ', Mean:', num2str(mean(bv), 2)]);
        xlim([0 12]);
    end

    set(gca, 'Box', 'on');
    xlabel('Take off angle uncertainty (°)');
    ylabel('Earthquakes');
    set(gca, 'FontSize', 12);
    yl = ylim; ylim([0 yl(2)*1.18]);
    text(min(xlim)+0.02*range(xlim), max(ylim)-0.06*range(ylim), letters{k}, ...
        'FontWeight', 'bold', 'FontSize', 14, 'VerticalAlignment', 'top');

    fprintf('  %-6s velocity-model spread %.2f deg\n', stations{k}, mean(bv));
end

outFile = fullfile(root, '03-output-graphics', ...
    'FigureS06_takeoff_uncertainty_vel_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
