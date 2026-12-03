%% Figures S7 and S8, extended to 2026 -- take-off and azimuth uncertainty
%  arising from hypocentre location error
%
% S7  histograms of the take-off angle standard deviation at each station
% S8  histograms of the azimuth standard deviation at each station
%
% both produced by perturbing the hypocentre and re-computing the geometry.
%
% WHY IT IS RECOMPUTED. The published script reads
% 01-scripts/HASH_Manual2/TakeOffAzimuth0203.mat, which holds takeoffsta and
% azimuthsta as 4,090 clusters x 7 stations. Nothing on this machine writes
% that file -- the folder contains the .mat and nothing else -- so it cannot be
% extended, only regenerated. The "0203" in the name is the 0.2 km vertical /
% 0.3 km horizontal location uncertainty.
%
% METHOD, following the published caption exactly. This is a deterministic
% two-point difference, not a Monte Carlo standard deviation:
%
%   "Uncertainty values are calculated by determining the take-off azimuth for
%    hypocentres displaced 0.2 km to either side of the vertical plane defined
%    by the earthquake and dividing the absolute difference by two."
%
% The two figures perturb DIFFERENT coordinates, which is what the "0203" in
% the archived file name records:
%
%   S7  DEPTH, +-0.3 km. The take-off angle is evaluated at the catalog depth
%       plus and minus 0.3 km, at the unchanged epicentral distance:
%           sigma_take = |take(z+0.3) - take(z-0.3)| / 2
%       Caption target: mean 13 deg.
%
%   S8  HORIZONTAL, +-0.2 km perpendicular to the vertical plane through the
%       earthquake and the station, which rotates the azimuth. The
%       half-difference is exactly
%           sigma_azi = atan(0.2 / r)
%       so azimuth uncertainty depends only on epicentral distance r, reaching
%       5 deg at r = 2.29 km and growing steeply for closer events.
%       Caption target: mean 5 deg.
%
% Take-off angles come from 01-scripts/hash_mk_table.m, a port of MK_TABLE from
% HASH's vel_subs.f, validated at 0.10 deg mean bias against HASH's own veltest
% output. The caption specifies "the average 1-D velocity model", so the 15
% models of Figure S5 are averaged onto a common depth grid and a single table
% is built from the mean profile.
%
% PER CLUSTER, NOT PER EVENT. One value per composite, as the published figure
% does (its 4,090 rows are clusters). Events inside a cluster sit about 22 m
% apart horizontally and 40 m vertically, an order of magnitude tighter than
% the location uncertainty itself, so using events would repeat each
% determination about five times and inflate the histogram counts without
% adding information.
%
% VALIDATION. The archived TakeOffAzimuth0203.mat has take-off column means of
% 11.8-13.5 deg, matching the caption's stated 13 deg, which confirms that S7
% perturbs depth by 0.3 km rather than position horizontally.
%
% Input:  G_HASH_Merge_final.mat (event1), 02-data/A_All/Station_velo.mat,
%         the reference 1-D velocity model
% Output: 03-output-graphics/FigureS07_takeoff_uncertainty_ext2026.png
%         03-output-graphics/FigureS08_azimuth_uncertainty_ext2026.png
%         02-data/TakeOffAzimuth0203_ext2026.mat  -- every intermediate array

clc; clear; close all;

root   = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
velFile = [fm4root '/external/FM/01-scripts/HASH_Manual/velmod2.dat'];

fields      = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
fieldsnames = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
letters     = {'(a)','(b)','(c)','(d)','(e)','(f)','(g)'};

dHoriz = 0.2;     % km, horizontal displacement, S8 azimuth
dDepth = 0.3;     % km, depth displacement,      S7 take-off

%% ---- stations -----------------------------------------------------------
S = load(fullfile(root, '02-data', 'A_All', 'Station_velo.mat'), 'sta');
staLat = zeros(1,7); staLon = zeros(1,7);
for k = 1:7
    j = find(strcmp({S.sta.name}, fieldsnames{k}), 1);
    staLat(k) = S.sta(j).lat;
    staLon(k) = S.sta(j).lon;
end

%% ---- composites ---------------------------------------------------------
C  = load(fullfile(root, 'G_HASH_Merge_final.mat'), 'event1');
ev = C.event1;
clear C;
ev([ev.lat] > 45.969 | [ev.lon] < -130.03) = [];
lat0 = [ev.lat]; lon0 = [ev.lon]; dep0 = [ev.depth];
cid  = [ev.id];  ctime = [ev.time];
nC   = numel(ev);
fprintf('%d composite mechanisms inside the map\n', nC);

%% ---- average 1-D velocity model, then its take-off table -----------------
velDir = [fm4root '/external/FM/02-data/Alldata/Bailard3DV/vel/'];
modelNames = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1', ...
              'W1','W2','S1','E1','E2','E3','E4'};
zc = (0:0.05:4)';
V = zeros(numel(zc), numel(modelNames)+1);
for m = 1:numel(modelNames)
    mm = load([velDir 'velmod_' modelNames{m} '.dat']);
    V(:,m) = interp1(mm(:,1), mm(:,2), zc, 'linear', 'extrap');
end
mm = load(velFile);                                  % Wang et al. (2024)
V(:,end) = interp1(mm(:,1), mm(:,2), zc, 'linear', 'extrap');
avgProfile = [zc, mean(V,2); 40, 8.2];
avgFile = fullfile(tempdir, 'velmod_average15.dat');
dlmwrite(avgFile, avgProfile, 'delimiter', '\t', 'precision', 6);
fprintf('averaged %d velocity models -> %s\n', size(V,2), avgFile);

[TK, distGrid, depGrid] = hash_mk_table(avgFile);
fprintf('take-off table: %d ranges x %d depths\n', numel(distGrid), numel(depGrid));

%% ---- two-point differences ----------------------------------------------
% Every intermediate array is kept so the calculation can be audited.
dist0      = zeros(nC, 7);    % unperturbed epicentral distance
azi0       = zeros(nC, 7);    % unperturbed azimuth, event -> station
take0      = zeros(nC, 7);    % unperturbed take-off angle
takeMinus  = zeros(nC, 7);    % take-off at depth - dDepth
takePlus   = zeros(nC, 7);    % take-off at depth + dDepth
aziMinus   = zeros(nC, 7);    % azimuth, epicentre -dHoriz out of plane
aziPlus    = zeros(nC, 7);    % azimuth, epicentre +dHoriz out of plane
takeoffsta = zeros(nC, 7);
azimuthsta = zeros(nC, 7);

for k = 1:7
    dx = (staLon(k) - lon0) .* 111.19 .* cosd(lat0);      % east
    dy = (staLat(k) - lat0) .* 111.19;                    % north
    r  = hypot(dx, dy);

    dist0(:,k) = r;
    azi0(:,k)  = mod(atan2d(dx, dy), 360);
    take0(:,k) = interp2(depGrid, distGrid, TK, dep0, r, 'linear');

    % DEPTH shifted by +-dDepth at fixed distance -> take-off angle
    zm = max(dep0 - dDepth, 1e-6);
    zp = dep0 + dDepth;
    takeMinus(:,k) = interp2(depGrid, distGrid, TK, zm, r, 'linear');
    takePlus(:,k)  = interp2(depGrid, distGrid, TK, zp, r, 'linear');
    takeoffsta(:,k) = abs(takePlus(:,k) - takeMinus(:,k)) / 2;

    % OUT of plane: epicentre shifted +-dHoriz perpendicular -> azimuth
    dAzi = atan2d(dHoriz, r);
    aziMinus(:,k) = mod(azi0(:,k) - dAzi', 360);
    aziPlus(:,k)  = mod(azi0(:,k) + dAzi', 360);
    azimuthsta(:,k) = dAzi';        % = |aziPlus - aziMinus| / 2
end

fprintf('\n%-8s %10s %12s %12s\n', 'station', 'median r', 'takeoff unc', 'azimuth unc');
for k = 1:7
    fprintf('%-8s %9.2f%s %11.2f%s %11.2f%s\n', fieldsnames{k}, ...
        median(dist0(:,k),'omitnan'), ' km', ...
        mean(takeoffsta(:,k),'omitnan'), char(176), ...
        mean(azimuthsta(:,k),'omitnan'), char(176));
end

%% ---- save every intermediate array --------------------------------------
outMat = fullfile(root, '02-data', 'TakeOffAzimuth0203_ext2026.mat');
meta = struct('dHoriz_km', dHoriz, 'dDepth_km', dDepth, ...
    'velocity_model', 'average of 15 1-D models', ...
    'method', ['two-point difference: S7 take-off from depth +-0.3 km at fixed ' ...
               'distance, S8 azimuth from +-0.2 km perpendicular to the ' ...
               'vertical plane, each halved']);
save(outMat, 'takeoffsta', 'azimuthsta', 'dist0', 'azi0', 'take0', ...
     'takeMinus', 'takePlus', 'aziMinus', 'aziPlus', ...
     'lat0', 'lon0', 'dep0', 'cid', 'ctime', 'staLat', 'staLon', ...
     'fieldsnames', 'distGrid', 'depGrid', 'TK', 'avgProfile', 'meta');
fprintf('\nSaved every intermediate array to %s\n', outMat);

%% ===== Figure S7: take-off angle =====
figure; set(gcf, 'Position', [886 597 954 787], 'Color', 'w', 'InvertHardcopy','off');
for kz = 1:7
    subplot(3,3,kz);
    b = takeoffsta(:,kz);  b(b == 0 | isnan(b)) = [];
    histogram(b, 0:2.5:25, 'FaceColor', 'b', 'EdgeColor', 'k');
    set(gca, 'FontSize', 12);
    title([fieldsnames{kz} ', Mean: ' num2str(mean(b),2)]);
    xlabel('Take off angle uncertainty (°)');
    ylabel('Earthquakes');
    xlim([0 25]);
    yl = ylim; ylim([0 yl(2)*1.18]);
    text(min(xlim)+0.02*range(xlim), max(ylim)-0.08*range(ylim), letters{kz}, ...
        'FontWeight','bold','FontSize',14);
end
exportgraphics(gcf, fullfile(root,'03-output-graphics', ...
    'FigureS07_takeoff_uncertainty_ext2026.png'), 'Resolution', 200, ...
    'BackgroundColor','white');

%% ===== Figure S8: azimuth angle =====
figure; set(gcf, 'Position', [886 597 954 787], 'Color', 'w', 'InvertHardcopy','off');
edges = 0:2.5:25;    % same bin width as S7
for kz = 1:7
    subplot(3,3,kz);
    b = azimuthsta(:,kz);  b(b == 0 | b > 50 | isnan(b)) = [];
    histogram(b, edges, 'FaceColor', 'b', 'EdgeColor', 'k');
    set(gca, 'FontSize', 12);
    title([fieldsnames{kz} ', Mean: ' num2str(mean(b),2)]);
    xlabel('Azimuth angle uncertainty (°)');
    ylabel('Earthquakes');
    xlim([0 25]);
    yl = ylim; ylim([0 yl(2)*1.18]);
    text(min(xlim)+0.02*range(xlim), max(ylim)-0.08*range(ylim), letters{kz}, ...
        'FontWeight','bold','FontSize',14);
end
exportgraphics(gcf, fullfile(root,'03-output-graphics', ...
    'FigureS08_azimuth_uncertainty_ext2026.png'), 'Resolution', 200, ...
    'BackgroundColor','white');

fprintf('Saved both figures\n');
