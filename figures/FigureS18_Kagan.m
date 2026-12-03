%% Figure S18, loose SKHASH, Kagan angle 1-D vs 3-D, with the gap screen
% REGROUP VARIANT, 2026-09-01. Reads the regrouped final catalogue
% (Event1D_3D_Extend_SKAHSH_*_Loose_QC_regroup.mat, 6,961 groups,
% every group satisfying eq. 5 and 6). The 240/60 ray-coverage screen
% is ALREADY BAKED INTO THAT FILE, so the inline screen below is neutralised
% (thresholds set to Inf) rather than deleted, which keeps the diagnostic
% print and the code shape identical to the sibling script.
% NOTE: a split group inherits its parent's solution, so the 6,961 rows carry
% only 6,605 DISTINCT mechanisms; 356 are duplicates.
% The script this was derived from is left untouched.
%
%
% A NEW-DATA version of FigureS18_Kagan_extSK.m; that script, the ext2026 one
% and the published one are all untouched.
%
% Input: data/Event1D_3D_Extend_SKAHSH_Loose.mat
%          event1D  9,051 composites
%          event3D  9,051 composites
%        both spanning 2015-01-27 to 2026-03-23
%
% TWO CHANGES against FigureS18_Kagan_extSK.m, and nothing else:
%
%  1. the loose SKHASH run is read instead of the strict one, matching
%     Figure04_S16 / 06 / 07 / 08_extSK_Loose_QC.m;
%
%  2. the ray-coverage screen
%
%         max_azimgap <= 240 deg   AND   max_takeoff <= 60 deg
%
%     is applied to the WHOLE paired set, immediately after the quality-A
%     join, so that panels (a) and (b) obey it too. In the earlier script the
%     same two cuts existed but were applied only to eventHASH2, i.e. only to
%     the six regional histograms (c)-(h); the headline histogram and the map
%     were unscreened. The regional block therefore no longer repeats them.
%
% The screen reads the 1-D max_azimgap/max_takeoff, which is what the earlier
% script did as well (eventHASH2 descends from ev1) and is the same reference
% used by the Figure 4/6/7/8 QC scripts. event3D has these fields for only
% 5,152 of 9,051 rows, so screening on 3-D values would delete the 2015 core.
%
% PAIRING IS EXACT AND VERIFIED, as before: `id` is unique within each model
% and the id join is cross-checked on composite time and epicentre below.
%
% avmech is stored in mixed classes in this file (int16 / uint8 / uint16 /
% double), so double_numeric_fields is called before anything reaches kagan().
%
% QUALITY AND FAULT-TYPE SELECTION. Quality A OR B in both models, and fault
% type U is KEPT. FigureS18_Kagan_extSK.m used quality A in both and dropped U
% from the regional panels, which meant panel (a) and panels (c)-(h) described
% different populations. Both changes are deliberate and make the eight panels
% one consistent set.
%
% BINNING. Every histogram, panel (a) and the six regional panels alike, uses
% the SAME 5 deg edges (0:5:120). The earlier script binned (a) on those edges
% but gave each regional panel `histogram(...,10)`, i.e. ten bins spanning that
% panel's own data range -- so panel (c), whose Kagan angles only reach ~36 deg,
% had bins about a third the width of panel (e)'s and the six panels could not
% be compared with each other by eye.
%
% Output: 03-output-graphics/FigureS18_Kagan_extSK_Loose_QC.png

close all;
set(0, 'DefaultFigureVisible', 'off');   % a visible figure blocks in -batch


root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);
addpath([fm4root '/external/FM_ML/07-files']);

lonLim = [-130.03 -129.97];
latLim = [45.92 45.97];

%% ---- Load both models and pair on id (exact, cross-checked) ----
S = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat'), ...
         'event1D', 'event3D');
ev1 = double_numeric_fields(S.event1D);
ev3 = double_numeric_fields(S.event3D);
clear S;

ev1([ev1.lat] > 45.97) = [];
ev3([ev3.lat] > 45.97) = [];

[tf, loc] = ismember([ev1.id], [ev3.id]);
event  = ev1(tf);              % 1-D, carries the Kagan angle
event3 = ev3(loc(tf));         % 3-D counterpart, same cluster id
fprintf('paired on id: %d composites (of %d 1-D, %d 3-D)\n', ...
    numel(event), numel(ev1), numel(ev3));

% The id is only a label, so confirm the pairs really are the same clusters
% before trusting any of the angles below.
dt  = abs([event.time]  - [event3.time]);
dxy = hypot([event.lat] - [event3.lat], [event.lon] - [event3.lon]);
fprintf('  cross-check: max |dt| %.2e d, max |d(lat,lon)| %.2e deg\n', ...
    max(dt), max(dxy));
assert(all(dt <= 1/86400) && all(dxy <= 1e-5), ...
    'id-matched composites disagree on time or location; the join is wrong');

% keep only pairs that are quality A or B in BOTH models
isAB = ismember([event.mechqual], ['A' 'B']) & ismember([event3.mechqual], ['A' 'B']);
event  = event(isAB);
event3 = event3(isAB);
fprintf('  quality A or B in both models: %d composites\n', numel(event));

%% ---- NEW: ray-coverage screen, applied to the WHOLE set ----
% max_azimgap <= 240 and max_takeoff <= 60, on the 1-D values. In
% FigureS18_Kagan_extSK.m these two cuts were applied only to the regional
% subset, so panels (a) and (b) showed an unscreened population. Here they
% are applied here, before anything is plotted, so all eight panels describe
% the same composites.
MAX_AZGAP  = Inf;   % already applied in the regrouped catalogue
MAX_TKOGAP = Inf;  % already applied in the regrouped catalogue
azm = [event.max_azimgap];
tko = [event.max_takeoff];
bad = (azm > MAX_AZGAP) | (tko > MAX_TKOGAP);
fprintf('  gap screen: %d fail azimgap > %d, %d fail takeoff > %d, %d fail either\n', ...
    sum(azm > MAX_AZGAP), MAX_AZGAP, sum(tko > MAX_TKOGAP), MAX_TKOGAP, sum(bad));
event  = event(~bad);
event3 = event3(~bad);
fprintf('  %d composites remain after the gap screen\n', numel(event));

%% ---- Kagan angle for every pair ----
for i = 1:numel(event)
    event(i).kg = kagan(reshape(event(i).avmech, 1, 3), ...
                        reshape(event3(i).avmech, 1, 3));
end
data_real = real([event.kg]);
fprintf('  Kagan angle: median %.1f deg, mean %.1f deg\n', ...
    median(data_real), mean(data_real));

edges = linspace(0, 120, 25);

%% ---- Digitized random-pair curve (unchanged, pixel calibration as published)
load(fullfile(root, '02-data', 'Kagan_digitized_data_xypixs.mat'));

x_min_pixel = 232;  x_max_pixel = 1474;
y_min_pixel = 394;  y_max_pixel = 1010;

x_actual = (x_pixels - x_min_pixel) / (x_max_pixel - x_min_pixel) * 120;
y_actual = (y_max_pixel - y_pixels) / (y_max_pixel - y_min_pixel) * 0.022;

%% ---- Regional subset ----
% The regional panels now use exactly the same set as panel (a): quality A/B in
% both models, fault type U included, gap-screened. Only the geometry cuts
% below distinguish them. The max_azimgap/max_takeoff cuts that used to live
% here moved up to the whole-set screen; the fault-type cut that used to live
% here has been dropped.
eventHASH2 = event;
fprintf('  regional panels use %d composites\n', numel(eventHASH2));

regions = struct( ...
    'West', struct('Lat', [45.934, 45.95], 'Lon', [-130.027, -130.009]), ...
    'East', struct('Lat', [45.93,  45.97], 'Lon', [-130.00,  -129.975]), ...
    'ID',   struct('Lat', [45.90,  45.93], 'Lon', [-130.00,  -129.97]));

lat_split      = 45.9443;
depth_split    = 0.8;
east_lon_split = -129.992;

subRegions   = {'West North','West South','East Shallow', ...
                'East Deep North','East Deep South','ID'};
subRegionstt = {'Northwest','Southwest','Shallow East', ...
                'Deep Northeast','Deep Southeast','ID'};

%% ===========================================
% FIGURE
%% ===========================================
figure('Position', [200 100 837 932], 'Color', 'w', ...
    'InvertHardcopy', 'off', 'Visible', 'off');

%% ---------- (a) Kagan histogram ----------
subplot('Position', [0.14 0.68 0.30 0.26]);
histogram(data_real, edges, 'FaceColor', 'b', 'FaceAlpha', 0.5, 'EdgeColor', 'k');
hold on;
% (a) only: median (dot-dash) and mean (dashed), both labelled vertically.
% Median label on the left of its line, mean label on the right, so the two
% texts never overlap.
medA = median(data_real, 'omitnan');  meanA = mean(data_real, 'omitnan');
xline(medA, '-.', sprintf('Median = %.0f°', medA), 'LineWidth', 2, 'Color', 'r', ...
    'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'top', 'FontSize', 11);
xline(meanA, '--', sprintf('Mean = %.0f°', meanA), 'LineWidth', 2, 'Color', 'r', ...
    'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'top', 'FontSize', 11);
% Headroom. The Kagan distribution peaks in the leftmost bin, which is exactly
% where the panel letter goes, and MATLAB's automatic limit stops at the bar
% top -- so "(a)" at 0.95 of the axis landed on that bar.
yl = ylim;  ylim([0 yl(2)*1.18]);
hold on;
xlabel('Kagan Angle (°)'); ylabel('Count');
xlim([0 120]);
grid on; set(gca, 'FontSize', 11);
text(0.02, 0.95, '(a)', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 14);

% The dashed random-pair probability-density curve and its right-hand axis were
% removed at the user's request, 2026-09-01. x_actual / y_actual are still
% computed above and are simply not plotted, so restoring the curve is a matter
% of putting these four lines back.

%% ---------- (b) Map of Kagan angle ----------
subplot('Position', [0.54 0.68 0.38 0.26]);
ax = gca;
pbaspect(ax, [diff(lonLim)*cosd(mean(latLim)) diff(latLim) 1]);
hold on;

axial_calderaRim;
plot(calderaRim(:,1), calderaRim(:,2), 'k', 'LineWidth', 2);

scatter3([event.lon], [event.lat], [event.depth], 6, data_real, 'filled');
set(gca, 'ZDir', 'reverse');

colormap(jet);
cb = colorbar; ylabel(cb, 'Kagan (°)');
xlabel('Longitude'); ylabel('Latitude'); zlabel('Depth');
set(gca, 'YAxisLocation', 'right');
grid on; box on;
xlim(lonLim); ylim(latLim);
set(gca, 'FontSize', 11);
text(0.02, 0.95, '(b)', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 14);

%% ---------- (c-h) six regional histograms ----------
subplot_positions = { ...
    [0.08 0.37 0.25 0.20], [0.39 0.37 0.25 0.20], [0.70 0.37 0.25 0.20], ...
    [0.08 0.06 0.25 0.20], [0.39 0.06 0.25 0.20], [0.70 0.06 0.25 0.20]};

for s = 1:length(subRegions)
    subReg   = subRegions{s};
    subRegtt = subRegionstt{s};

    switch subReg
        case 'West North'
            R = regions.West;
            ind = inBox(eventHASH2, R) & [eventHASH2.lat] >= lat_split;
        case 'West South'
            R = regions.West;
            ind = inBox(eventHASH2, R) & [eventHASH2.lat] <  lat_split;
        case 'East Shallow'
            R = regions.East;
            ind = inBox(eventHASH2, R) & [eventHASH2.depth] < depth_split & ...
                  [eventHASH2.lon] < -129.985 & ...
                  [eventHASH2.lat] < 45.955 & [eventHASH2.lat] > 45.94;
        case 'East Deep North'
            R = regions.East;
            ind = inBox(eventHASH2, R) & [eventHASH2.depth] >= depth_split & ...
                  [eventHASH2.lon] < east_lon_split & [eventHASH2.lat] > 45.95;
        case 'East Deep South'
            R = regions.East;
            ind = inBox(eventHASH2, R) & [eventHASH2.depth] >= depth_split & ...
                  [eventHASH2.lon] >= east_lon_split;
        case 'ID'
            R = regions.ID;
            ind = inBox(eventHASH2, R);
    end

    subData = real([eventHASH2(ind).kg]);

    subplot('Position', subplot_positions{s});

    if isempty(subData)
        text(0.5, 0.5, [subReg ' (No Data)'], 'HorizontalAlignment', 'center');
        axis off; continue;
    end

    % Same 5 deg edges as panel (a), so all eight histograms are comparable.
    histogram(subData, edges, 'FaceColor', 'b', 'EdgeColor', 'k');
    hold on;  xline(median(subData, 'omitnan'), '-.', 'LineWidth', 2, 'Color', 'r');   % median (as in the title)
    fprintf('  %-15s mean %.1f  median %.1f\n', subRegtt, mean(subData,'omitnan'), median(subData,'omitnan'));
    % Same headroom as panel (a): Southwest (d) and Deep Southeast (g) both
    % peak in the leftmost bin, under the panel letter. Applied to all six so
    % the regional panels keep a consistent look.
    yl = ylim;  ylim([0 yl(2)*1.18]);
    title(sprintf('%s, Median: %.1f°', subRegtt, median(subData, 'omitnan')));
    xlabel('Kagan (°)'); ylabel('Count');
    grid on; box on;
    set(gca, 'FontSize', 10);
    xlim([0 120]);

    text(0.02, 0.95, ['(' char('b'+s) ')'], 'Units', 'normalized', ...
        'FontWeight', 'bold', 'FontSize', 12);

    fprintf('  %-16s n = %4d, median %.1f deg\n', subRegtt, numel(subData), ...
        median(subData, 'omitnan'));
end

%% Export
outFile = fullfile(root, '03-output-graphics', 'FigureS18_Kagan_extSK_Loose_QC_regroup.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ------------------------------------------------------------------ helper
function m = inBox(ev, R)
%INBOX  Events inside a region's lat/lon box.
m = [ev.lat] >= R.Lat(1) & [ev.lat] <= R.Lat(2) & ...
    [ev.lon] >= R.Lon(1) & [ev.lon] <= R.Lon(2);
end
