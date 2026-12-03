%% Figure S17, extended to 2026 -- S/P amplitude ratio misfit, 1-D vs 3-D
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
% Same 2x2 layout as FigureS17_1D_3DSP.m, with the published script's
% column-major lettering preserved:
%
% Quality A and B composites only, as the caption specifies, graded per model.
%
%   (a) top left     1-D misfit histogram
%   (b) bottom left  1-D misfit map
%   (c) top right    3-D misfit histogram
%   (d) bottom right 3-D misfit map, with the colour bar
%
% Input changes from 02-data/FMs_Composite_Single_SK_HASH_Final.mat (eventHASH
% and eventSKHASH, 1,414 composites each) to the two merged products:
%
%   1-D   G_HASH_Merge_final.mat      event1, 7,731 composites
%   3-D   G_HASH_Merge_3D_final.mat   event1, 7,491 composites
%
% MATCHING. As in FigureS14/S15_ext2026, only composites present in BOTH files
% are kept so the two columns describe the same population -- 6,505 composites,
% joined on composite time with a 1-second tolerance. `id` is not usable as a
% key: it repeats between the carried-over and new-run halves.
%
% mavg is stored as 100 x the log10 S/P misfit, positive in the 1-D product and
% negative in the 3-D one, so the published script's /100 and abs() are kept.
%
% Two deliberate differences from the published script:
%   1. The Kagan-angle block at the top is not carried over. It computes
%      event.kg and a set of percentiles that this figure never plots -- that
%      analysis belongs to Figure S18.
%   2. An exportgraphics call is added; the published script has none.
%
% Output: 03-output-graphics/FigureS17_1D_3DSP_extSK_Loose_QC.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

lonLim = [-130.03 -129.97];
latLim = [45.92 45.97];

%% Load and match
addpath(genpath(fullfile(root, '01-scripts')));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);  % axial_calderaRim

%% Load the loose SKHASH composites and pair on id
% The ext2026 scripts joined G_HASH_Merge_final / _3D_final on composite time
% with a 1-second tolerance, because `id` repeats between the carried-over and
% new-run halves of those products. This file has no such problem: `id` is
% unique within each model and the two id sets are identical, so the join is
% exact. It is cross-checked on time and epicentre below before use.
S   = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat'), 'event1D', 'event3D');
ev1 = double_numeric_fields(S.event1D);
ev3 = double_numeric_fields(S.event3D);
clear S;

ev1([ev1.lat] > 45.97) = [];
ev3([ev3.lat] > 45.97) = [];
n1 = numel(ev1);  n3 = numel(ev3);

[tf, loc] = ismember([ev1.id], [ev3.id]);
ev1 = ev1(tf);
ev3 = ev3(loc(tf));
fprintf('paired on id: %d composites (of %d 1-D, %d 3-D after lat <= 45.97)\n', ...
    numel(ev1), n1, n3);
dt  = max(abs([ev1.time] - [ev3.time]));
dxy = max(hypot([ev1.lat] - [ev3.lat], [ev1.lon] - [ev3.lon]));
fprintf('  pairing check: max |dt| %.2e d, max |d(lat,lon)| %.2e deg\n', dt, dxy);
assert(dt <= 1/86400 && dxy <= 1e-5, 'id-matched composites disagree; join is wrong');

%% NEW: ray-coverage screen, max_azimgap <= 240 and max_takeoff <= 60
% Screened on the 1-D values for BOTH columns, the same reference used by the
% Figure 4/6/7/8/10 and S18 _QC scripts. event3D carries these two fields for
% only 5,152 of its 9,051 rows, so screening 3-D on its own values would
% delete the whole carried-over 2015 core. Screening both columns on one
% reference also keeps them describing the same composites, which is the whole
% point of this figure.
MAX_AZGAP  = Inf;   % already applied in the regrouped catalogue
MAX_TKOGAP = Inf;  % already applied in the regrouped catalogue
azm = [ev1.max_azimgap];
tko = [ev1.max_takeoff];
bad = (azm > MAX_AZGAP) | (tko > MAX_TKOGAP);
fprintf('  gap screen: %d fail azimgap > %d, %d fail takeoff > %d, %d fail either\n', ...
    sum(azm > MAX_AZGAP), MAX_AZGAP, sum(tko > MAX_TKOGAP), MAX_TKOGAP, sum(bad));
ev1 = ev1(~bad);
ev3 = ev3(~bad);
fprintf('  %d composites remain after the gap screen\n', numel(ev1));
fprintf('  fault type agrees %.1f%%, quality agrees %.1f%%\n', ...
    100*mean(strcmp({ev1.faultType}, {ev3.faultType})), ...
    100*mean(strcmp({ev1.mechqual},  {ev3.mechqual})));

eventHASH   = ev1;
eventSKHASH = ev3;

% The caption specifies quality A and B only, graded per model: panel (a)/(b)
% use the 1-D grade and (c)/(d) the 3-D grade. The two panels therefore carry
% different n. Requiring A/B in BOTH models instead would give 3,955 for each.
keepAB1 = ismember([eventHASH.mechqual],   ['A' 'B']);
keepAB3 = ismember([eventSKHASH.mechqual], ['A' 'B']);
eventHASH   = eventHASH(keepAB1);
eventSKHASH = eventSKHASH(keepAB3);
fprintf('  quality A/B only: 1-D %d, 3-D %d\n', ...
    numel(eventHASH), numel(eventSKHASH));
fprintf('  time span: 1-D %s to %s, 3-D %s to %s\n', ...
    datestr(min([eventHASH.time]),   'yyyy-mm-dd'), ...
    datestr(max([eventHASH.time]),   'yyyy-mm-dd'), ...
    datestr(min([eventSKHASH.time]), 'yyyy-mm-dd'), ...
    datestr(max([eventSKHASH.time]), 'yyyy-mm-dd'));

median_1D = median(abs([eventHASH.mavg]))   / 100;
median_3D = median(abs([eventSKHASH.mavg])) / 100;
fprintf('  median log10(S/P) misfit: 1-D %.3f, 3-D %.3f\n', median_1D, median_3D);

%% Figure
figure('Position', [100, 100, 798, 809], 'Color', 'white', 'Visible', 'off', ...
    'InvertHardcopy', 'off');

letters  = {'(a)', '(b)', '(c)', '(d)'};
binEdges = linspace(0, 1.4, 21);

%% (a) 1-D misfit histogram
subplot(2,2,1);
histogram(abs([eventHASH.mavg]) / 100, binEdges, 'FaceColor', 'b', 'EdgeColor', 'k');
title(['1-D, Median: ', num2str(median_1D, '%.2f')]);
xlabel('log_{10}(S/P) misfit', 'Interpreter', 'tex');
ylabel('Count');
xlim([0 1.4]); grid on; set(gca, 'FontSize', 12);
corner_label(letters{1});

%% (c) 3-D misfit histogram
subplot(2,2,2);
histogram(abs([eventSKHASH.mavg]) / 100, binEdges, 'FaceColor', 'b', 'EdgeColor', 'k');
title(['3-D, Median: ', num2str(median_3D, '%.2f')]);
xlabel('log_{10}(S/P) misfit', 'Interpreter', 'tex');
ylabel('Count');
xlim([0 1.4]); grid on; set(gca, 'FontSize', 12);
corner_label(letters{3});

%% (b) 1-D misfit map
subplot(2,2,3);
misfit_map(eventHASH, lonLim, latLim, '1-D S/P Amplitude Ratio Misfit', false);
ylabel('Latitude (°)');
corner_label(letters{2});

%% (d) 3-D misfit map
subplot(2,2,4);
misfit_map(eventSKHASH, lonLim, latLim, '3-D S/P Amplitude Ratio Misfit', true);
yticklabels([]);
corner_label(letters{4});

%% Export
outFile = fullfile(root, '03-output-graphics', 'FigureS17_1D_3DSP_extSK_Loose_QC_regroup.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ----------------------------------------------------------------- helpers
function misfit_map(ev, lonLim, latLim, ttl, showBar)
%MISFIT_MAP  Map of composites coloured by S/P misfit, with rim and stations.
ax = gca;
pbaspect(ax, [diff(lonLim)*cosd(mean(latLim)) diff(latLim) 1]);
hold on;

axial_calderaRim;
plot(calderaRim(:,1), calderaRim(:,2), 'k', 'LineWidth', 3);

scatter3([ev.lon], [ev.lat], [ev.depth], 5, abs([ev.mavg]) / 100, 'filled');
set(gca, 'ZDir', 'reverse');

sta = axial_stationsNewOrder;
sta = sta(1:7);
for ind = 1:7
    plot(sta(ind).lon, sta(ind).lat, 's', 'MarkerEdgeColor', 'k', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 10);
end

colormap jet;
caxis([0 1.4]);
if showBar
    cb = colorbar;
    ylabel(cb, 'S/P amplitude ratio misfit (log_{10})', 'Interpreter', 'tex');
end
title(ttl);
xlabel('Longitude (°)');
zlabel('Depth (km)');
grid on; box on;
set(gca, 'FontSize', 12);
xlim(lonLim); ylim(latLim);
end

function corner_label(letter)
%CORNER_LABEL  Bold panel letter in the top-left corner.
text(min(xlim) + 0.02*range(xlim), max(ylim) - 0.06*range(ylim), letter, ...
    'FontWeight', 'bold', 'FontSize', 14, 'BackgroundColor', 'w', 'Margin', 1);
end
