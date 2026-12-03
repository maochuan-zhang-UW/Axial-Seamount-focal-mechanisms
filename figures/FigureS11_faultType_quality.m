%% Figure S14, extended to 2026 -- fault type and FM quality, 1-D vs 3-D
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
% Same 2x2 layout and styling as FigureS14_faultType_quality_1D_3D.m:
%   (a) 1-D fault type   (c) 3-D fault type
%   (b) 1-D FM quality   (d) 3-D FM quality
%
% Inputs change from the single file Event1D_3D_Final_polish.mat (event1D and
% event3D, 3,873 composites each, already paired row for row) to the two merged
% composite products, which are NOT paired:
%
%   1-D   G_HASH_Merge_final.mat      event1, 7,731 composites
%   3-D   G_HASH_Merge_3D_final.mat   event1, 7,491 composites
%
% MATCHING. The figure compares one velocity model against the other, so only
% composites present in BOTH files may be counted -- otherwise the two columns
% describe different populations and the comparison is meaningless.
%
% The join key is the composite time. `id` cannot be used: it repeats between
% the carried-over and new-run halves (7,731 rows carry only 4,601 distinct
% ids), and joining on it pairs unrelated clusters -- median time offset 100
% days, fault type agreeing at 36%, which is chance. Matching on time pairs
% clusters whose lat/lon/depth agree exactly for the carried-over half and
% differ only by the 3-D relocation for the rest.
%
% A 1-second tolerance is used rather than exact equality: the two files store
% the same instants with different floating-point representations, so an exact
% test finds only 3,931 of the 6,505 real matches.
%
% Result: 6,505 composites in common, out of 7,731 (1-D) and 7,470 (3-D) after
% the published script's lat <= 45.97 cut. Composites without a counterpart in
% the other model are dropped.
%
% Output: 03-output-graphics/FigureS14_faultType_quality_1D_3D_extSK_Loose_QC.png

clc; clear; close all;

root = [fm4root ''];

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

faultTypes1 = {ev1.faultType};   mechQual1 = {ev1.mechqual};
faultTypes3 = {ev3.faultType};   mechQual3 = {ev3.mechqual};

%% Figure setup
letters = {'(a)', '(b)', '(c)', '(d)'};
figure('Visible', 'off');
set(gcf, 'Position', [744, 309, 760, 700], 'Color', 'white', ...
    'InvertHardcopy', 'off');

% Bars keep MATLAB's default histogram FaceAlpha (0.6) so the colour matches
% Figure S13; the published S14 script forced FaceAlpha = 1, which reads as a
% noticeably more saturated blue.

% Common limits so the 1-D and 3-D panels can be read against each other
faultLim = 4300;   % headroom so the panel letter clears the tallest %% label
qualLim  = 4300;

%% ----------------------- (a) 1-D Fault Type -----------------------
subplot(2,2,1);
h1 = histogram(categorical(faultTypes1), 'FaceColor', 'b', 'EdgeColor', 'k', ...
    'BarWidth', 1);
ylim([0 faultLim]);
xlabel('Fault Type'); ylabel('Count');
title('1-D: Fault Type Counts');
grid on; set(gca, 'FontSize', 12);
label_panel(h1, letters{1});

%% ----------------------- (b) 1-D FM Quality -----------------------
subplot(2,2,3);
hMech1 = histogram(categorical(mechQual1), 'FaceColor', 'b', 'EdgeColor', 'k', ...
    'BarWidth', 1);
ylim([0 qualLim]);
xlabel('FM Quality'); ylabel('Count');
title('1-D: FM Quality');
grid on; set(gca, 'FontSize', 12);
label_panel(hMech1, letters{2});

%% ----------------------- (c) 3-D Fault Type -----------------------
subplot(2,2,2);
h3 = histogram(categorical(faultTypes3), 'FaceColor', 'b', 'EdgeColor', 'k', ...
    'BarWidth', 1);
ylim([0 faultLim]);
xlabel('Fault Type'); ylabel('Count');
title('3-D: Fault Type Counts');
grid on; set(gca, 'FontSize', 12);
label_panel(h3, letters{3});

%% ----------------------- (d) 3-D FM Quality -----------------------
subplot(2,2,4);
hMech3 = histogram(categorical(mechQual3), 'FaceColor', 'b', 'EdgeColor', 'k', ...
    'BarWidth', 1);
ylim([0 qualLim]);
xlabel('FM Quality'); ylabel('Count');
title('3-D: FM Quality');
grid on; set(gca, 'FontSize', 12);
label_panel(hMech3, letters{4});

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS14_faultType_quality_1D_3D_extSK_Loose_QC_regroup.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ------------------------------------------------------------------ helper
function label_panel(h, letter)
%LABEL_PANEL  Percentage labels above each bar plus the panel letter.
nCats = numel(h.Values);
xlims = [0.5, nCats + 0.5];
tot   = sum(h.Values);

% Letter pushed up against the axis top (was 0.04 below it). In panel (b) the
% quality-A bar is both the tallest and the leftmost, so at 0.04 the letter's
% white background box clipped the "55.4%" label sitting just above that bar.
text(xlims(1) + 0.02*range(xlims), max(ylim) - 0.01*range(ylim), letter, ...
    'FontWeight', 'bold', 'FontSize', 14, 'VerticalAlignment', 'top', ...
    'BackgroundColor', 'w', 'Margin', 0.5);

for k = 1:nCats
    if h.Values(k) > 0
        text(k, h.Values(k), sprintf('%.1f%%', 100*h.Values(k)/tot), ...
            'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', ...
            'FontSize', 10, 'Color', 'k');
    end
end
end
