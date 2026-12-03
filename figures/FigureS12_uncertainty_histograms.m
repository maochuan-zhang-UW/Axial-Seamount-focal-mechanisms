%% Figure S15, extended to 2026 -- mechanism uncertainty histograms, 1-D vs 3-D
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
% Same 3x2 layout as FigureS15_uncertainty_histograms_1D_3D.m, 1-D on the left
% and 3-D on the right:
%
%   row 1  nodal plane uncertainty, 5 deg bins, A/B/C/D thresholds at 25/35/45
%   row 2  mechanism probability, 0.05 bins, thresholds at 0.8/0.6/0.5
%   row 3  polarity misfit split by mechanism quality, four shades of blue
%
% Panel letters follow the published script's column-major order: (a)(b)(c)
% down the left column, (d)(e)(f) down the right.
%
% Inputs change from Event1D_3D_Final_polish.mat (event1D / event3D, 3,873
% composites each, paired row for row) to the two merged composite products:
%
%   1-D   G_HASH_Merge_final.mat      event1, 7,731 composites
%   3-D   G_HASH_Merge_3D_final.mat   event1, 7,491 composites
%
% MATCHING. As in FigureS14_..._ext2026.m, only composites present in BOTH
% files are kept, so the two columns describe the same population. The join key
% is the composite time with a 1-second tolerance -- `id` is not unique across
% the two runs and pairs unrelated clusters. That leaves 6,505 composites.
%
% Annotation positions are computed from the axis limits rather than hardcoded.
% The published script places its A/B/C/D and "80%" labels at fixed y values
% (930, 700, 1400, 1000, 1500) tuned to 3,873 composites; with 1.7 times the
% data those land inside or below the bars.
%
% Output: 03-output-graphics/FigureS15_uncertainty_histograms_1D_3D_extSK_Loose_QC.png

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

event1D = ev1;
event3D = ev3;

%% Figure Setup
figure('Visible', 'off');
set(gcf, 'Position', [50 50 889 661], 'InvertHardcopy', 'off', 'Color', 'white');
fontSize = 10;

% Dark -> light blue, darkest = MATLAB 'b' (D darkest, A lightest)
colors = [0.00 0.00 1.00;    % D
          0.30 0.45 1.00;    % C
          0.55 0.70 1.00;    % B
          0.80 0.88 1.00];   % A

%% Row 1: nodal plane uncertainty
plot_uncert(subplot(3,2,1), [event1D.avfnorm_uncert], ...
    'Nodal Plane Uncertainty (1-D)', '(a)', fontSize, ismember({event1D.mechqual}, {'A','B'}));
plot_uncert(subplot(3,2,2), [event3D.avfnorm_uncert], ...
    'Nodal Plane Uncertainty (3-D)', '(d)', fontSize, ismember({event3D.mechqual}, {'A','B'}));

%% Row 2: mechanism probability
plot_mechprob(subplot(3,2,3), [event1D.mechprob] / 100, ...
    'Mechanism Probability (1-D)', '(b)', fontSize, ismember({event1D.mechqual}, {'A','B'}));
plot_mechprob(subplot(3,2,4), [event3D.mechprob] / 100, ...
    'Mechanism Probability (3-D)', '(e)', fontSize, ismember({event3D.mechqual}, {'A','B'}));

%% Row 3: polarity misfit by mechanism quality
ymax3 = max(polmisfit_peak(event1D), polmisfit_peak(event3D));
ymax3 = ceil(ymax3 * 1.18 / 100) * 100;

plot_polmisfit(subplot(3,2,5), event1D, colors, ...
    'Polarity Misfit by Mechanism Quality (1-D)', '(c)', fontSize, ymax3);
plot_polmisfit(subplot(3,2,6), event3D, colors, ...
    'Polarity Misfit by Mechanism Quality (3-D)', '(f)', fontSize, ymax3);

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS15_uncertainty_histograms_1D_3D_extSK_Loose_QC_regroup.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ----------------------------------------------------------------- helpers
function plot_uncert(ax, vals, ttl, letter, fs, isAB)
%PLOT_UNCERT  Nodal-plane-uncertainty histogram with the A/B/C/D thresholds.
axes(ax); %#ok<LAXES>
h = histogram(vals, 'FaceColor', 'b', 'BinWidth', 5);
hold on;
for xv = [25 35 45]
    xline(xv, 'k', 'LineWidth', 2);
end
xlim([0 70]);

% Headroom. MATLAB's automatic limit stops just above the tallest bar, so the
% A/B/C/D letters at 0.95*yTop landed inside the peak bin and "A" was unreadable.
yl = ylim;  yTop = yl(2) * 1.18;
ylim([0 yTop]);

% grade letters sit between the thresholds
for k = 1:4
    xPos = [15 30 40 55];
    lab  = {'A', 'B', 'C', 'D'};
    text(xPos(k), yTop*0.95, lab{k}, 'FontSize', fs, 'HorizontalAlignment', 'left');
end

cdf_data    = cumsum(h.Values) / sum(h.Values);
bin_centers = h.BinEdges(1:end-1) + h.BinWidth/2;
x_80        = bin_centers(find(cdf_data >= 0.8, 1));
xline(x_80, '--', 'LineWidth', 2, 'Color', 'k');
% Label sits to the LEFT of the dashed line, right-aligned so it ends just
% before it. At +1.5 and left-aligned it ran across the solid 35 deg B/C
% threshold; the gap between the dashed line and the solid 25 deg line is the
% only clear space here.
% ...and raised from 0.72 to 0.82: to the left of the dashed line the 25-30 deg
% bar is ~1240 counts tall, so at 0.72 the text sat on top of it. 0.82 clears
% the bar and still stays below the grade letters at 0.95.
text(x_80 - 0.8, yTop*0.82, '80%', 'FontSize', fs, 'HorizontalAlignment', 'right');
% Mean over the quality A and B mechanisms only (the ones used in the paper)
mAB = mean(vals(isAB), 'omitnan');
fprintf('  %s mean nodal-plane uncertainty, A+B only: %.1f deg (n = %d)\n', letter, mAB, sum(isAB));
xline(mAB, '-.', 'LineWidth', 2, 'Color', 'r');

xlabel('Nodal Plane Uncertainty (degree)', 'FontSize', fs);
ylabel('Counts', 'FontSize', fs);
title(ttl, 'FontSize', fs);
grid on; set(gca, 'FontSize', fs);
corner_label(letter);
end

function plot_mechprob(ax, vals, ttl, letter, fs, isAB)
%PLOT_MECHPROB  Mechanism-probability histogram with the A/B/C/D thresholds.
axes(ax); %#ok<LAXES>
h = histogram(vals, 'FaceColor', 'b', 'BinWidth', 0.05);
hold on;
for xv = [0.8 0.6 0.5]
    xline(xv, 'k', 'LineWidth', 2);
end
xlim([0.2 1]);
yl = ylim;  yTop = yl(2);

xPos = [0.9 0.7 0.55 0.4];
lab  = {'A', 'B', 'C', 'D'};
for k = 1:4
    text(xPos(k), yTop*0.95, lab{k}, 'FontSize', fs, 'HorizontalAlignment', 'left');
end

% 80% of the distribution lies above this probability, so accumulate downward
cdf_data    = cumsum(h.Values(end:-1:1)) / sum(h.Values);
bin_centers = h.BinEdges(end-1:-1:1) - h.BinWidth/2;
x_80        = bin_centers(find(cdf_data >= 0.8, 1));
xline(x_80, '--', 'LineWidth', 2, 'Color', 'k');
% Label sits immediately to the RIGHT of the dashed line (was -0.13, which put
% it well to the left and read as belonging to the solid C/B threshold instead).
text(x_80 + 0.012, yTop*0.72, '80%', 'FontSize', fs, 'HorizontalAlignment', 'left');
% Mean over the quality A and B mechanisms only
mAB = mean(vals(isAB), 'omitnan');
fprintf('  %s mean mechanism probability, A+B only: %.2f (n = %d)\n', letter, mAB, sum(isAB));
xline(mAB, '-.', 'LineWidth', 2, 'Color', 'r');

xlabel('Mechanism Probability', 'FontSize', fs);
ylabel('Counts', 'FontSize', fs);
title(ttl, 'FontSize', fs);
grid on; set(gca, 'FontSize', fs);
corner_label(letter);
end

function pk = polmisfit_peak(ev)
%POLMISFIT_PEAK  Tallest single-quality bar, used to set a shared y limit.
edges = 0 : 0.05 : 1;
pk = 0;
for g = {'A', 'B', 'C', 'D'}
    v = [ev(strcmp({ev.mechqual}, g{1})).polmisfit] / 100;
    if ~isempty(v)
        pk = max(pk, max(histcounts(v, edges)));
    end
end
end

function plot_polmisfit(ax, ev, colors, ttl, letter, fs, ymax)
%PLOT_POLMISFIT  Polarity misfit split by mechanism quality, A lightest.
axes(ax); %#ok<LAXES>
grades = {'A', 'B', 'C', 'D'};
cIdx   = [4 3 2 1];            % A lightest -> D darkest

vals = cell(1,4);
for k = 1:4
    vals{k} = [ev(strcmp({ev.mechqual}, grades{k})).polmisfit] / 100;
end
all_polmisfit = [vals{:}];
bin_edges = floor(min(all_polmisfit)/0.05)*0.05 : 0.05 : ceil(max(all_polmisfit)/0.05)*0.05;

for k = 1:4
    histogram(vals{k}, 'FaceColor', colors(cIdx(k),:), 'BinEdges', bin_edges);
    if k == 1, hold on; end
end

mean_val = mean(all_polmisfit);
xline(mean_val, '-.', ['Mean = ' num2str(mean_val, '%.2f')], 'LineWidth', 2, ...
    'Color', 'r', 'LabelHorizontalAlignment', 'left');

legend(grades, 'FontSize', fs);
xlabel('Polarity Misfit', 'FontSize', fs);
ylabel('Counts', 'FontSize', fs);
title(ttl, 'FontSize', fs);
grid on;
xlim([0 0.5]);
ylim([0 ymax]);
set(gca, 'FontSize', fs);
corner_label(letter);
end

function corner_label(letter)
%CORNER_LABEL  Bold panel letter in the top-left corner on a white patch.
xlims = xlim; ylims = ylim;
text(min(xlims) + 0.02*range(xlims), max(ylims) - 0.06*range(ylims), letter, ...
    'FontWeight', 'bold', 'FontSize', 14, 'BackgroundColor', 'w', 'Margin', 1);
end
