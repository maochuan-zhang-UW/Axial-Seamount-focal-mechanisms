%% Figure S13 with NO thresholds in the script -- earthquake group characteristics
%
% A companion to FigureS13_group_histograms_extSK_Loose_QC.m, which is left
% untouched. Same three histograms, same bin counts (20, 20, 10), same labels
% and panel letters.
%
% THE DIFFERENCE. That script has to impose
%
%     sigma_x < 0.3 km   and   sigma_log10SP < 0.2
%
% itself, because the merged / loose clustering did not enforce equations (5)
% and (6) of section 3.4: 1,097 of its 6,893 groups violate one or the other.
% Screening them out in the plotting code means the figure describes a
% population the catalogue does not contain.
%
% Here the catalogue already satisfies both criteria, so no threshold appears
% below. Every violating group was REGROUPED into the admissible subsets that
% retain the most of its earthquakes -- same focal mechanism on every part,
% since regrouping changes only which earthquakes are grouped, never the
% composite solution -- by S13_regroup_assignment.m and
% Build_QC_PoClu_S13_regroup.m.
%
% Input:  Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat (Po_Clu1D)
%           6,961 clusters, sigma_x max 0.2999 km,
%           sigma_log10SP max 0.2000, sizes 3-13.
% Output: 03-output-graphics/FigureS13_group_histograms_extSK_Loose_QC_split.png
%
% (5) and (6) are computed exactly as in the sibling script:
%   sigma_x       = sqrt( (1/N) sum_k |x_k - xbar|^2 ), local km grid
%   sigma_log10SP = sqrt( (1/M) sum_k sum_i (log10 SP_ik - mean_i)^2 ), over
%                   stations with a positive S/P value and >= 2 group members.

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);  % axial_calderaRim

stations = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
MIN_GROUP = 3;
MAX_GROUP = 99;      % HASH input rule: 3 <= n < 100

% NO sigma_x or sigma_log10SP threshold. The catalogue read below already
% satisfies equations (5) and (6) for every group; the values computed here are
% reported so that can be checked, not used to exclude anything.

%% Load the merged clustered catalogue
% The split catalogue: the gap-screened, min-size-3 QC events with every group
% that violated equation (5) or (6) replaced by parts that satisfy them.
fprintf('Loading Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat (Po_Clu1D) ...\n');
S = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat'), 'Po_Clu1D');
Po_Clu = S.Po_Clu1D;  clear S;
fprintf('  %d events, %d clusters, %s to %s\n', numel(Po_Clu), ...
    numel(unique([Po_Clu.Cluster])), ...
    datestr(min([Po_Clu.on]), 'yyyy-mm-dd'), ...
    datestr(max([Po_Clu.on]), 'yyyy-mm-dd'));

[xAll, yAll] = latlon2xy_no_rotate([Po_Clu.lat], [Po_Clu.lon]);
xAll = xAll(:); yAll = yAll(:);
zAll = [Po_Clu.depth]';
clAll = [Po_Clu.Cluster]';
onAll = [Po_Clu.on]';

% per-station S/P ratios into one matrix
nEv = numel(Po_Clu);
SP  = nan(nEv, numel(stations));
for j = 1:numel(stations)
    v = {Po_Clu.(['SP_' stations{j}])};
    for i = 1:nEv
        if ~isempty(v{i})
            SP(i, j) = v{i}(1);
        end
    end
end
clear Po_Clu v

% log10 only where a measurement exists
LSP = nan(size(SP));
pos = SP > 0;
LSP(pos) = log10(SP(pos));
fprintf('  %.1f%% of stored S/P values are <= 0 (no measurement)\n', ...
    100 * mean(~pos(:)));

%% Per-group quantities
uc = unique(clAll);
loc_values = nan(numel(uc), 1);
Spr_values = nan(numel(uc), 1);
a          = nan(numel(uc), 1);
tGroup     = nan(numel(uc), 1);

for k = 1:numel(uc)
    m = (clAll == uc(k));
    n = sum(m);
    if n < MIN_GROUP || n > MAX_GROUP
        continue
    end

    % (5) location standard deviation, km
    P  = [xAll(m), yAll(m), zAll(m)];
    dP = P - mean(P, 1);
    loc_values(k) = sqrt(mean(sum(dP.^2, 2)));

    % (6) S/P amplitude ratio standard deviation, log10 units
    dev = [];
    for j = 1:numel(stations)
        v = LSP(m, j);
        v = v(isfinite(v));
        if numel(v) >= 2
            dev = [dev; v - mean(v)];  %#ok<AGROW>
        end
    end
    if ~isempty(dev)
        Spr_values(k) = sqrt(mean(dev.^2));
    end

    a(k)      = n;
    tGroup(k) = mean(onAll(m));
end

keep = isfinite(a);
fprintf('  %d groups with %d-%d events, ALL of them plotted\n', ...
    sum(keep), MIN_GROUP, MAX_GROUP);
loc_values = loc_values(keep);
Spr_values = Spr_values(keep);
a          = a(keep);
tGroup     = tGroup(keep);

% Not a screen: a check that the catalogue really does satisfy (5) and (6).
assert(all(loc_values < 0.3), 'a group in the catalogue violates equation (5)');
assert(all(Spr_values < 0.2 | ~isfinite(Spr_values)), ...
    'a group in the catalogue violates equation (6)');

date_EXT = datenum(2022, 1, 1);
fprintf('  %d groups retained (to 2021: %d, 2022-2026: %d)\n', ...
    numel(a), sum(tGroup < date_EXT), sum(tGroup >= date_EXT));
fprintf('    sigma_x       mean %.4f km,  max %.4f km\n', ...
    mean(loc_values, 'omitnan'), max(loc_values));
fprintf('    sigma_log10SP mean %.4f,     max %.4f\n', ...
    mean(Spr_values, 'omitnan'), max(Spr_values));
fprintf('    group size    mean %.2f,     max %d\n', mean(a), max(a));

%% Figure
letters = {'(a)', '(b)', '(c)'};
figure('Position', [207 291 565 623], 'Color', 'white', ...
    'InvertHardcopy', 'off', 'Visible', 'off');

%% Subplot 1: location standard deviation
subplot(3,1,1);
histogram(loc_values, 20, 'FaceColor', 'b', 'EdgeColor', 'k');
hold on;
m_ = mean(loc_values, 'omitnan');
xline(m_, 'r--', 'LineWidth', 1.5);
hold off;
xlabel('Location standard deviation (km)');
ylabel('Group Count');
set(gca, 'FontSize', 10);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.08 * range(ylim), ...
    letters{1}, 'FontWeight', 'bold', 'FontSize', 12);

%% Subplot 2: S/P ratio standard deviation
subplot(3,1,2);
histogram(Spr_values, 20, 'FaceColor', 'b', 'EdgeColor', 'k');
hold on;
m_ = mean(Spr_values, 'omitnan');
xline(m_, 'r--', 'LineWidth', 1.5);
hold off;
xlabel('S/P amplitude ratio standard deviation (log_{10})');
ylabel('Group Count');
set(gca, 'FontSize', 10);
% raised clear of the tallest bar
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.03 * range(ylim), ...
    letters{2}, 'FontWeight', 'bold', 'FontSize', 12, ...
    'VerticalAlignment', 'top');

%% Subplot 3: Number of events per group
subplot(3,1,3);
% One bar per whole group size, centred on the integer (histogram(a,10) had
% bins 3-4, 4-5, ... and put sizes 12 AND 13 into the last bar)
hc = histogram(a, (min(a) - 0.5):1:(max(a) + 0.5), 'FaceColor', 'b', 'EdgeColor', 'k');
ylim([0, 1.18 * max(hc.Values)]);   % headroom so the (c) label clears the first bar
xticks(min(a):max(a));
xlim([min(a) - 0.5, max(a) + 0.5]);
hold on;
mA = mean(a);
xline(mA, 'r--', 'LineWidth', 1.5);
hold off;
xlabel('Number of events in each group');
ylabel('Group Count');
set(gca, 'FontSize', 10);
% shifted left, clear of the first bar, which reaches the top of the axes
text(min(xlim) + 0.002 * range(xlim), max(ylim) - 0.03 * range(ylim), ...
    letters{3}, 'FontWeight', 'bold', 'FontSize', 12, ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS13_group_histograms_extSK_Loose_QC_regroup.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
