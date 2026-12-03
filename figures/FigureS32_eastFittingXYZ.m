%% Figure S32, extended to 2026 -- east wall misfit vs x, y and depth
%
% Same three panels, same 0.1 km bins, same whisker/box/median styling, same
% left-axis limits and labels as FigureS32_eastFittingXYZ.m. Two changes,
% matching FigureS30_eastFaultFitting_ext2026.m:
%
%  1. The hypocentres come from E_Po_ALL_RT2026AGUV2.mat (2015-01-22 to
%     2026-03-27) rather than East_Felix_06_Dis.mat (28,400 events, to 2021).
%
%  2. The surface is NOT refitted. It is held at the published S30 caption
%     coefficients, so this figure keeps the published fault surface and only
%     adds events.
%
% SignedDis is recomputed rather than read from the file, by the same
% first-order perpendicular-distance formula validated in
% FigureS31_eastFittingAnalysis_ext2026.m (correlation 0.99970 against the
% stored values, median absolute difference 0.6 m).
%
% Output: 03-output-graphics/FigureS32_eastFittingXYZ_ext2026.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT = datenum(2022, 1, 1);   % reporting split only

% Published S30 surface, MATLAB poly33 order
p = [0.2272, -1.1350, -1.0560, -0.1485, -0.7921, -0.3668, ...
     -0.005934, -0.07406, -0.2207, -0.1184];

%% Load data
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
Po_Clu = Felix; clear Felix;

lat_min = 45.93; lat_max = 45.97;
lon_min = -130.00; lon_max = -129.975;

Po_Clu([Po_Clu.lat] < lat_min | [Po_Clu.lat] > lat_max) = [];
Po_Clu([Po_Clu.lon] < lon_min | [Po_Clu.lon] > lon_max | ...
       [Po_Clu.depth] > 2.5) = [];

Felix = Po_Clu; clear Po_Clu

lon = [Felix.lon];
lat = [Felix.lat];
on  = [Felix.on];
[x, y] = latlon2xy_no_rotate(lat, lon);
z = -[Felix.depth];

dataX = x(:); dataY = y(:); dataZ = z(:);
fprintf('  east-wall box: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    numel(dataX), sum(on < date_EXT), sum(on >= date_EXT));

signed_distances = signed_dist(p, dataX, dataY, dataZ)';
fprintf('  signed misfit: median %+.4f km, IQR %.4f km\n', ...
    median(signed_distances), iqr(signed_distances));

%% Figure 3: Real Distance to Surface in X, Y, and Z Directions (Updated with Whisker and Bar Overlay)
figure('Position', [100 100 1200 400], 'Color', 'white', 'InvertHardcopy', 'off');
t = tiledlayout(1, 3, 'TileSpacing', 'compact');

% Subplot 1: X-Direction Boxplots with Bar Overlay
nexttile;
bin_width = 0.1;
edges_x = floor(min(dataX)/bin_width)*bin_width : bin_width : ceil(max(dataX)/bin_width)*bin_width;
bin_centers_x = edges_x(1:end-1) + bin_width/2;
counts_x = zeros(size(bin_centers_x));
for i = 1:length(bin_centers_x)
    bin_indices = dataX >= edges_x(i) & dataX < edges_x(i+1);
    counts_x(i) = sum(bin_indices);
    if any(bin_indices)
        box_data = signed_distances(bin_indices);
        q1 = prctile(box_data, 25); q3 = prctile(box_data, 75); median_val = median(box_data);
        whisker_min = max(min(box_data), q1 - 1.5*(q3 - q1)); whisker_max = min(max(box_data), q3 + 1.5*(q3 - q1));
        rectangle('Position', [bin_centers_x(i)-bin_width/4, q1, bin_width/2, q3-q1], 'EdgeColor', 'r', 'LineWidth', 1.5); hold on;
        plot([bin_centers_x(i) bin_centers_x(i)], [whisker_min q1], 'k-', 'LineWidth', 1.2); hold on;
        plot([bin_centers_x(i) bin_centers_x(i)], [q3 whisker_max], 'k-', 'LineWidth', 1.2); hold on;
        plot(bin_centers_x(i), median_val, 'r+', 'MarkerSize', 8, 'LineWidth', 1.5); hold on;
    end
end
xlabel('x (km)'); ylabel('Distance (km)');
title('Distance in X Direction');
grid on; ylim([-0.6 0.6]); xlim([min(edges_x) max(edges_x)]);
yyaxis right;
bar(bin_centers_x, counts_x,'FaceColor', 'b', 'EdgeColor', 'k', ...
        'FaceAlpha', 0.6, 'BarWidth', 1);
%ylabel('Number of Events');
set(gca, 'YColor', 'b'); % Match right y-axis color to bars
 set(gca,'FontSize', 12);
 text(min(xlim) + 0.02 * range(xlim), ...
            max(ylim) - 0.01 * range(ylim), ...
            '(a)', 'FontWeight', 'bold', 'FontSize', 14, ...
            'BackgroundColor', 'w', 'Margin', 1, ...
            'VerticalAlignment', 'top', 'EdgeColor', 'none');
 box on;
hold off;

% Subplot 2: Y-Direction Boxplots with Bar Overlay
nexttile;
edges_y = floor(min(dataY)/bin_width)*bin_width : bin_width : ceil(max(dataY)/bin_width)*bin_width;
bin_centers_y = edges_y(1:end-1) + bin_width/2;
counts_y = zeros(size(bin_centers_y));
for i = 1:length(bin_centers_y)
    bin_indices = dataY >= edges_y(i) & dataY < edges_y(i+1);
    counts_y(i) = sum(bin_indices);
    if any(bin_indices)
        box_data = signed_distances(bin_indices);
        q1 = prctile(box_data, 25); q3 = prctile(box_data, 75); median_val = median(box_data);
        whisker_min = max(min(box_data), q1 - 1.5*(q3 - q1)); whisker_max = min(max(box_data), q3 + 1.5*(q3 - q1));
        rectangle('Position', [bin_centers_y(i)-bin_width/4, q1, bin_width/2, q3-q1], 'EdgeColor', 'r', 'LineWidth', 1.5); hold on;
        plot([bin_centers_y(i) bin_centers_y(i)], [whisker_min q1], 'k-', 'LineWidth', 1.2); hold on;
        plot([bin_centers_y(i) bin_centers_y(i)], [q3 whisker_max], 'k-', 'LineWidth', 1.2); hold on;
        plot(bin_centers_y(i), median_val, 'r+', 'MarkerSize', 8, 'LineWidth', 1.5); hold on;
    end
end
xlabel('y (km)'); %ylabel('Distance (km)');
title('Distance in Y Direction');
grid on; ylim([-0.6 0.6]); xlim([min(edges_y) max(edges_y)]);
yyaxis right;
bar(bin_centers_y, counts_y, 'FaceColor', 'b', 'EdgeColor', 'k', ...
        'FaceAlpha', 0.6, 'BarWidth', 1);
%ylabel('Number of Events');
set(gca, 'YColor', 'b'); % Match right y-axis color to bars
 set(gca,'FontSize', 12);
 text(min(xlim) + 0.02 * range(xlim), ...
            max(ylim) - 0.01 * range(ylim), ...
            '(b)', 'FontWeight', 'bold', 'FontSize', 14, ...
            'BackgroundColor', 'w', 'Margin', 1, ...
            'VerticalAlignment', 'top', 'EdgeColor', 'none');
 box on;
hold off;

% Subplot 3: Z-Direction Boxplots with Bar Overlay
%
% Events above the seafloor are excluded here. The axis plots z = -depth, so
% the depth < 0 events of the merged catalogue (which reaches -0.470 km, where
% the published catalogue bottomed out at +0.001 km) appear at plotted depth
% > 0. They produced two near-empty box groups off the right-hand end of the
% published axis range, so they are dropped.
zkeep = dataZ <= 0;
fprintf('  panel (c): %d of %d events dropped for depth < 0\n', ...
    sum(~zkeep), numel(dataZ));
dataZ_c = dataZ(zkeep);
sd_c    = signed_distances(zkeep);

nexttile;
edges_z = floor(min(dataZ_c)/bin_width)*bin_width : bin_width : ceil(max(dataZ_c)/bin_width)*bin_width;
bin_centers_z = edges_z(1:end-1) + bin_width/2;
counts_z = zeros(size(bin_centers_z));
for i = 1:length(bin_centers_z)
    bin_indices = dataZ_c >= edges_z(i) & dataZ_c < edges_z(i+1);
    counts_z(i) = sum(bin_indices);
    if any(bin_indices)
        box_data = sd_c(bin_indices);
        q1 = prctile(box_data, 25); q3 = prctile(box_data, 75); median_val = median(box_data);
        whisker_min = min(box_data); whisker_max = max(box_data);
        rectangle('Position', [bin_centers_z(i)-bin_width/4, q1, bin_width/2, q3-q1], 'EdgeColor', 'r', 'LineWidth', 1.5); hold on;
        plot([bin_centers_z(i) bin_centers_z(i)], [whisker_min q1], 'k-', 'LineWidth', 1.2); hold on;
        plot([bin_centers_z(i) bin_centers_z(i)], [q3 whisker_max], 'k-', 'LineWidth', 1.2); hold on;
        plot(bin_centers_z(i), median_val, 'r+', 'MarkerSize', 8, 'LineWidth', 1.5); hold on;
    end
end
xlabel('Depth (km)'); %ylabel('Distance (km)');
title('Distance in Z Direction');
grid on; ylim([-0.6 0.6]); xlim([min(edges_z) max(edges_z)]);
yyaxis right;
bar(bin_centers_z, counts_z, 'FaceColor', 'b', 'EdgeColor', 'k', ...
        'FaceAlpha', 0.6, 'BarWidth', 1);
ylabel('Number of Events');
set(gca, 'YColor', 'b'); % Match right y-axis color to bars
 set(gca,'FontSize', 12);
 text(min(xlim) + 0.02 * range(xlim), ...
            max(ylim) - 0.01 * range(ylim), ...
            '(c)', 'FontWeight', 'bold', 'FontSize', 14, ...
            'BackgroundColor', 'w', 'Margin', 1, ...
            'VerticalAlignment', 'top', 'EdgeColor', 'none');
 box on;
hold off;

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS32_eastFittingXYZ_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ---------------------------------------------------------------- local fns
function X = poly33_eval(p, y, z)
X = p(1) + p(2)*y + p(3)*z + p(4)*y.^2 + p(5)*y.*z + p(6)*z.^2 + ...
    p(7)*y.^3 + p(8)*y.^2.*z + p(9)*y.*z.^2 + p(10)*z.^3;
end

function [dxdy, dxdz] = poly33_grad(p, y, z)
dxdy = p(2) + 2*p(4)*y + p(5)*z + 3*p(7)*y.^2 + 2*p(8)*y.*z + p(9)*z.^2;
dxdz = p(3) + p(5)*y + 2*p(6)*z + p(8)*y.^2 + 2*p(9)*y.*z + 3*p(10)*z.^2;
end

function d = signed_dist(p, x, y, z)
[fy, fz] = poly33_grad(p, y, z);
d = (x - poly33_eval(p, y, z)) ./ sqrt(1 + fy.^2 + fz.^2);
end
