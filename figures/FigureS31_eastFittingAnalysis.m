%% Figure S31, extended to 2026 -- east wall fit analysis
%
% Same four panels, same 0.2 km bins, same colormaps, colour limits, masking,
% axis limits and labels as FigureS31_eastFittingAnalysis.m. Two changes,
% matching FigureS30_eastFaultFitting_ext2026.m:
%
%  1. The hypocentres come from E_Po_ALL_RT2026AGUV2.mat (2015-01-22 to
%     2026-03-27) rather than East_Felix_06_Dis.mat (28,400 events, to 2021).
%
%  2. The surface is NOT refitted. It is held at the published S30 caption
%     coefficients, so this figure keeps the published fault surface and only
%     adds events.
%
% The distances have to be recomputed. East_Felix_06_Dis.mat carries ready-made
% Dis and SignedDis fields; E_Po_ALL does not, so signed perpendicular distance
% to the surface x = f(y,z) is computed as
%
%     SignedDis = (x - f(y,z)) / sqrt(1 + (df/dy)^2 + (df/dz)^2)
%     Dis       = |SignedDis|
%
% Validated against the stored fields on the published events: correlation
% 0.99970, median absolute difference 0.00064 km, i.e. 0.6 m against a median
% distance of 52 m. The published values were evidently computed by true
% orthogonal projection rather than this first-order form, hence the small
% residual. Dis == |SignedDis| exactly in the stored data, as assumed here.
%
% Output: 03-output-graphics/FigureS31_eastFittingAnalysis_ext2026.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT = datenum(2022, 1, 1);   % reporting split only

% Published S30 surface, MATLAB poly33 order
% p00, p10, p01, p20, p11, p02, p30, p21, p12, p03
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
y_felix = y;

dataX = x(:); dataY = y(:); dataZ = z(:);

fprintf('  east-wall box: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    numel(dataX), sum(on < date_EXT), sum(on >= date_EXT));

%% Distances to the published surface
signed_distances = signed_dist(p, dataX, dataY, dataZ)';
distances1 = abs(signed_distances);
fprintf('  median %.4f km, mean %.4f km, 90th pct %.4f km\n', ...
    median(distances1), mean(distances1), prctile(distances1, 90));
fprintf('    to 2021 median %.4f km, 2022-2026 median %.4f km\n', ...
    median(distances1(on < date_EXT)), median(distances1(on >= date_EXT)));

%% Surface grid and masking (same geometry as the published script)
yRange = linspace(min(y), max(y), 200);
zRange = linspace(min(z), max(z), 200);
[YGrid, ZGrid] = meshgrid(yRange, zRange);
XGrid = poly33_eval(p, YGrid, ZGrid);

P1 = [1.57, -1.44, -0.01]; P2 = [2.12, -2.74, -0.94];
x1 = P1(1); y1 = P1(2); z1 = P1(3);
x2 = P2(1); y2 = P2(2); z2 = P2(3);
dx = x2 - x1; dy = y2 - y1; dz = z2 - z1;
deltaY = 25;
t = (XGrid - x1) / dx;
valid_t = t >= 0 & t <= 1 & ~isnan(t);
Y_expected = y1 + t .* dy;
Z_expected = z1 + t .* dz;
mask_line = valid_t & abs(YGrid - Y_expected) < deltaY & ZGrid > Z_expected;
mask = ((YGrid < -2.5) & (ZGrid > -0.8) | XGrid < 0.75) | (XGrid > 2.75) | ...
       mask_line | (YGrid < -2.2) & (ZGrid > -0.5);
XGrid(mask) = NaN; YGrid(mask) = NaN; ZGrid(mask) = NaN;

%% Figure: Combined Distance Analysis
figure('Position', [100 100 857 470], 'Color', 'white', ...
    'InvertHardcopy', 'off');

% X-Y Binning
x_edges = floor(min(dataX)*10)/10 : 0.2 : ceil(max(dataX)*10)/10;
y_edges = floor(min(dataY)*10)/10 : 0.2 : ceil(max(dataY)*10)/10;
x_centers = x_edges(1:end-1) + 0.1; y_centers = y_edges(1:end-1) + 0.1;
[X_centers_grid, Y_centers_grid] = meshgrid(x_centers, y_centers);

density_xy = zeros(length(y_edges)-1, length(x_edges)-1);
mean_distances_xy = zeros(size(density_xy));
for i = 1:length(x_edges)-1
    for j = 1:length(y_edges)-1
        in_bin = (dataX >= x_edges(i) & dataX < x_edges(i+1)) & ...
                 (dataY >= y_edges(j) & dataY < y_edges(j+1));
        density_xy(j,i) = sum(in_bin);
        if density_xy(j,i) > 10
            mean_distances_xy(j,i) = mean(signed_distances(in_bin));
        else
            mean_distances_xy(j,i) = NaN;
        end
    end
end

% Custom Colormap (Red-White-Blue)
red = [1 0 0]; white = [1 1 1]; blue = [0 0 1];
color_steps = 64;
cmap_positive = [linspace(white(1), red(1), color_steps/2); ...
                 linspace(white(2), red(2), color_steps/2); ...
                 linspace(white(3), red(3), color_steps/2)]';
cmap_negative = [linspace(blue(1), white(1), color_steps/2); ...
                 linspace(blue(2), white(2), color_steps/2); ...
                 linspace(blue(3), white(3), color_steps/2)]';
colmap = [cmap_negative; cmap_positive];

% Y-Z Binning
y_edges = floor(min(dataY)*10)/10 : 0.2 : ceil(max(dataY)*10)/10;
z_edges = floor(min(dataZ)*10)/10-0.1 : 0.2 : ceil(max(dataZ)*10)/10;
y_centers = y_edges(1:end-1) + 0.1; z_centers = z_edges(1:end-1) + 0.1;
[Y_centers_grid, Z_centers_grid] = meshgrid(y_centers, z_centers);
density_yz = zeros(length(z_edges)-1, length(y_edges)-1);
mean_distances_yz = zeros(size(density_yz));
std_distances_yz = zeros(size(density_yz));

for i = 1:length(y_edges)-1
    for j = 1:length(z_edges)-1
        in_bin = (dataY >= y_edges(i) & dataY < y_edges(i+1)) & ...
                 (dataZ >= z_edges(j) & dataZ < z_edges(j+1));
        density_yz(j,i) = sum(in_bin);
        if density_yz(j,i) > 10
            mean_distances_yz(j,i) = mean(signed_distances(in_bin));
            std_distances_yz(j,i) = std(signed_distances(in_bin));
        else
            mean_distances_yz(j,i) = NaN;
            std_distances_yz(j,i) = NaN;
        end
    end
end

% Apply masking to Y-Z grid
XGrid_yz = poly33_eval(p, Y_centers_grid, Z_centers_grid);
P1 = [1.57, -1.44, -0.01]; P2 = [2.12, -2.74, -0.94];
x1 = P1(1); y1 = P1(2); z1 = P1(3);
x2 = P2(1); y2 = P2(2); z2 = P2(3);
dx = x2 - x1; dy = y2 - y1; dz = z2 - z1;
deltaY = 25;
t = (XGrid_yz - x1) / dx;
valid_t = t >= 0 & t <= 1 & ~isnan(t);
Y_expected = y1 + t .* dy;
Z_expected = z1 + t .* dz;
mask_line = valid_t & abs(Y_centers_grid - Y_expected) < deltaY & ...
            Z_centers_grid > Z_expected;
mask_yz = ((Y_centers_grid < -2.5) & (Z_centers_grid > -0.8) | XGrid_yz < 0.75) | ...
          (XGrid_yz > 2.75) | mask_line | ...
          (Y_centers_grid < -2.2) & (Z_centers_grid > -0.5);
mean_distances_yz(mask_yz) = NaN;
density_yz(mask_yz) = NaN;
std_distances_yz(mask_yz) = NaN;

% Panel (c) only: drop bins above the seafloor. z = -depth, so depth < 0 is
% z > 0. The published catalogue bottomed out at depth +0.001 km so no such
% bin existed; the merged catalogue reaches -0.470 km and the 0.2 km bin
% edges run past zero, leaving a row of cells above the seafloor. Panels (b)
% and (d) still show them.
above_c = Z_centers_grid > 0;
fprintf('  panel (c): %d bins dropped for depth < 0\n', ...
    sum(above_c(:) & ~isnan(std_distances_yz(:))));
std_distances_yz(above_c) = NaN;

fprintf('  y-z bins with >10 events after masking: %d\n', ...
    sum(~isnan(std_distances_yz(:))));

% Subplot 1: Histogram
subplot(2,2,1);
histogram(distances1, 40, 'FaceColor', 'blue', 'EdgeColor', 'black');
xlabel('Abosolute Distance to Surface (km)'); ylabel('Count');
title('Distance Histogram'); grid on; box off; xlim([0 0.5]);
hold on; box on;
median_dist = median(distances1);
mean_dist   = mean(distances1);
percentile_90 = prctile(distances1, 90);
xline(median_dist, 'k--', ['Median: ', num2str(median_dist, '%.3f')]);
xline(percentile_90, 'k--', ['90%: ', num2str(percentile_90, '%.3f')]);
set(gca,'fontsize',12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(a)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');

% Subplot 2: Y-Z Standard Deviation Density
subplot(2,2,3);
pcolor(Y_centers_grid, Z_centers_grid, std_distances_yz);
shading flat;
hold on;
colormap(gca, flipud(copper));
cb = colorbar('eastoutside'); cb.Label.String = 'Std Dev (km)';
title('Density Plot of Sta Dev Distance');
xlabel('y (km)');
ylabel('Depth (km)');
grid on;
axis tight;
ylim([-2 0]);
set(gca,'fontsize',12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(c)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');

% Subplot 3: Y-Z Mean Distance
subplot(2,2,4);
pcolor(Y_centers_grid, Z_centers_grid, mean_distances_yz);
shading flat;
hold on;
colormap(gca, colmap);
caxis([-0.3 0.3]);
cb = colorbar('eastoutside'); cb.Label.String = 'Distance (km)';
title('(d) Density Plot of Mean Distance');
xlabel('y (km)');
ylabel('Depth (km)');
grid on;
axis tight;
ylim([-2 0]);
scatter(dataY, dataZ, 1, 'k', 'filled', 'MarkerFaceAlpha', 0.05);
set(gca,'fontsize',12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(d)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');

% Subplot 4: Y-Z Density
subplot(2,2,2);
pcolor(Y_centers_grid, Z_centers_grid, density_yz);
shading flat;
hold on;
colormap(gca, flipud(copper));
cb = colorbar('eastoutside'); cb.Label.String = 'Count';
title('Density Plot of Number of Events');

desired_lats = [45.930, 45.940, 45.950, 45.960, 45.970];
y_min = min(dataY); y_max = max(dataY);
lat_min = 45.93; lat_max = 45.97;
lat_range = lat_max - lat_min;
y_range = y_max - y_min;
lat_per_y = lat_range / y_range;
y_ticks = y_min + (desired_lats - lat_min) / lat_per_y;

set(gca, 'XTick', y_ticks, 'XTickLabel', ...
    {'45.930', '45.940', '45.950', '45.960', '45.970'});
xlabel('Latitude (°)');
ylabel('Depth (km)');
grid on;
axis tight;
ylim([-2 0]);
set(gca,'fontsize',12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(b)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS31_eastFittingAnalysis_ext2026.png');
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
% Signed perpendicular distance to x = f(y,z), first order.
[fy, fz] = poly33_grad(p, y, z);
d = (x - poly33_eval(p, y, z)) ./ sqrt(1 + fy.^2 + fz.^2);
end
