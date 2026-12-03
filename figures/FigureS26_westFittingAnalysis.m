%% Figure S26, extended to 2026 -- west wall fit analysis
%
% Same four panels, same bin size, same colormaps, colour limits, axes,
% contours and labels as FigureS26_westFittingAnalysis.m. Two changes:
%
%  1. The hypocentres come from F_Cl_Merge.mat (2015-01-22 to 2026-03-27)
%     rather than the 6,101 events stored in I_fitting_WW02.mat (2015-2021),
%     selected by the same rule used in FigureS25_westFaultFitting_ext2026.m:
%     the published west-wall bounding box, then events within 0.6 km of the
%     surface.
%  2. Nothing else. The contour labels in (b), (c) and (d) keep the default
%     black of the published figure, which stays readable where the copper and
%     red-blue scales run pale and where cells are unfilled.
%
% The fitted surface is NOT refitted. It is still the quadratic fitted to the
% 229 picked depth-slice points of I_fitting_WW_slices.mat with the same
% +0.156 km offset, exactly as the published script computes it, for the
% reasons set out in the header of FigureS25_westFaultFitting_ext2026.m.
% That file also records three inconsistencies between the published script,
% the published caption and the published event set which apply equally here.
%
% Input:  I_fitting_WW_slices.mat (fit_x_y_z), F_Cl_Merge.mat (Po_Clu)
% Output: 03-output-graphics/FigureS26_westFittingAnalysis_ext2026.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT  = datenum(2022, 1, 1);   % reporting split only
BOX_LAT   = [45.9303 45.9548];
BOX_LON   = [-130.0270 -130.0090];
BOX_DEP   = [0.009 1.587];
PLANE_CUT = 0.6;

%% Load and Prepare Data
load(fullfile(root, '01-scripts/AnalyseWest/I_fitting_WW_slices.mat'));
filtered_data = fit_x_y_z(fit_x_y_z(:,2) >= -2.5 & fit_x_y_z(:,2) <= 0, :);
x = filtered_data(:,1); y = filtered_data(:,2); z = filtered_data(:,3);

% Fit quadratic surface: z = a*x^2 + b*y^2 + c*xy + d*x + e*y + f
A = [x.^2, y.^2, x.*y, x, y, ones(size(x))];
coeffs = A \ z;
a = coeffs(1); b = coeffs(2); c = coeffs(3);
d = coeffs(4); e = coeffs(5); f = coeffs(6);
g = 0.156;

% Define surface
[x_surface, y_surface] = meshgrid(linspace(min(x), max(x), 500), ...
    linspace(-3, 0, 500));
z_surface = a*x_surface.^2 + b*y_surface.^2 + c*x_surface.*y_surface + ...
    d*x_surface + e*y_surface + f + g;
z_surface(z_surface < -1.6 | z_surface > 0) = NaN;

%% Load the merged catalogue and select the west wall
fprintf('Loading F_Cl_Merge_withFM_Mw.mat ...\n');
load(fullfile(root, 'F_Cl_Merge_withFM_Mw.mat'), 'Po_Clu');
fprintf('  %d events, %s to %s\n', numel(Po_Clu), ...
    datestr(min([Po_Clu.on]), 'yyyy-mm-dd'), ...
    datestr(max([Po_Clu.on]), 'yyyy-mm-dd'));

latAll = [Po_Clu.lat];  lonAll = [Po_Clu.lon];
depAll = [Po_Clu.depth]; onAll = [Po_Clu.on];
clear Po_Clu

inBox = latAll >= BOX_LAT(1) & latAll <= BOX_LAT(2) & ...
        lonAll >= BOX_LON(1) & lonAll <= BOX_LON(2) & ...
        depAll >= BOX_DEP(1) & depAll <= BOX_DEP(2);

[xb, yb] = latlon2xy_no_rotate(latAll(inBox), lonAll(inBox));
zb  = -depAll(inBox);
onb = onAll(inBox);
zsb = a*xb.^2 + b*yb.^2 + c*xb.*yb + d*xb + e*yb + f + g;
near = abs(zb - zsb) <= PLANE_CUT;

x_felix  = xb(near);
y_felix  = yb(near);
depth    = zb(near);
on_felix = onb(near);

fprintf('  west-wall box: %d, within %.1f km of the surface: %d\n', ...
    sum(inBox), PLANE_CUT, numel(x_felix));
fprintf('    to 2021: %d, 2022-2026: %d\n', ...
    sum(on_felix < date_EXT), sum(on_felix >= date_EXT));

%% Distances to the fitted surface
z_plane_felix = a*x_felix.^2 + b*y_felix.^2 + c.*x_felix.*y_felix + ...
    d.*x_felix + e.*y_felix + f + g;

distances  = depth - z_plane_felix;
distances1 = sign(distances) .* sqrt(distances.^2);   % signed
distances  = abs(distances);
median_dist   = median(distances);
mean_dist     = mean(distances);
percentile_90 = prctile(distances, 90);
fprintf('  median %.3f km, mean %.3f km, 90th pct %.3f km\n', ...
    median_dist, mean_dist, percentile_90);

%% Prepare Density Plot Data
x_edges = min(x_felix):0.1:max(x_felix);
y_edges = min(y_felix):0.1:max(y_felix);
[x_centers, y_centers] = meshgrid(x_edges(1:end-1) + 0.1, y_edges(1:end-1) + 0.1);
density        = zeros(length(y_edges)-1, length(x_edges)-1);
mean_distances = zeros(size(density));
std_distances  = zeros(size(density));
for i = 1:length(x_edges)-1
    for j = 1:length(y_edges)-1
        in_box = x_felix >= x_edges(i) & x_felix < x_edges(i+1) & ...
                 y_felix >= y_edges(j) & y_felix < y_edges(j+1);
        density(j, i) = sum(in_box);
        if density(j, i) > 10
            mean_distances(j, i) = mean(distances1(in_box));
            std_distances(j, i)  = std(distances1(in_box));
        else
            mean_distances(j, i) = NaN;
            std_distances(j, i)  = NaN;
        end
    end
end
fprintf('  bins with >10 events: %d\n', sum(~isnan(std_distances(:))));

%% Custom Colormap
red = [1 0 0]; white = [1 1 1]; blue = [0 0 1];
color_steps = 64;
colmap = [linspace(blue(1), white(1), color_steps/2)' linspace(blue(2), white(2), color_steps/2)' linspace(blue(3), white(3), color_steps/2)';
          linspace(white(1), red(1), color_steps/2)' linspace(white(2), red(2), color_steps/2)' linspace(white(3), red(3), color_steps/2)'];
axial_calderaRim;
[xx, yy] = latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));

%% Figure: 2x2 Layout
figure; set(gcf, 'Position', [744 69 801 841], 'Color', 'white', ...
    'InvertHardcopy', 'off');
t = tiledlayout(2, 2, 'TileSpacing', 'normal');

% (a) Histogram
nexttile;
histogram(distances, 20, 'FaceColor', 'blue', 'EdgeColor', 'black');
xlabel('Absolute Distance to Surface (km)'); ylabel('Count');
title('Distance Histogram');
grid on; xlim([0, 0.4]); hold on;
xline(median_dist, 'k--', ['Median: ', num2str(median_dist, '%.3f')], ...
    'LineWidth', 2, 'FontSize', 12);
xline(percentile_90, 'k--', ['90%: ', num2str(percentile_90, '%.3f')], ...
    'LineWidth', 2, 'FontSize', 12);
set(gca, 'fontsize', 12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(a)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');

% (b) Density Plot of Number of Points
nexttile;
density_plot = density;
density_plot(density_plot < 10) = NaN;
pcolor(x_centers, y_centers, density_plot);
shading flat; hold on;
xlabel('x (km)'); ylabel('y (km)');
title('Density of Event Count');
axis equal;
axis([-1.5 0 -2.6625 -0.2625]);
colormap(gca, flipud(copper));
cb = colorbar; cb.Label.String = 'Count';
plot(xx, yy, '-k', 'LineWidth', 3);
plot([-1.5 0], [-1.17 -1.17], 'r--', 'LineWidth', 2);
[C, hc] = contour(x_surface, y_surface, abs(z_surface), 0.1:0.2:1.6, ...
    'LineColor', [0.5 0.5 0.5], 'LineWidth', 1);
clabel(C, hc);
set(gca, 'fontsize', 12);
xlabel('x (km)'); ylabel('y (km)');
grid on;
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(b)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
hold off;

% (c) Density Plot of Standard Deviation Distances
nexttile;
pcolor(x_centers, y_centers, std_distances); shading flat;
caxis([min(min(std_distances)) max(max(std_distances))]); hold on;
plot([-1.5 0], [-1.17 -1.17], 'r--', 'LineWidth', 2);
colormap(gca, flipud(copper));
cb = colorbar; cb.Label.String = 'Std Dev (km)';
xlabel('x (km)'); ylabel('y (km)');
title('Density Plot of Std Dev Distance');
axis equal; axis([-1.5 0 -2.6625 -0.2625]);
plot(xx, yy, '-k', 'LineWidth', 3);
hold on
[C, hc] = contour(x_surface, y_surface, abs(z_surface), 0.1:0.2:1.6, ...
    'LineColor', [0.5 0.5 0.5], 'LineWidth', 1);
clabel(C, hc);
set(gca, 'fontsize', 12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(c)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
grid on;
hold off;

% (d) Density Plot of Mean Distances
nexttile;
pcolor(x_centers, y_centers, mean_distances); shading flat;
caxis([-0.3 0.3]); hold on;
plot([-1.5 0], [-1.17 -1.17], 'r--', 'LineWidth', 2);
colormap(gca, colmap);
cb = colorbar; cb.Label.String = 'Distance (km)';
[C, hc] = contour(x_surface, y_surface, abs(z_surface), 0.1:0.2:1.6, ...
    'LineColor', [0.5 0.5 0.5], 'LineWidth', 1);
clabel(C, hc);
hold on; grid on;
scatter(x_felix, y_felix, 1, 'k', 'filled', 'MarkerFaceAlpha', 0.5);
xlabel('x (km)'); ylabel('y (km)');
title('Density Plot of Mean Distance');
axis equal; axis([-1.5 0 -2.6625 -0.2625]);
plot(xx, yy, '-k', 'LineWidth', 3);
set(gca, 'fontsize', 12);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(d)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
hold off;

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS26_westFittingAnalysis_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
