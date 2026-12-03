%% Figure S25, extended to 2026 -- west wall fault surface
%
% Same two panels, same surface, same colour scales, axes, contours, north
% arrow and labels as FigureS25_westFaultFitting.m. The only change is the set
% of hypocentres: the west-wall events of F_Cl_Merge.mat (2015-01-22 to
% 2026-03-27) in place of the 6,101 events stored in I_fitting_WW02.mat
% (2015-2021).
%
% Input:  I_fitting_WW_slices.mat  (fit_x_y_z, the picked depth slices)
%         F_Cl_Merge.mat           (Po_Clu, the hypocentres)
% Output: 03-output-graphics/FigureS25_westFaultFitting_ext2026.png
%
% ---------------------------------------------------------------------------
% The fitted surface is NOT refitted here
%
% It is still the quadratic fitted to the 229 picked depth-slice points of
% I_fitting_WW_slices.mat, with the same +0.156 km offset, exactly as the
% published script computes it. Those picks are manual and do not exist for
% 2022-2026, so refitting would change the method rather than extend the data.
% Keeping the surface fixed also makes this figure answer a useful question:
% how well does the published fault surface describe four more years of
% seismicity? The distance statistics printed at the end are the answer.
%
% Three inconsistencies in the published material were found while preparing
% this, all of which need resolving before the S25 caption is rewritten:
%
%  1. The script fits the surface to the picked slices. The caption says the
%     fit "minimizes the sum of the squared orthogonal distance to hypocenters
%     after eliminating outliers more than 0.6 km the best fitting plane".
%     Those are different methods.
%
%  2. The coefficients differ. The script's slice fit plus the 0.156 offset
%     gives  -0.2385, 0.0740, -0.2700, 0.3100, 0.5203, 0.3758  while the
%     caption prints -0.2205, 0.0548, -0.2463, 0.3583, 0.4969, 0.3871.
%     Reimplementing the caption's own recipe reproduces neither.
%
%  3. The published hypocentre set cannot be reproduced exactly. Applying the
%     bounding box of I_fitting_WW02.mat to the published catalogue and then
%     the 0.6 km cut leaves 7,235 events, of which 6,099 of the published
%     6,101 are a subset. Roughly 15% were removed by some further step that
%     is not recorded in any script in the repository.
%
% Because of 3, the selection used here is the documented part only: the
% published bounding box, then events within 0.6 km of the surface. Applied to
% the published period alone it gives 7,235 rather than 6,101, so panel (a) is
% denser than the published figure even before 2022.
% ---------------------------------------------------------------------------

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT = datenum(2022, 1, 1);   % reporting split only

% bounding box of the published west-wall selection (I_fitting_WW02.mat)
BOX_LAT = [45.9303 45.9548];
BOX_LON = [-130.0270 -130.0090];
BOX_DEP = [0.009 1.587];
PLANE_CUT = 0.6;                  % km, outlier rejection from the surface

%% Load and Prepare Data
% Load slice data and filter points (y between -2.5 and 0)
load(fullfile(root, '01-scripts/AnalyseWest/I_fitting_WW_slices.mat'));
filtered_data = fit_x_y_z(fit_x_y_z(:,2) >= -2.5 & fit_x_y_z(:,2) <= 0, :);
x = filtered_data(:,1);
y = filtered_data(:,2);
z = filtered_data(:,3);

% Fit a quadratic surface: z = a*x^2 + b*y^2 + c*xy + d*x + e*y + f
A = [x.^2, y.^2, x.*y, x, y, ones(size(x))];
coeffs = A \ z;
a = coeffs(1); b = coeffs(2); c = coeffs(3);
d = coeffs(4); e = coeffs(5); f = coeffs(6);
g = 0.156;  % additional offset

fprintf('Surface (unchanged from published script):\n');
fprintf('  z = %.4f x^2 + %.4f y^2 + %.4f xy + %.4f x + %.4f y + %.4f\n', ...
    a, b, c, d, e, f + g);

% Define the surface for visualization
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
zb = -depAll(inBox);
onb = onAll(inBox);
zsb = a*xb.^2 + b*yb.^2 + c*xb.*yb + d*xb + e*yb + f + g;
near = abs(zb - zsb) <= PLANE_CUT;

x_felix = xb(near);
y_felix = yb(near);
depth   = zb(near);          % already negated
on_felix = onb(near);

fprintf('  west-wall box: %d, within %.1f km of the surface: %d\n', ...
    sum(inBox), PLANE_CUT, numel(x_felix));
fprintf('    to 2021: %d, 2022-2026: %d\n', ...
    sum(on_felix < date_EXT), sum(on_felix >= date_EXT));

%% Compute distances to the fitted surface
z_plane_felix = a*x_felix.^2 + b*y_felix.^2 + c.*x_felix.*y_felix + ...
    d.*x_felix + e.*y_felix + f + g;

distances = zeros(size(depth));
for i = 1:length(x_felix)
    if depth(i) - z_plane_felix(i) > 0
        distances(i) = sqrt((depth(i) - z_plane_felix(i))^2);
    else
        distances(i) = -sqrt((depth(i) - z_plane_felix(i))^2);
    end
end
distances1 = distances;
distances  = abs(distances);

median_dist   = median(distances);
mean_dist     = mean(distances);
percentile_90 = prctile(distances, 90);
fprintf('  distance to surface: median %.3f km, mean %.3f km, 90th pct %.3f km\n', ...
    median_dist, mean_dist, percentile_90);
fprintf('    to 2021  median %.3f km\n', median(distances(on_felix <  date_EXT)));
fprintf('    2022-26  median %.3f km\n', median(distances(on_felix >= date_EXT)));

%% Prepare Density Plot Data
x_edges = min(x_felix):0.1:max(x_felix);
y_edges = min(y_felix):0.2:max(y_felix);
[x_centers, y_centers] = meshgrid(x_edges(1:end-1) + 0.1, y_edges(1:end-1) + 0.1);
density = zeros(length(y_edges)-1, length(x_edges)-1);
mean_distances = zeros(size(density));
for i = 1:length(x_edges)-1
    for j = 1:length(y_edges)-1
        in_box = x_felix >= x_edges(i) & x_felix < x_edges(i+1) & ...
                 y_felix >= y_edges(j) & y_felix < y_edges(j+1);
        density(j, i) = sum(in_box);
        if density(j, i) > 0
            mean_distances(j, i) = median(distances1(in_box));
        else
            mean_distances(j, i) = NaN;
        end
    end
end

%% Create Combined Figure with Subplots
figure; set(gcf, 'Position', [744 69 894 546], 'Color', 'white', ...
    'InvertHardcopy', 'off')
t = tiledlayout(1,2, 'TileSpacing', 'compact');
axial_calderaRim;
[xx, yy] = latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));

% (a) Quadratic Surface Fitting with hypocentres
nexttile;
surf(x_surface, y_surface, z_surface, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
colormap(gca, jet);
xlabel('x (km)'); ylabel('y (km)'); zlabel('z (km)');
text(min(xlim) + 0.02 * range(xlim), 0.4, ...
    '(a)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
grid on; hold on;
scatter3(x_felix, y_felix, depth, 5, 'k', 'filled');
hold on;
axial_calderaRim;
[calderaRim(:,2), calderaRim(:,1)] = ...
    latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));
plot3(calderaRim(:,2), calderaRim(:,1), zeros(size(calderaRim(:,1))), ...
    'k', 'LineWidth', 3);
zlim([-1.6 0]);
xlim([-2.3 1]);
ylim([-3 0.5]);
cb = colorbar;
cb.Label.String = 'Depth (km)';

x_start = max(x_surface(:)) * 0.8;
y_start = max(y_surface(:)) * 0.8;
z_start = max(z_surface(:)) * 0.9;
arrow_length = 0.3;
quiver3(x_start, y_start, z_start, 0, arrow_length, 0, 'k', ...
    'LineWidth', 2, 'MaxHeadSize', 1);
text(x_start+0.1, y_start + arrow_length * 1.2, z_start, 'N', ...
    'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
set(gca, 'fontsize', 12)
hold off;

% (b) Dip Angle of the Fitting Surface
nexttile;
fx = 2*a*x_surface + c*y_surface + d;
fy = 2*b*y_surface + c*x_surface + e;
dip_angle = atand(sqrt(fx.^2 + fy.^2));
pcolor(x_surface, y_surface, dip_angle);
shading flat;
colormap(gca, 'jet');
cb = colorbar;
cb.Label.String = 'Angle (°)';
caxis([30, 65]);
xlabel('x (km)');
ylabel('y (km)');
hold on;
[C, h] = contour(x_surface, y_surface, -z_surface, 0.1:0.2:1.6, ...
    'LineColor', [0.5,0.5,0.5], 'LineWidth', 1);
clabel(C, h, 'FontSize', 12, 'Color', 'w', 'FontWeight', 'bold');
axis equal;
hold on;
scatter(x_felix, y_felix, 5, 'k', 'filled');
plot(xx, yy, '-k', 'LineWidth', 3);
axis([-1.5 0 -2.6625 -0]);
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(b)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
set(gca, 'fontsize', 12);

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS25_westFaultFitting_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
