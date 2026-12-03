%% Figure S34, extended to 2026 -- International District fault surface
%
% Same four panels, same box, same outlier rejection, same bins, colormaps,
% colour limits, contour levels, view angle and labels as
% FigureS34_ID_fitting.m. Two changes, matching FigureS30-S33_ext2026:
%
%  1. The hypocentres come from E_Po_ALL_RT2026AGUV2.mat (2015-01-22 to
%     2026-03-27) rather than ALL_Felix.mat (147,897 events to 2021, of which
%     1,809 survive the ID filters).
%
%  2a. Events shallower than 0.8 km are now removed. The published script only
%     clipped them from the panel (a) display via zlim, leaving them in the
%     statistics and in panels (b)-(d). See the DEPTH_MIN block below.
%
%  2. The surface is NOT refitted. It is held at the published fit, so the
%     figure keeps the published surface and only adds events. The published
%     script refits with fit([x y], z, 'poly33'), which needs the Curve
%     Fitting Toolbox; that is licensed on this machine but not installed.
%
% -------------------------------------------------------------------------
% Sign error in the published caption
%
% The S34 caption prints
%   z = -15.6100 +3.0710x -9.8170y -0.2844x2 +1.7920xy -1.7610y2
%       -0.03521x3 -0.0766x2y +0.2795xy2 -0.03729y3
% but the script fits z = depth, positive downward (its own comment says
% "Use positive depth"). Refitting the published events with ordinary least
% squares, which is what fit(...,'poly33') without a Robust option does, gives
%   z = +15.6067 -3.0705x +9.8168y +0.2844x2 -1.7920xy +1.7612y2
%       +0.0352x3 +0.0766x2y -0.2795xy2 +0.0373y3
% i.e. every magnitude agrees to four decimals and every sign is inverted.
% The caption equation therefore describes -depth, not the depth the figure
% plots. The coefficients below are the caption values with signs corrected,
% which reproduces the published surface; the caption needs the same fix.
% -------------------------------------------------------------------------
%
% Output: 03-output-graphics/FigureS34_ID_fitting_ext2026.png

clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT = datenum(2022, 1, 1);   % reporting split only

% Published ID surface, sign-corrected, MATLAB poly33 order for z = f(x,y):
% p00, p10, p01, p20, p11, p02, p30, p21, p12, p03
pfit = [15.6100, -3.0710, 9.8170, 0.2844, -1.7920, 1.7610, ...
        0.03521, 0.0766, -0.2795, 0.03729];

% Load data and setup
project = {'BF','DR','AF'};
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');

% Main figure setup
figure('Position', [100 100 928 594], 'Color', 'white', 'InvertHardcopy', 'off');

% Filter events
lat_min = 45.916; lat_max = 45.93;
lon_min = -130.02; lon_max = -129.96;
Felix([Felix.SP_All] <= 5) = [];
insideBox = [Felix.lat] >= lat_min & [Felix.lat] <= lat_max & ...
             [Felix.lon] >= lon_min & [Felix.lon] <= lon_max;
Felix_filtered = Felix(insideBox);
clear Felix

% Convert coordinates
x = [Felix_filtered.lon]';
y = [Felix_filtered.lat]';
z = [Felix_filtered.depth]';  % Use positive depth
on = [Felix_filtered.on]';
[x, y] = latlon2xy_no_rotate(y, x);

% Remove outliers
Indoutbox = (x>2 & z<1) | (x<2 & y<-3.6 & z<1) | y<-4;
x(Indoutbox) = []; y(Indoutbox) = []; z(Indoutbox) = []; on(Indoutbox) = [];

% Depth floor. The published script sets zlim([0.8 2.5]) on panel (a), which
% clips the display only: events shallower than 0.8 km stayed in the dataset
% and still drove panels (b)-(d) and the distance statistics while being
% invisible in (a). That is enforced as a real filter here so all four panels
% describe the same events. It removes 1142 of 5247 (21.8%), and because the
% 2022-2026 hypocentres sit shallower, most of them are from the new period.
DEPTH_MIN = 0.8;
shallow = z < DEPTH_MIN;
fprintf('  depth floor %.1f km: %d of %d events removed (%.1f%%)\n', ...
    DEPTH_MIN, sum(shallow), numel(z), 100*mean(shallow));
x(shallow) = []; y(shallow) = []; z(shallow) = []; on(shallow) = [];

fprintf('  International District: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    numel(x), sum(on < date_EXT), sum(on >= date_EXT));

% --- Subplot (a): 3D Scatter and Surface Fit ---
subplot(2,2,1);
scatter3(x, y, z, 2, 'k', 'filled');
hold on;
sta = axial_stationsNewOrder;
sta = sta(7);
for i = 1:length(sta)
    [sta(i).x, sta(i).y] = latlon2xy_no_rotate(sta(i).lat, sta(i).lon);
    plot(sta(i).x, sta(i).y, 's', 'MarkerEdgeColor', 'k', ...
         'MarkerFaceColor', 'k', 'MarkerSize', 10);
end

if numel(z) >= 6
    xRange = linspace(min(x), max(x), 100);
    yRange = linspace(min(y), max(y), 100);
    [X, Y] = meshgrid(xRange, yRange);
    Z = poly33_eval(pfit, X, Y);
    surf(X, Y, Z, 'EdgeColor', 'none', 'FaceAlpha', 0.8);
    colormap(jet);
    cb = colorbar('eastoutside'); cb.Label.String = 'Depth (km)';
    
    view(40,24);
    xlabel('x (km)'); ylabel('y (km)'); zlabel('Depth (km)');
    title('Surface Fitting in ID');
end
set(gca, 'ZDir', 'reverse');
% Add north arrow
% Add north arrow pointing north (positive y)
quiver3(3, -3, 1, 0, 1, 0, 'k', 'LineWidth', 2, 'MaxHeadSize', 0.5); % Start at (3, -3, 1), point north
text(3, -2, 1, 'N', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k'); % Adjust text position
% Distance calculations
Z_pred = poly33_eval(pfit, x, y);
signed_distances = z - Z_pred;
absolute_distances = abs(signed_distances);
fprintf('  distance to surface: median %.4f km, 90th pct %.4f km\n', ...
    median(absolute_distances), prctile(absolute_distances, 90));
fprintf('    to 2021 %.4f km, 2022-2026 %.4f km\n', ...
    median(absolute_distances(on <  date_EXT)), ...
    median(absolute_distances(on >= date_EXT)));
  % Flip depth axis: depth increases downward

axis equal;
zlim([0.8 2.5]);  % ✅ Positive depth range
set(gca,'fontsize',12);
text(-0.7, ...
         -5, ...
         '(a)', 'FontWeight', 'bold', 'FontSize', 12, ...
         'BackgroundColor', 'w', 'Margin', 1, ...
         'VerticalAlignment', 'top', 'EdgeColor', 'none');
% --- Subplot (b): Distance Distribution ---
subplot(2,2,2);
histogram(absolute_distances, 'FaceColor', 'blue', 'EdgeColor', 'black', 'BinWidth', 0.05);
xlabel('Absolute Distance to Surface (km)');
ylabel('Count');
title('Distance Distribution');
hold on;
median_dist = median(absolute_distances);
percentile_90 = prctile(absolute_distances, 90);
xline(median_dist, 'k--', ['Median: ', num2str(median_dist, '%.3f')], 'LabelVerticalAlignment', 'top', 'LineWidth', 2);
xline(percentile_90, 'k--', ['90%: ', num2str(percentile_90, '%.3f')], 'LabelVerticalAlignment', 'top', 'LineWidth', 2);
xlim([0 1]);

% --- Compute Grids ---
x_edges = floor(min(x)*5)/5 : 0.2 : ceil(max(x)*5)/5;
y_edges = floor(min(y)*5)/5 : 0.2 : ceil(max(y)*5)/5;
[~,~,xBin] = histcounts(x, x_edges);
[~,~,yBin] = histcounts(y, y_edges);
mean_dists = nan(length(y_edges)-1, length(x_edges)-1);
densities = zeros(size(mean_dists));
for i = 1:max(xBin)
    for j = 1:max(yBin)
        mask = (xBin == i) & (yBin == j);
        if sum(mask) > 0
            mean_dists(j,i) = mean(signed_distances(mask));
            densities(j,i) = sum(mask);
        end
    end
end
[Xg, Yg] = meshgrid(x_edges(1:end-1)+0.1, y_edges(1:end-1)+0.1);

% Custom colormap
red = [1 0 0]; white = [1 1 1]; blue = [0 0 1];
cmap_positive = [linspace(white(1), red(1), 32);
                 linspace(white(2), red(2), 32);
                 linspace(white(3), red(3), 32)]';
cmap_negative = [linspace(blue(1), white(1), 32);
                 linspace(blue(2), white(2), 32);
                 linspace(blue(3), white(3), 32)]';
cmap = [cmap_negative; cmap_positive];
set(gca,'fontsize',12);
text(min(xlim) + 0.01 * range(xlim), ...
         max(ylim) - 0.01 * range(ylim), ...
         '(b)', 'FontWeight', 'bold', 'FontSize', 12, ...
         'BackgroundColor', 'w', 'Margin', 1, ...
         'VerticalAlignment', 'top', 'EdgeColor', 'none');
% --- Subplot (c): Mean Signed Distances ---
subplot(2,2,3);
pcolor(Xg, Yg, mean_dists); shading flat;
colormap(gca, cmap);
caxis([-0.4 0.4]);
cb = colorbar('eastoutside'); cb.Label.String = 'Distance (km)';
title('Density Plot of Mean Distances');
xlabel('x (km)'); ylabel('y (km)');
hold on;
contour_levels = 0.6:0.3:2.4;  % ✅ Positive contour levels
[C, h] = contour(X, Y, Z, contour_levels, 'LineWidth', 1.5, ...
                 'LineColor', [0.5 0.5 0.5], 'ShowText', 'on');  % ✅ Gray contours
clabel(C, h, 'FontSize', 10, 'Color', 'k');
hold on;
scatter3(x, y, z, 2, 'k', 'filled','MarkerFaceAlpha', 0.5);
axis equal; ylim([-4 -2.5]);
set(gca,'fontsize',12);
text(min(xlim) + 0.02 * range(xlim), ...
         max(ylim) - 0.01 * range(ylim), ...
         '(c)', 'FontWeight', 'bold', 'FontSize', 12, ...
         'BackgroundColor', 'w', 'Margin', 1, ...
         'VerticalAlignment', 'top', 'EdgeColor', 'none');
% --- Subplot (d): Event Density ---
subplot(2,2,4);
pcolor(Xg, Yg, densities); shading flat;
colormap(gca, flipud(copper));
cb = colorbar('eastoutside'); cb.Label.String = 'Count';
title('Event Density');
xlabel('x (km)'); ylabel('y (km)');
hold on;
[C, h] = contour(X, Y, Z, contour_levels, 'LineWidth', 1.5, ...
                 'LineColor', [0.5 0.5 0.5], 'ShowText', 'on');  % ✅ Gray contours
clabel(C, h, 'FontSize', 10, 'Color', 'k');
axis equal; ylim([-4 -2.5]);
set(gca,'fontsize',12);
text(min(xlim) + 0.02 * range(xlim), ...
         max(ylim) - 0.01 * range(ylim), ...
         '(d)', 'FontWeight', 'bold', 'FontSize', 12, ...
         'BackgroundColor', 'w', 'Margin', 1, ...
         'VerticalAlignment', 'top', 'EdgeColor', 'none');
%% Export
outFile = fullfile(root, '03-output-graphics', 'FigureS34_ID_fitting_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ---------------------------------------------------------------- local fns
function Z = poly33_eval(p, x, y)
Z = p(1) + p(2)*x + p(3)*y + p(4)*x.^2 + p(5)*x.*y + p(6)*y.^2 + ...
    p(7)*x.^3 + p(8)*x.^2.*y + p(9)*x.*y.^2 + p(10)*y.^3;
end
