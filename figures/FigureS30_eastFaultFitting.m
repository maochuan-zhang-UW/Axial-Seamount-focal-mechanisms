%% Figure S30, extended to 2026 -- east wall fault surface
%
% Same two panels, same box, same surface masking, same view angles, colour
% limits, contour levels, north arrow and labels as FigureS30_eastFaultFitting.m.
% Two changes, both necessary:
%
%  1. The hypocentres come from E_Po_ALL_RT2026AGUV2.mat (2015-01-22 to
%     2026-03-27) rather than East_Felix_06_Dis.mat (28,400 events, to 2021).
%     E_Po_ALL is the right analogue: East_Felix_06_Dis holds only
%     ID/on/lon/lat/depth/SP_All/Dis/SignedDis, i.e. located events rather than
%     clustered ones, and over the published period the same box selects 30,646
%     events from E_Po_ALL against its 28,400.
%
%  2. The surface is NOT refitted. It is held at the published coefficients,
%     taken verbatim from the S30 caption, so this figure keeps the published
%     fault surface and only adds events. Like the west wall in S25-S27, that
%     makes the figure answer a useful question: how well does the published
%     east-wall surface describe four more years of seismicity? The residuals
%     printed below, split at 2022, are the answer.
%
%     The published script refits on every run with
%     fit([y z], x, 'poly33', 'Robust', 'LAR') and differentiate() from the
%     Curve Fitting Toolbox, which is licensed on this machine but NOT
%     installed, so neither function exists here. That is moot while the
%     surface is held fixed: poly33_eval() evaluates the published polynomial
%     and poly33_grad() gives its analytic derivatives for the dip angle.
%
%     The published coefficients were checked to be reproducible before being
%     hard-coded. An iteratively reweighted least squares fit, which is what
%     'Robust','LAR' does, run on the published East_Felix_06_Dis events gives
%       0.2264 -1.1367y -1.0554z -0.1492y2 -0.7940yz -0.3650z2
%              -0.0060y3 -0.0744y2z -0.2211yz2 -0.1176z3
%     against the caption's
%       0.2272 -1.1350y -1.0560z -0.1485y2 -0.7921yz -0.3668z2
%              -0.005934y3 -0.07406y2z -0.2207yz2 -0.1184z3
%     a maximum coefficient difference of 0.0019. So the caption equation and
%     the script's own method agree, and the caption needs no change.
%
% The published line distances1 = abs([Felix.Dis]) is dropped: it is never used
% in this figure, and E_Po_ALL carries no Dis field. S31 and S32 recompute it.
%
% Output: 03-output-graphics/FigureS30_eastFaultFitting_ext2026.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT = datenum(2022, 1, 1);   % reporting split only

%% Load data
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
fprintf('  %d events, %s to %s\n', numel(Felix), ...
    datestr(min([Felix.on]), 'yyyy-mm-dd'), ...
    datestr(max([Felix.on]), 'yyyy-mm-dd'));
Po_Clu = Felix; clear Felix;

% Latitude and longitude bounds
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

fprintf('  east-wall box: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    numel(x), sum(on < date_EXT), sum(on >= date_EXT));

%% Surface: the published fit, held fixed
% Coefficients verbatim from the published S30 caption, in MATLAB poly33 order
% p00, p10, p01, p20, p11, p02, p30, p21, p12, p03
p = [0.2272, -1.1350, -1.0560, -0.1485, -0.7921, -0.3668, ...
     -0.005934, -0.07406, -0.2207, -0.1184];

dataX = x(:); dataY = y(:); dataZ = z(:);

fprintf(['\nSurface held at the published S30 caption equation:\n' ...
    '  x = %.4f %+.4fy %+.4fz %+.4fy^2 %+.4fyz %+.4fz^2 ' ...
    '%+.6fy^3 %+.5fy^2z %+.4fyz^2 %+.4fz^3\n\n'], p);
resid = dataX - poly33_eval(p, dataY, dataZ);
fprintf('  median |residual| = %.4f km over %d events\n', ...
    median(abs(resid)), numel(resid));
fprintf('    to 2021 %.4f km, 2022-2026 %.4f km\n', ...
    median(abs(resid(on(:) <  date_EXT))), ...
    median(abs(resid(on(:) >= date_EXT))));

yRange = linspace(min(y), max(y), 200);
zRange = linspace(min(z), max(z), 200);
[YGrid, ZGrid] = meshgrid(yRange, zRange);
XGrid = poly33_eval(p, YGrid, ZGrid);

% Masking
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

%% Figure: Surface and Dip Angle
figure('Position', [100 100 1072 537], 'Color', 'white', ...
    'InvertHardcopy', 'off');
t = tiledlayout(1,2, 'TileSpacing', 'tight', 'Padding', 'compact');

% Subplot 1: Surface Visualization
subplot(1,2,1);
surf(XGrid, YGrid, ZGrid, 'EdgeColor', 'none', 'FaceAlpha', 0.8);
hold on;
scatter3(dataX, dataY, dataZ, 2, 'k', 'filled');
axial_calderaRim;
[calderaRim(:,2), calderaRim(:,1)] = ...
    latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));
plot3(calderaRim(:,2), calderaRim(:,1), zeros(size(calderaRim(:,1))), ...
    'k', 'LineWidth', 3);
hold on;
quiver3(2.5, 1, -0.2, 0, 0.5, 0, 'k', 'LineWidth', 2, 'MaxHeadSize', 0.5);
text(2.6, 1.2, -0.2, 'N', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');

colormap(jet);
cb = colorbar('east'); cb.Label.String = 'Depth (km)';
cb.Position = [0.5 0.25 0.02 0.5];
xlabel('x (km)'); ylabel('y (km)'); zlabel('Depth (km)');
title('Surface Fitting in East Wall');
axis equal; zlim([-2.2 0]); axis([0.75 2.75 -2.6 1.6]); view(46, 81); grid on;
set(gca, 'fontSize', 12);
text(min(xlim) + 0.02 * range(xlim), min(ylim) - 0.01 * range(ylim), ...
    '(a)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
set(gca, 'fontsize', 12);

% Subplot 2: Dip Angle
subplot(1,2,2);
[dx_dy, dx_dz] = poly33_grad(p, YGrid, ZGrid);
dx_dz = -dx_dz;
dip_angle = 90 - atand(sqrt(dx_dy.^2 + dx_dz.^2));

% Trim the surface above the seafloor. z = -depth, so depth < 0 is z > 0.
% The published catalogue bottomed out at depth +0.001 km so this never
% arose; the merged catalogue reaches -0.470 km, which extends the fitted
% surface above the seafloor. That part is not physical, so it is dropped
% here. (Panel (a) still shows it -- say the word and it goes there too.)
above = ZGrid > 0;
XGrid_b = XGrid; YGrid_b = YGrid; ZGrid_b = ZGrid; dip_b = dip_angle;
XGrid_b(above) = NaN; YGrid_b(above) = NaN;
ZGrid_b(above) = NaN; dip_b(above) = NaN;
fprintf('  panel (b): %d of %d surface nodes trimmed for depth < 0\n', ...
    sum(above(:)), numel(above));

surf(XGrid_b, YGrid_b, ZGrid_b, dip_b, 'EdgeColor', 'none');
hold on;
contour_levels = 0:0.3:2.4;
plot3(calderaRim(:,2), calderaRim(:,1), zeros(size(calderaRim(:,1))), ...
    'k', 'LineWidth', 3);
hold on;
cb = colorbar('eastoutside'); cb.Label.String = 'Dip Angle (°)';
caxis([30 75]);
xlabel('x (km)'); ylabel('y (km)'); zlabel('Depth (km)');
title('Dip Angle of Fault Surface');
view(0, 90);
hold on;
scatter3(dataX, dataY, dataZ, 2, 'k', 'filled');

% Depth contours drawn last and lifted above every other object, so the
% labels sit on top of the hypocentre dots rather than under them. White and
% bold to read against the dip-angle colours and the black dots.
[C, h] = contour(XGrid_b, YGrid_b, -ZGrid_b, contour_levels, 'LineWidth', 1, ...
    'color', [0.5,0.5,0.5]);
h.ContourZLevel = 1;   % just above the shallowest data, keeps the z-range tight
tl = clabel(C, h, 'FontSize', 10, 'Color', 'w', 'FontWeight', 'bold');
set(tl, 'Color', 'w', 'FontWeight', 'bold');

axis equal; axis([0.75 2.75 -2.6 1.6]);
grid on;
text(min(xlim) + 0.02 * range(xlim), max(ylim) - 0.01 * range(ylim), ...
    '(b)', 'FontWeight', 'bold', 'FontSize', 12, ...
    'BackgroundColor', 'w', 'Margin', 1, ...
    'VerticalAlignment', 'top', 'EdgeColor', 'none');
set(gca, 'fontsize', 12);

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS30_eastFaultFitting_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);


%% ---------------------------------------------------------------- local fns
function X = poly33_eval(p, y, z)
X = p(1) + p(2)*y + p(3)*z + p(4)*y.^2 + p(5)*y.*z + p(6)*z.^2 + ...
    p(7)*y.^3 + p(8)*y.^2.*z + p(9)*y.*z.^2 + p(10)*z.^3;
end

function [dxdy, dxdz] = poly33_grad(p, y, z)
% Analytic partial derivatives, the stand-in for differentiate(sf, y, z)
dxdy = p(2) + 2*p(4)*y + p(5)*z + 3*p(7)*y.^2 + 2*p(8)*y.*z + p(9)*z.^2;
dxdz = p(3) + p(5)*y + 2*p(6)*z + p(8)*y.^2 + 2*p(9)*y.*z + 3*p(10)*z.^2;
end
