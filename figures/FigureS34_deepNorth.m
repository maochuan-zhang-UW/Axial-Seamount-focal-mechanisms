%% Figure S33, extended to 2026 -- Deep North region
%
% Same five panels, same box, same contour levels, colours, markers, 0.4 km
% distance cut, 30-event running mean and labels as FigureS33_deepNorth.m.
% Two changes, matching FigureS30-S32_ext2026:
%
%  1. The hypocentres come from E_Po_ALL_RT2026AGUV2.mat (2015-01-22 to
%     2026-03-27) rather than East_Felix_06.mat, whose Felix_filtered2 gives
%     exactly the same 28,400 events in this box as East_Felix_06_Dis.mat.
%
%  2. The surface is NOT refitted. It is held at the published S30 caption
%     coefficients, so the figure keeps the published fault surface and only
%     adds events. The published script refits with fit(...,'poly33',
%     'Robust','LAR'), which needs the Curve Fitting Toolbox; that is licensed
%     on this machine but not installed, so poly33_eval() evaluates the
%     published polynomial instead.
%
% Note on the distance measure. The published script computes
%     signed_distances = dataX - sf(dataY, dataZ)
% i.e. the horizontal offset in x, while the caption calls it the "signed
% perpendicular distance". Those differ by a factor sqrt(1 + fy^2 + fz^2),
% which reaches about 1.9 on the steepest part of this surface. The script's
% definition is kept here, unchanged, because it is what produced the
% published figure -- but the caption wording should be reconciled with it.
%
% Panel (e) now runs to 2026-03-27 instead of ending in December 2021, which
% is the substance of the extension: it is the record against which the
% published east-wall surface is tested.
%
% Deep North selection. The published selector is depth >= 1 km and
% lon < -129.992. A y >= -0.5 km cut is added so the region excludes the
% southern stragglers the published selector picks up. This changes which
% events are coloured in (a)-(c) and which drive (d)-(e); the grey context
% dots are unaffected.
%
% Output: 03-output-graphics/FigureS33_deepNorth_ext2026.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT = datenum(2022, 1, 1);   % reporting split only

% Published S30 surface, MATLAB poly33 order
% p00, p10, p01, p20, p11, p02, p30, p21, p12, p03
% named pfit, not p: the top-row panel loop below uses p as its counter
pfit = [0.2272, -1.1350, -1.0560, -0.1485, -0.7921, -0.3668, ...
        -0.005934, -0.07406, -0.2207, -0.1184];

% =========================
% Load data
% =========================
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
Po_Clu = Felix; clear Felix;

% =========================
% Spatial filters
% =========================
lat_min = 45.93; lat_max = 45.97;
lon_min = -130.00; lon_max = -129.975;

Po_Clu([Po_Clu.lat] < lat_min | [Po_Clu.lat] > lat_max) = [];
Po_Clu([Po_Clu.lon] < lon_min | [Po_Clu.lon] > lon_max | [Po_Clu.depth] > 2.5) = [];
Felix = Po_Clu; clear Po_Clu

% =========================
% Convert coordinates & time
% =========================
lon = [Felix.lon];
lat = [Felix.lat];
[x, y] = latlon2xy_no_rotate(lat, lon);
z = -[Felix.depth];
all_dates = [Felix.on]; % datenum

% =========================
% Define time periods
% =========================
date_BF = datenum(2015, 4, 24, 8, 0, 0); % Before/During boundary
date_DR = datenum(2015, 5, 19);          % During/After boundary
before_all = all_dates < date_BF;
during_all = (all_dates >= date_BF) & (all_dates < date_DR);
after_all  = all_dates >= date_DR;
periods = {before_all, during_all, after_all};
period_names = {'Before', 'During', 'After'};
colors  = {'b', 'r', 'g'};
markers = {'o', 'o', 'o'};

% =========================
% Improved Surface Fitting
% =========================
dataX = x(:);
dataY = y(:);
dataZ = z(:);
fprintf('  east-wall box: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    numel(dataX), sum(all_dates < date_EXT), sum(all_dates >= date_EXT));

% Smooth grid for contour visualization
yRange = linspace(min(y), max(y), 200);
zRange = linspace(min(z), max(z), 200);
[YGrid, ZGrid] = meshgrid(yRange, zRange);
XGrid = poly33_eval(pfit, YGrid, ZGrid);

% =========================
% Mask for display
% =========================
P1 = [1.65, -1.5, -0.1];
P2 = [2.12, -2.74, -0.94];
x1 = P1(1); y1 = P1(2); z1 = P1(3);
x2 = P2(1); y2 = P2(2); z2 = P2(3);
dx = x2 - x1; dy = y2 - y1; dz = z2 - z1;
deltaY = 25;
t = (XGrid - x1) / dx;
valid_t = t >= 0 & t <= 1 & ~isnan(t);
Y_expected = y1 + t .* dy;
Z_expected = z1 + t .* dz;
mask_line = valid_t & abs(YGrid - Y_expected) < deltaY & ZGrid > Z_expected;
mask = ((YGrid < -2.5) & (ZGrid > -0.8) | XGrid < 0.75) | (XGrid > 2.75) | mask_line | (YGrid < -2.2) & (ZGrid > -0.5);
XGrid(mask) = NaN;

% =========================
% Deep North selector
% =========================
% Deep North selector. The published definition is depth >= 1 km and
% lon < -129.992; the y >= -0.5 km cut is added here to drop the southern
% stragglers it otherwise picks up, so the selection matches the region the
% figure is about.
Y_CUT = -0.5;
idx_pub  = (-z >= 1) & (lon < -129.992);
idx_deep_north = idx_pub & (y >= Y_CUT);
fprintf('  Deep North: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    sum(idx_deep_north), sum(idx_deep_north & all_dates < date_EXT), ...
    sum(idx_deep_north & all_dates >= date_EXT));
fprintf('    %d dropped by the y >= %.1f km cut\n', ...
    sum(idx_pub & ~(y >= Y_CUT)), Y_CUT);

% =========================
% Labels & figure
% =========================
frontlabel = {'(a)', '(b)', '(c)', '(d)', '(e)'};
figure('Position', [100 100 665 746], 'Color', 'white', 'InvertHardcopy', 'off'); % 2x3 layout

% =========================
% -- TOP ROW: (a)(b)(c)
% =========================
for p = 1:3
    subplot(2, 3, p);
    hold on; grid on; box on;

    contour(XGrid, YGrid, -ZGrid, 2.4:-0.3:0.3, ...
        'LineStyle','-', 'LineColor',[0.5 0.5 0.5], 'LineWidth',1, 'ShowText','on');

    deep_north_idx_period = idx_deep_north & periods{p};
    scatter3(dataX(deep_north_idx_period), dataY(deep_north_idx_period), dataZ(deep_north_idx_period), ...
             5, colors{p}, 'filled', 'Marker', markers{p});

    non_deep_north_idx_period = ~idx_deep_north & periods{p};
    % Grey context dots. The published script draws these at alpha 0.3, but
    % with the merged catalogue each panel carries ~52,000 of them and the
    % transparency forces MATLAB onto its software renderer, which takes over
    % half an hour per figure. The equivalent pre-blended solid grey,
    % 1 - 0.3*(1 - 0.5) = 0.85, looks the same on white and renders in
    % seconds. Restore the alpha form below if you need it exactly.
    scatter3(dataX(non_deep_north_idx_period), dataY(non_deep_north_idx_period), dataZ(non_deep_north_idx_period), ...
             5, [0.85 0.85 0.85], 'filled', 'Marker','o');

    xlabel('x (km)'); ylabel('y (km)'); zlabel('Depth (km)');
    set(gca, 'FontSize',12);
    view(0, 90); axis equal; axis tight;
    zlim([-2.2 0]); axis([0.5 2.75 -2.6 1.6]);
    if p > 1, set(gca, 'YTickLabel', []); end

    axial_calderaRim;
    [calderaRim(:,2), calderaRim(:,1)] = latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));
    plot3(calderaRim(:,2), calderaRim(:,1), zeros(size(calderaRim(:,1))), 'k', 'LineWidth',2);

    text(min(xlim)+0.02*range(xlim), max(ylim)-0.01*range(ylim), frontlabel{p}, ...
        'FontWeight','bold','FontSize',12, 'BackgroundColor','w','Margin',1, ...
        'VerticalAlignment','top','EdgeColor','none');
end

% =========================
% -- BOTTOM ROW: (d)(e)
% =========================
signed_distances = dataX - poly33_eval(pfit, dataY, dataZ);

deep_north_idx        = idx_deep_north;
deep_north_distances  = signed_distances(deep_north_idx);
deep_north_dates_num  = all_dates(deep_north_idx);
deep_north_dates_dt   = datetime(deep_north_dates_num, 'ConvertFrom','datenum');

deep_north_periods = zeros(size(deep_north_dates_num));
deep_north_periods(before_all(deep_north_idx)) = 1;
deep_north_periods(during_all(deep_north_idx)) = 2;
deep_north_periods(after_all(deep_north_idx))  = 3;

[deep_north_dates_dt, sort_idx] = sort(deep_north_dates_dt);
sorted_distances = deep_north_distances(sort_idx);
sorted_periods   = deep_north_periods(sort_idx);

keep_idx = abs(sorted_distances) <= 0.4;
t_all    = deep_north_dates_dt(keep_idx);
d_all    = sorted_distances(keep_idx);
p_all    = sorted_periods(keep_idx);

if ~isempty(d_all)
    y_min = min(d_all)*1.1; y_min = min(y_min,-0.1);
    y_max = max(d_all)*1.1; y_max = max(y_max, 0.1);
else
    y_min = -0.1; y_max = 0.1;
end
t_min_all = min(t_all);
t_max_all = max(t_all);
t_zoom_end = datetime(2015,5,19);

% ---- (d) Before + During ----
% ---- (d) Before + During ----
subplot(2,3,[4 5]); hold on; grid on; box on;
mask_L  = (t_all >= datetime(2015,1,1)) & (t_all <= t_zoom_end);
t_L     = t_all(mask_L);
d_L     = d_all(mask_L);
p_L     = p_all(mask_L);

colors  = {'b','r','g'};
markers = {'o','o','o'};
period_labels = {'Before','During','After'};
hL = gobjects(3,1);
for pp = 1:3
    idxp = p_L == pp;
    if any(idxp)
        hL(pp) = scatter(t_L(idxp), d_L(idxp), 5, colors{pp}, 'filled', 'Marker', markers{pp}, ...
                         'DisplayName', period_labels{pp});
    else
        hL(pp) = scatter(datetime(NaT), NaN, 50, colors{pp}, 'filled', 'Marker', markers{pp}, ...
                         'HandleVisibility','off');
    end
end

% Calculate 30-event mean
[t_blk_L, v_blk_L] = local_block30(d_L, t_L);

% Extend line to axis limits
x_lim_L = [datetime(2015,1,22) t_zoom_end];
if ~isempty(t_blk_L) && length(t_blk_L) >= 2
    % Extrapolate to left edge
    v_left = interp1(t_blk_L, v_blk_L, x_lim_L(1), 'linear', 'extrap');
    % Extend to right edge at t_zoom_end with last value held constant
    t_blk_L_ext = [x_lim_L(1); t_blk_L; x_lim_L(2)];
    v_blk_L_ext = [v_left; v_blk_L; v_blk_L(end)];
    
    hMeanL = plot(t_blk_L_ext, v_blk_L_ext, 'k-', 'LineWidth', 3, 'DisplayName','30-event mean');
    
    % Store the last value for continuity with panel (e)
    v_boundary = v_blk_L(end);
elseif ~isempty(t_blk_L)
    % Only one point, extend horizontally
    v_boundary = v_blk_L(1);
    hMeanL = plot([x_lim_L(1) x_lim_L(2)], [v_boundary v_boundary], 'k-', 'LineWidth', 3, 'DisplayName','30-event mean');
else
    hMeanL = plot(datetime(NaT), NaN, 'k-', 'LineWidth', 3, 'DisplayName','30-event mean');
    v_boundary = 0; % fallback value
end

hZeroL = plot([max(t_min_all, datetime(2015,1,1)) min(t_max_all, t_zoom_end)], [0 0], 'k--', 'LineWidth', 1, 'DisplayName','Zero');

xlabel('Time'); ylabel('Signed Distance (km)');
ylim([y_min y_max]); xlim(x_lim_L);
xtickformat('yyyy-MM'); xtickangle(30);
set(gca,'XMinorTick','on'); grid minor;
text(min(xlim)+0.02*range(xlim), max(ylim)-0.01*range(ylim), frontlabel{4}, ...
    'FontWeight','bold','FontSize',12,'BackgroundColor','w','Margin',1, ...
    'VerticalAlignment','top','EdgeColor','none');
legend([hL(1), hL(2), hMeanL], {'Before','During','30-event mean'}, 'Location','northeast');

% ---- (e) After ----
subplot(2,3,6); hold on; grid on; box on;
mask_R  = (t_all > t_zoom_end);
t_R     = t_all(mask_R);
d_R     = d_all(mask_R);
p_R     = p_all(mask_R);

idxAfter = p_R == 3;
if any(idxAfter)
    hR = scatter(t_R(idxAfter), d_R(idxAfter), 5, colors{3}, 'filled', 'Marker', markers{3}, ...
                 'DisplayName','After');
else
    hR = scatter(datetime(NaT), NaN, 50, colors{3}, 'filled', 'Marker', markers{3}, ...
                 'HandleVisibility','off');
end

% Calculate 30-event mean
[t_blk_R, v_blk_R] = local_block30(d_R, t_R);

% Extend line to axis limits, starting with the boundary value from panel (d)
x_lim_R = [t_zoom_end t_max_all];
if ~isempty(t_blk_R) && length(t_blk_R) >= 2
    % Start from the boundary value, then follow the data, extend to right edge
    v_end = interp1(t_blk_R, v_blk_R, x_lim_R(2), 'linear', 'extrap');
    
    t_blk_R_ext = [x_lim_R(1); t_blk_R; x_lim_R(2)];
    v_blk_R_ext = [v_boundary; v_blk_R; v_end];
    
    hMeanR = plot(t_blk_R_ext, v_blk_R_ext, 'k-', 'LineWidth', 3, 'DisplayName','30-event mean');
elseif ~isempty(t_blk_R)
    % Only one point, connect from boundary
    t_blk_R_ext = [x_lim_R(1); t_blk_R; x_lim_R(2)];
    v_blk_R_ext = [v_boundary; v_blk_R; v_blk_R(end)];
    hMeanR = plot(t_blk_R_ext, v_blk_R_ext, 'k-', 'LineWidth', 3, 'DisplayName','30-event mean');
else
    % No data points, just extend horizontally from boundary
    hMeanR = plot([x_lim_R(1) x_lim_R(2)], [v_boundary v_boundary], 'k-', 'LineWidth', 3, 'DisplayName','30-event mean');
end

hZeroR = plot([max(t_zoom_end, t_min_all) t_max_all], [0 0], 'k--', 'LineWidth', 1, 'DisplayName','Zero');

xlabel('Time');
ylim([y_min y_max]); xlim(x_lim_R);
xtickformat('yyyy'); xtickangle(30);
set(gca,'XMinorTick','on'); grid minor;
set(gca,'YTickLabel',[]);
text(min(xlim)+0.02*range(xlim), max(ylim)-0.01*range(ylim), frontlabel{5}, ...
    'FontWeight','bold','FontSize',12,'BackgroundColor','w','Margin',1, ...
    'VerticalAlignment','top','EdgeColor','none');
legend([hR, hMeanR], {'After','30-event mean'}, 'Location','northeast');
%% Export
outFile = fullfile(root, '03-output-graphics', 'FigureS33_deepNorth_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);

% ================================
% Local helper functions
% ================================
function X = poly33_eval(p, y, z)
X = p(1) + p(2)*y + p(3)*z + p(4)*y.^2 + p(5)*y.*z + p(6)*z.^2 + ...
    p(7)*y.^3 + p(8)*y.^2.*z + p(9)*y.*z.^2 + p(10)*z.^3;
end

function [t_blk, v_blk] = local_block30(vals, times)
    n  = numel(vals);
    ws = 30;
    nb = floor(n/ws);
    if nb < 1
        t_blk = datetime.empty(0,1);
        v_blk = [];
        return;
    end
    t_blk = NaT(nb,1);
    v_blk = zeros(nb,1);
    for i = 1:nb
        s = (i-1)*ws + 1;
        e = i*ws;
        v_blk(i) = mean(vals(s:e));
        mid_idx  = round((s + e)/2);
        t_blk(i) = times(mid_idx);
    end
end
