%% Figure S27, extended to 2026 -- west wall misfit vs x, y and depth
%
% Same three panels, same 0.1 km bin width, same whisker/box/median styling,
% same left-axis limits and same annotations as FigureS27_westFittingXYZ.m.
% The hypocentres come from F_Cl_Merge.mat (2015-01-22 to 2026-03-27) rather
% than the 6,101 events stored in I_fitting_WW02.mat (2015-2021), selected by
% the same rule used in FigureS25_westFaultFitting_ext2026.m: the published
% west-wall bounding box, then events within 0.6 km of the surface.
%
% The fitted surface is NOT refitted -- still the quadratic from the 229
% picked depth-slice points with the +0.156 km offset, exactly as the
% published script computes it. See the header of
% FigureS25_westFaultFitting_ext2026.m for why, and for three inconsistencies
% in the published material that apply here too.
%
% One necessary deviation. The published script places the 'W' and 'E' labels
% in panel (a) at a hard-coded right-axis height of 820 counts, which sat near
% the top of the published bar chart. With 2.2 times the events the bars run
% far higher, so 820 would put the labels near the floor. They are placed at
% the same fractional height of the right axis instead, which reproduces the
% published appearance. Nothing else changed.
%
% Input:  I_fitting_WW_slices.mat (fit_x_y_z), F_Cl_Merge.mat (Po_Clu)
% Output: 03-output-graphics/FigureS27_westFittingXYZ_ext2026.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_EXT  = datenum(2022, 1, 1);   % reporting split only
BOX_LAT   = [45.9303 45.9548];
BOX_LON   = [-130.0270 -130.0090];
BOX_DEP   = [0.009 1.587];
PLANE_CUT = 0.6;

%% --- Load and Prepare Data ---
load(fullfile(root, '01-scripts/AnalyseWest/I_fitting_WW_slices.mat'));
filtered_data = fit_x_y_z(fit_x_y_z(:,2) >= -2.5 & fit_x_y_z(:,2) <= 0, :);
x = filtered_data(:,1); y = filtered_data(:,2); z = filtered_data(:,3);

% Fit quadratic surface: z = a*x^2 + b*y^2 + c*xy + d*x + e*y + f
A = [x.^2, y.^2, x.*y, x, y, ones(size(x))];
coeffs = A \ z;
[a,b,c,d,e,f] = deal(coeffs(1), coeffs(2), coeffs(3), ...
                     coeffs(4), coeffs(5), coeffs(6));
g = 0.156;

%% --- Load the merged catalogue and select the west wall ---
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

z_plane = a*x_felix.^2 + b*y_felix.^2 + c.*x_felix.*y_felix + ...
          d.*x_felix + e.*y_felix + f + g;
dist_signed = depth - z_plane;
fprintf('  signed misfit: median %+.3f km, IQR %.3f km\n', ...
    median(dist_signed), iqr(dist_signed));

%% --- Plot Settings ---
figure('Position', [744 69 1200 400], 'Color', 'w', 'InvertHardcopy', 'off');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
bin_width = 0.1;

vars       = {x_felix, y_felix, depth};
titles     = {'Distance in X Direction', 'Distance in Y Direction', ...
              'Distance in Z Direction'};
xlabels    = {'x (km)', 'y (km)', 'Depth (km)'};
frontlabel = {'(a)', '(b)', '(c)'};

%% --- Each Subplot ---
for k = 1:3
    nexttile;
    var = vars{k};
    edges = floor(min(var)/bin_width)*bin_width : bin_width : ...
            ceil(max(var)/bin_width)*bin_width;
    centers = edges(1:end-1) + bin_width/2;
    counts = zeros(size(centers));

    for i = 1:numel(centers)
        idx = var >= edges(i) & var < edges(i+1);
        counts(i) = sum(idx);
        if any(idx)
            data = dist_signed(idx);
            q1 = prctile(data,25); q3 = prctile(data,75); med = median(data);
            whiskMin = min(data);
            whiskMax = max(data);
            rectangle('Position',[centers(i)-bin_width/4, q1, ...
                bin_width/2, q3-q1], 'EdgeColor','r','LineWidth',1.5);
            hold on;
            plot([centers(i) centers(i)], [whiskMin q1], 'k-', 'LineWidth', 1.2);
            plot([centers(i) centers(i)], [q3 whiskMax], 'k-', 'LineWidth', 1.2);
            plot(centers(i), med, 'r+', 'MarkerSize',8,'LineWidth',1.5);
        end
    end

    xlabel(xlabels{k});
    title(titles{k});
    grid on; ylim([-0.6 0.6]); xlim([min(edges) max(edges)]);

    if k == 2
        plot([-1.17 -1.17], [-0.6 0.6], 'r', 'LineWidth', 2);
        text(-2.6, 0.4,'S','FontSize',12);
        text(-0.1, 0.4,'N','FontSize',12);
    end

    % Overlay bar chart
    yyaxis right
    bar(centers, counts, 'FaceColor', 'b', 'EdgeColor', 'k', ...
        'FaceAlpha', 0.6, 'BarWidth', 1);
    set(gca, 'YColor', 'b');
    if k == 1
        yyaxis left; ylabel('Distance to Surface (km)');
        yyaxis right;
        % published script hard-coded 820, which was ~0.93 of its right-axis
        % top; held at the same fraction so the labels stay where they were
        yTop = max(ylim);
        text(-1.3, 0.93*yTop, 'W', 'FontSize', 12);
        text(-0.1, 0.93*yTop, 'E', 'FontSize', 12);
    elseif k == 3
        ylabel('Number of Events');
    else
        yyaxis left; ylabel('');
        yyaxis right; ylabel('');
    end
    set(gca,'FontSize', 12);
    box on;
    text(min(xlim) + 0.02 * range(xlim), ...
        max(ylim) - 0.01 * range(ylim), ...
        frontlabel{k}, 'FontWeight', 'bold', 'FontSize', 14, ...
        'BackgroundColor', 'w', 'Margin', 1, ...
        'VerticalAlignment', 'top', 'EdgeColor', 'none');
    hold off;
end

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS27_westFittingXYZ_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
