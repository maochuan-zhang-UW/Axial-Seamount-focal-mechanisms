% Figure S29 PRINT VERSION WITH CALDERA RIM
%
% Identical to FigureS29_westSeismicityDensity_ext2026_print.m (left untouched)
% except that every map panel (a)-(j) also shows the caldera rim (black line),
% as in FigureS29c_IDSeismicityDensity_fissures_print.m (Figure S36).
% Output: 03-output-graphics/FigureS29_westSeismicityDensity_ext2026_rim_print.png
%
% ---- print-version header ----
%% Figure S29 PRINT VERSION -- compact layout for the supporting information
%
% Same data and calculations as FigureS29_westSeismicityDensity_ext2026.m (left
% untouched). Layout only:
%   * drawn at final printed size (17 cm wide), fonts >= 7 pt at that size
%   * panel titles are the date range only
%   * MJ03B / MJ03F uplift and seismic slip moved into a small box at the top
%     of each map
%   * the explanatory note under the figure removed (it belongs in the caption)
%   * tight 2x5 tile spacing, map aspect true to geography
%   * a third row, (k): MJ03B/MJ03F uplift and monthly west-wall earthquake
%     counts through time, with the (a)-(j) intervals marked
% Output: 03-output-graphics/FigureS29_westSeismicityDensity_ext2026_print.png
%
% ---- original header ----
%% Figure S29, extended to 2026 -- west wall seismicity density, equal-count slices
%
% Ten equal-count slices in a 2x5 layout, in place of the published six in
% 2x3, and grid cells with fewer than MIN_COUNT events left blank. Same map box, same 40x40 grid, same colormap, same titles
% and labels as FigureS29_westSeismicityDensity.m, with updated dates and
% MJ03B uplift labels using 10-day means at each boundary (as in S29c).
%
% Input choice. The published script uses Felix_AF from X_WestFM.mat: 13,734
% events, the whole After period, and caldera-wide (lat 45.912-45.996, lon
% -130.041 to -129.954), not west-wall only. The west wall restriction happens
% at display time through the axis limits, while the equal-count slice
% boundaries are computed over the entire After catalogue. The analogue in the
% merged data is therefore E_Po_ALL_RT2026AGUV2.mat, the located-event
% catalogue, not F_Cl_Merge.mat, which holds only clustered events.
%
% For reference, over the published period and the same footprint E_Po_ALL
% gives 16,417 events against Felix_AF's 13,734, so the two catalogues do not
% match event for event even before 2022.
%
% What changes in the figure. The slices each hold the same number of
% earthquakes, so extending the record moves every interval boundary. The
% published slices spanned 2015-2021; with 2022-2026 included the equal-count
% slices compress towards the 2024-2025 surge. The date ranges
% printed in the panel titles are the result, and they are the point of the
% figure rather than a side effect.
%
% Output: 03-output-graphics/FigureS29_westSeismicityDensity_ext2026.png

clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));

date_BF  = datenum(2015, 4, 24, 8, 0, 0);
date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);   % reporting split only

% Grid cells holding fewer than this many earthquakes are left blank, so the
% maps show concentrations rather than isolated events. The published script
% blanked only empty cells (MIN_COUNT = 1).
MIN_COUNT = 2;

%% Load the merged located-event catalogue
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
fprintf('  %d events, %s to %s\n', numel(Felix), ...
    datestr(min([Felix.on]), 'yyyy-mm-dd'), ...
    datestr(max([Felix.on]), 'yyyy-mm-dd'));

FIG_W_CM = 17;  FIG_H_CM = 16.5;
figure('Units', 'centimeters', 'Position', [2 2 FIG_W_CM FIG_H_CM], 'Color', 'white', ...
    'InvertHardcopy', 'off');
% Outer layout: maps (2 grid rows) above the time series (1 row). The maps sit
% in a nested 2x5 layout so their colorbar spans the maps only.
tlOut = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
tl = tiledlayout(tlOut, 2, 5, 'TileSpacing', 'compact', 'Padding', 'none');
tl.Layout.Tile = 1;  tl.Layout.TileSpan = [2 1];
FS_TICK = 7;  FS_TITLE = 7;  FS_BOX = 6;  FS_LABEL = 8;  FS_PANEL = 8;

lat_min = 45.934; lat_max = 45.95;
lon_min = -130.027; lon_max = -130.009;
xEdges = linspace(lon_min, lon_max, 40);
yEdges = linspace(lat_min, lat_max, 40);

% Caldera rim (Chadwick), densified and clipped at the data edge lat_max so it
% stays out of the uplift/slip box in the headroom above
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);   % axial_calderaRim, as on FM_buildpath3's path
axial_calderaRim;   % defines calderaRim (lon, lat)
tRim = linspace(1, size(calderaRim, 1), 50 * size(calderaRim, 1));
rimXY = interp1(1:size(calderaRim, 1), calderaRim, tRim');
rimXY(rimXY(:, 2) > lat_max, :) = NaN;

maxDensity = 0;

% After period, sorted by time
indEv = find([Felix.on] >= date_DR);
Felix_filtered = Felix(indEv);
clear Felix
event_count = length(Felix_filtered);
[~, sort_idx] = sort([Felix_filtered.on]);
Felix_filtered = Felix_filtered(sort_idx);

fprintf('  After period: %d events (to 2021: %d, 2022-2026: %d)\n', ...
    event_count, sum([Felix_filtered.on] < date_EXT), ...
    sum([Felix_filtered.on] >= date_EXT));

events_per_slice = ceil(event_count / 10);
slice_indices = arrayfun(@(x) x:min(x+events_per_slice-1, event_count), ...
    1:events_per_slice:event_count, 'UniformOutput', false);

% MJ03B is unavailable before its August 2017 installation; missing
% boundary windows remain unavailable, with no extrapolation.
starts = cellfun(@(idx) Felix_filtered(idx(1)).on, slice_indices);
ends = cellfun(@(idx) Felix_filtered(idx(end)).on, slice_indices);
[upliftLabels, inflationTable, referenceTable] = density_interval_uplift(root, 'MJ03B', starts, ends, 'MJ03F');

[slipLabels, slipTable] = density_interval_seismic_slip(root, starts, ends);

% --- Check number of events in each slice ---
fprintf('\nSlice distribution check:\n');
for i = 1:length(slice_indices)
    fprintf('Slice %2d: %5d events (%s to %s)\n', i, ...
        length(slice_indices{i}), ...
        datestr(Felix_filtered(slice_indices{i}(1)).on, 'yyyy-mm-dd'), ...
        datestr(Felix_filtered(slice_indices{i}(end)).on, 'yyyy-mm-dd'));
end
fprintf('Total events = %d\n', event_count);

for slice = 1:length(slice_indices)
    slice_filter = slice_indices{slice};
    Felix_slice = Felix_filtered(slice_filter);
    [xn, yn] = deal([Felix_slice.lon], [Felix_slice.lat]);
    if ~isempty(xn) && ~isempty(yn)
        N = histcounts2(xn, yn, xEdges, yEdges);
        N(N < MIN_COUNT) = NaN;
        maxDensity = max(maxDensity, max(N(:)));
    end
end

frontlabel = {'(a)', '(b)', '(c)', '(d)', '(e)', ...
              '(f)', '(g)', '(h)', '(i)', '(j)'};

for slice = 1:length(slice_indices)
    ax = nexttile(tl, slice);
    slice_filter = slice_indices{slice};
    Felix_slice = Felix_filtered(slice_filter);
    [xn, yn] = deal([Felix_slice.lon], [Felix_slice.lat]);
    if ~isempty(xn) && ~isempty(yn)
        N = histcounts2(xn, yn, xEdges, yEdges);
        N(N < MIN_COUNT) = NaN;
        imagesc(ax, xEdges, yEdges, N', 'AlphaData', ~isnan(N'));
    end
    hold(ax, 'on');
    axis(ax, 'xy');
    % Blank headroom above the 45.95 data edge holds the uplift/slip box, so it
    % covers no data; the grid itself is unchanged.
    lat_top = lat_max + 0.0036;
    axis(ax, [lon_min lon_max lat_min lat_top]);
    plot(ax, [lon_min lon_max], [lat_max lat_max], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.4);
    plot(ax, rimXY(:,1), rimXY(:,2), '-', 'Color', 'k', 'LineWidth', 1.2);   % caldera rim
    axis(ax, [lon_min lon_max lat_min lat_top]);
    % true geographic aspect (1 deg lon = cos(lat) deg lat)
    pbaspect(ax, [(lon_max - lon_min) * cosd(mean([lat_min lat_max])), lat_top - lat_min, 1]);
    grid(ax, 'on');
    set(ax, 'FontSize', FS_TICK, 'XTick', [-130.025 -130.02 -130.015 -130.01], ...
        'XTickLabel', {'', '-130.02', '', '-130.01'}, 'XTickLabelRotation', 0, ...
        'YTick', 45.934:0.004:45.95, 'TickLength', [0.02 0.02]);
    if slice == 1 || slice == 6
        ylabel(ax, 'Latitude (°)', 'FontSize', FS_LABEL);
    else
        set(ax, 'YTickLabel', []);
    end
    if slice >= 6
        xlabel(ax, 'Longitude (°)', 'FontSize', FS_LABEL);
    end

    % Title: the date range only
    title(ax, {datestr(starts(slice), 'yyyy-mm-dd'), ['to ' datestr(ends(slice), 'yyyy-mm-dd')]}, ...
        'FontSize', FS_TITLE, 'FontWeight', 'bold');

    % Uplift and slip in a compact box at the top right of the map
    up = regexprep(upliftLabels{slice}, ' uplift:', '');      % "MJ03B +0.14 m" ...
    up = regexprep(up, 'no data', 'n/a');
    sl = regexprep(slipLabels{slice}, 'Seismic slip:', 'Slip');
    boxTxt = strsplit(sprintf('%s\n%s', up, sl), newline);
    text(ax, lon_max - 0.0003, lat_top - 0.0002, boxTxt, ...
        'FontSize', FS_BOX, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'BackgroundColor', 'w', 'EdgeColor', [0.6 0.6 0.6], 'Margin', 1, 'LineWidth', 0.4);

    text(ax, lon_min + 0.0004, lat_top - 0.0002, frontlabel{slice}, ...
        'FontWeight', 'bold', 'FontSize', FS_PANEL, ...
        'BackgroundColor', 'w', 'Margin', 0.5, ...
        'VerticalAlignment', 'top', 'EdgeColor', 'none');
    colormap(ax, flipud(copper));
end

fprintf('\nSlice diagnostics:\n');
for i = 1:length(slice_indices)
    idx = slice_indices{i};
    t1 = Felix_filtered(idx(1)).on;
    t2 = Felix_filtered(idx(end)).on;
    inBox = sum([Felix_filtered(idx).lon] >= lon_min & ...
                [Felix_filtered(idx).lon] <= lon_max & ...
                [Felix_filtered(idx).lat] >= lat_min & ...
                [Felix_filtered(idx).lat] <= lat_max);
    fprintf('Slice %2d: %5d events  %s -> %s  (%d in the west-wall box)\n', ...
        i, length(idx), datestr(t1, 'yyyy-mm-dd'), datestr(t2, 'yyyy-mm-dd'), ...
        inBox);
end

% Shared colorbar beside the two map rows only (placed after the time series)
axMapLast = ax;

%% (k) Uplift at MJ03B and MJ03F with the west-wall earthquake count, with the
% ten slice intervals of (a)-(j) marked. Elevation = -relative depth, daily
% means, each station zeroed at its first sample after 2015-05-19 (MJ03B was
% installed in August 2017). Right axis: cumulative count of events in the map box.
axK = nexttile(tlOut, 3);  hold(axK, 'on');  box(axK, 'on');
M = load(fullfile(root, '02-data', 'BOTPT_DEF_B_D_E_F_2015_2026.mat'), 'all_dates', 'rel_depth');
tA = datetime(date_DR, 'ConvertFrom', 'datenum');  tB = datetime(ends(end), 'ConvertFrom', 'datenum');
% Cumulative earthquake count in the map box (right axis), as a gradual line
inBoxAll = [Felix_filtered.lon] >= lon_min & [Felix_filtered.lon] <= lon_max & ...
           [Felix_filtered.lat] >= lat_min & [Felix_filtered.lat] <= lat_max;
tEq = sort(datetime([Felix_filtered(inBoxAll).on], 'ConvertFrom', 'datenum'));
yyaxis(axK, 'right');
hC = plot(axK, tEq, (1:numel(tEq))', '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.2);
ylabel(axK, 'Cumulative earthquakes', 'FontSize', FS_LABEL);
axK.YAxis(2).Color = [0.25 0.25 0.25];
ylim(axK, [0 1.18*numel(tEq)]);
yyaxis(axK, 'left');
stCol = struct('MJ03B', [0.49 0.18 0.56], 'MJ03F', [0.47 0.67 0.19]);
hL = gobjects(0);  lab = {};
for st = {'MJ03B', 'MJ03F'}
    t = M.all_dates.(st{1})(:);  z = M.rel_depth.(st{1})(:);
    keep = t >= tA & t <= tB & isfinite(z);
    t = t(keep);  z = z(keep);
    TT = retime(timetable(t, -z), 'daily', 'mean');
    e = TT.Var1;
    % drop isolated daily glitches (> 0.15 m from a 15-day running median)
    e(abs(e - movmedian(e, 15, 'omitnan')) > 0.15) = NaN;
    e = e - e(find(isfinite(e), 1));
    hL(end+1) = plot(axK, TT.t, e, '-', 'Color', stCol.(st{1}), 'LineWidth', 1); %#ok<AGROW>
    lab{end+1} = st{1}; %#ok<AGROW>
end
ylabel(axK, 'Uplift (m)', 'FontSize', FS_LABEL);
axK.YAxis(1).Color = 'k';
yl = ylim(axK);  yTop = yl(2) + 0.18*diff(yl);  ylim(axK, [yl(1) yTop]);
% slice boundaries and labels (a)-(j)
for k = 1:numel(starts)
    xline(axK, datetime(starts(k), 'ConvertFrom', 'datenum'), ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    tm = datetime((starts(k) + ends(k))/2, 'ConvertFrom', 'datenum');
    text(axK, tm, yTop - 0.03*(yTop - yl(1)), char('a' + k - 1), 'FontSize', FS_TICK, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
xlim(axK, [tA tB]);
set(axK, 'FontSize', FS_TICK, 'TickLength', [0.006 0.006]);
legend(axK, [hL hC], [lab {'Cumulative earthquakes'}], 'Location', 'west', 'FontSize', FS_TICK, 'Box', 'off');
text(axK, 0.005, 0.97, '(k)', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', FS_PANEL, ...
    'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 0.5);
xlabel(axK, 'Date', 'FontSize', FS_LABEL);

% Shared colorbar on the right of the two map rows
c = colorbar(axMapLast);
c.Layout.Tile = 'east';   % east of the nested map layout: map rows only
c.Label.String = 'Earthquakes per cell';
c.Label.FontSize = FS_LABEL;  c.FontSize = FS_TICK;

% Calculation provenance kept in the figure's UserData (the on-figure note is
% now in the caption).
set(gcf, 'UserData', struct('Inflation', inflationTable, 'Reference', referenceTable, 'Slip', slipTable, ...
    'Source', 'BOTPT_DEF_B_D_E_F_2015_2026.mat', ...
    'Method', 'Start minus end mean depth; each window starts on the boundary date and lasts 10 days.'));

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS29_westSeismicityDensity_ext2026_rim_print.png');
exportgraphics(gcf, outFile, 'Resolution', 600, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
