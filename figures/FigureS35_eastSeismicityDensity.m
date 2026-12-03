% Figure S29b (V12 Figure S34) PRINT VERSION WITH CALDERA RIM
%
% Identical to FigureS29b_eastSeismicityDensity_regroup_print.m (left untouched)
% except that every map panel (a)-(j) also shows the caldera rim (black line),
% as in FigureS29c_IDSeismicityDensity_fissures_print.m (Figure S36).
% Output: 03-output-graphics/FigureS29b_eastSeismicityDensity_regroup_rim_print.png
%
% ---- print-version header ----
% Figure S29b PRINT VERSION -- compact layout for the supporting information
%
% Same data and calculations as FigureS29b_eastSeismicityDensity_regroup.m (left untouched). Layout only, as for
% FigureS29_westSeismicityDensity_ext2026_print.m: drawn at final printed size
% (17 cm wide), titles are the date range only, uplift and slip in a small box in blank
% headroom at the top of each map, the explanatory note under the figure
% removed (it belongs in the caption), compact tile spacing, true map aspect.
% Output: 03-output-graphics/FigureS29b_eastSeismicityDensity_regroup_print.png
%
% ---- original header ----
%% East wall seismicity density, equal-count slices -- the east-wall analogue of Figure S29
%
% Ten equal-count slices of the After period in a 2x5 layout, same colormap,
% same MIN_COUNT blanking and the same per-panel independent colour scaling as
% FigureS29_westSeismicityDensity_ext2026.m, which is left untouched.
%
% Provisional name only: it follows Figure S29 in the supplement, but inserting
% it there renumbers S30-S36, so it is not called FigureS30 here.
%
% TWO DELIBERATE DIFFERENCES FROM S29, both documented rather than hidden.
%
%  1. SLICING BASIS. S29 (published and ext2026) computes its equal-count slice
%     boundaries over the WHOLE caldera-wide After catalogue and restricts to
%     the west wall only through the axis limits, so its panels do not in fact
%     hold equal numbers of west-wall earthquakes. Here the slices are computed
%     on the EAST-WALL events themselves, so "the same number of earthquakes"
%     is true of what is plotted. Set SLICE_ON = 'caldera' to reproduce S29's
%     behaviour instead; the script prints both counts either way so the two
%     conventions can be compared.
%
%  2. GRID. The east box is 2.0 km x 4.5 km against the west box's 1.4 x 1.8,
%     so a 40x40 grid would give cells 1.4x taller and 1.6x wider than S29's
%     and the colour scale would not mean the same thing. The bin counts here
%     are chosen to match S29's cell size (~36 m x ~46 m), which makes the
%     density directly comparable between the two figures.
%
% Input: E_Po_ALL_RT2026AGUV2.mat (Felix), the located-event catalogue -- the
% same input as the ext2026 version of S29, not the clustered catalogue.
%
% Output: 03-output-graphics/FigureS29b_eastSeismicityDensity_regroup.png

clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));

date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);   % reporting split only
MIN_COUNT = 2;
SLICE_ON  = 'east';               % 'east' or 'caldera'
% COMMON_CAXIS. S29 leaves caxis unset, so every panel auto-scales to its own
% maximum while a single colorbar sits beside them -- the colour scale does not
% mean the same thing from panel to panel, which for a density figure whose
% point is the change through time is actively misleading. true puts all ten
% panels on one scale (the 99th percentile of non-blank cell counts, so one hot
% cell cannot flatten the rest); false reproduces S29's behaviour.
COMMON_CAXIS = true;
NSLICE    = 10;

% East-wall box, as used by Figure 7
lat_min = 45.930; lat_max = 45.970;
lon_min = -130.001; lon_max = -129.975;

% Grid: match S29's cell size (~36 m lon, ~46 m lat) rather than its bin count
kmPerDegLat = 111.19;
kmPerDegLon = 111.19 * cosd(mean([lat_min lat_max]));
nLon = round((lon_max - lon_min) * kmPerDegLon * 1000 / 35.7) + 1;
nLat = round((lat_max - lat_min) * kmPerDegLat * 1000 / 45.6) + 1;
xEdges = linspace(lon_min, lon_max, nLon);
yEdges = linspace(lat_min, lat_max, nLat);

% Caldera rim (Chadwick), densified and clipped at the data edge lat_max so it
% stays out of the uplift/slip box in the headroom above
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);   % axial_calderaRim, as on FM_buildpath3's path
axial_calderaRim;   % defines calderaRim (lon, lat)
tRim = linspace(1, size(calderaRim, 1), 50 * size(calderaRim, 1));
rimXY = interp1(1:size(calderaRim, 1), calderaRim, tRim');
rimXY(rimXY(:, 2) > lat_max, :) = NaN;
fprintf('Grid %d x %d, cells %.0f m (lon) x %.0f m (lat)\n', nLon-1, nLat-1, ...
    (lon_max-lon_min)*kmPerDegLon*1000/(nLon-1), ...
    (lat_max-lat_min)*kmPerDegLat*1000/(nLat-1));

%% Load the merged located-event catalogue
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
fprintf('  %d events, %s to %s\n', numel(Felix), ...
    datestr(min([Felix.on]), 'yyyy-mm-dd'), datestr(max([Felix.on]), 'yyyy-mm-dd'));

% After period, sorted by time
Felix = Felix([Felix.on] >= date_DR);
[~, s] = sort([Felix.on]);  Felix = Felix(s);
inEast = [Felix.lon] >= lon_min & [Felix.lon] <= lon_max & ...
         [Felix.lat] >= lat_min & [Felix.lat] <= lat_max;
fprintf('  After period: %d events caldera-wide, %d in the east-wall box\n', ...
    numel(Felix), sum(inEast));
fprintf('    east-wall box: to 2021 %d, 2022-2026 %d\n', ...
    sum(inEast & [Felix.on] <  date_EXT), sum(inEast & [Felix.on] >= date_EXT));

switch SLICE_ON
    case 'east',    pool = Felix(inEast);
    case 'caldera', pool = Felix;
    otherwise, error('SLICE_ON must be ''east'' or ''caldera''');
end
n = numel(pool);
per = ceil(n / NSLICE);
slices = arrayfun(@(x) x:min(x+per-1, n), 1:per:n, 'UniformOutput', false);
fprintf('Slicing on the %s catalogue: %d events into %d slices of ~%d\n', ...
    SLICE_ON, n, numel(slices), per);

% Same boundary-window uplift calculation as S29c, using MJ03E.
starts = cellfun(@(idx) pool(idx(1)).on, slices);
ends = cellfun(@(idx) pool(idx(end)).on, slices);
[upliftLabels, inflationTable, referenceTable] = density_interval_uplift(root, 'MJ03E', starts, ends, 'MJ03F');
[slipLabels, slipTable] = density_interval_seismic_slip(root, starts, ends, 'East');

%% Figure
% Taller canvas and an explicit position grid instead of subplot(2,5,k): the
% east box is 2.0 x 4.5 km, so the panels are ~2.2x taller than wide and
% subplot's default margins left large dead gaps between them.
figure('Units','centimeters','Position',[2 2 17 21],'Color','white','InvertHardcopy','off');
tlOut = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
tl = tiledlayout(tlOut, 2, 5, 'TileSpacing', 'compact', 'Padding', 'none');
tl.Layout.Tile = 1;  tl.Layout.TileSpan = [3 1];
FS_TICK = 7;  FS_TITLE = 7;  FS_BOX = 6;  FS_LABEL = 8;  FS_PANEL = 8;
lat_top = lat_max + 0.13 * (lat_max - lat_min);   % blank headroom for the uplift/slip box
frontlabel = {'(a)','(b)','(c)','(d)','(e)','(f)','(g)','(h)','(i)','(j)'};

% Common colour limit, computed before plotting
climHi = [];
if COMMON_CAXIS
    allN = [];
    for k = 1:numel(slices)
        ev = pool(slices{k});
        keep = [ev.lon] >= lon_min & [ev.lon] <= lon_max & ...
               [ev.lat] >= lat_min & [ev.lat] <= lat_max;
        if any(keep)
            N = histcounts2([ev(keep).lon], [ev(keep).lat], xEdges, yEdges);
            allN = [allN; N(N >= MIN_COUNT)];  %#ok<AGROW>
        end
    end
    climHi = prctile(allN, 99);
    fprintf('Common colour scale: %d to %.0f (99th pct of non-blank cells, max %d)\n', ...
        MIN_COUNT, climHi, max(allN));
end

fprintf('\nSlice distribution:\n');
for k = 1:numel(slices)
    idx = slices{k};
    ev  = pool(idx);
    % what is actually drawn is always the east-wall subset
    keep = [ev.lon] >= lon_min & [ev.lon] <= lon_max & ...
           [ev.lat] >= lat_min & [ev.lat] <= lat_max;
    evb = ev(keep);

    ax = nexttile(tl, k);  hold(ax,'on');
    if ~isempty(evb)
        N = histcounts2([evb.lon], [evb.lat], xEdges, yEdges);
        nShown  = sum(N(:) >= MIN_COUNT);
        nHidden = sum(N(:) > 0 & N(:) < MIN_COUNT);
        N(N < MIN_COUNT) = NaN;
        imagesc(xEdges, yEdges, N', 'AlphaData', ~isnan(N'));
    else
        nShown = 0; nHidden = 0;
    end
    axis xy; axis([lon_min lon_max lat_min lat_top]); grid on;
    plot(ax, [lon_min lon_max], [lat_max lat_max], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.4);
    plot(ax, rimXY(:,1), rimXY(:,2), '-', 'Color', 'k', 'LineWidth', 1.2);   % caldera rim
    axis(ax, [lon_min lon_max lat_min lat_top]);
    if COMMON_CAXIS && ~isempty(climHi), clim([MIN_COUNT climHi]); end
    pbaspect([(lon_max-lon_min)*kmPerDegLon (lat_top-lat_min)*kmPerDegLat 1]);

    set(ax, 'FontSize', FS_TICK, 'XTick', [-129.99 -129.98], 'XTickLabelRotation', 0, 'TickLength', [0.02 0.02], ...
        'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, 'XColor', 'k', 'YColor', 'k');
    yt = get(ax, 'YTick');  set(ax, 'YTick', yt(yt <= lat_max + 1e-9));
    if k == 1 || k == 6
        ylabel(ax, 'Latitude (°)', 'FontSize', FS_LABEL);
    else
        set(ax, 'YTickLabel', []);
    end
    if k >= 6
        xlabel(ax, 'Longitude (°)', 'FontSize', FS_LABEL);
    else
        set(ax, 'XTickLabel', []);
    end
    title(ax, {datestr(starts(k), 'yyyy-mm-dd'), ['to ' datestr(ends(k), 'yyyy-mm-dd')]}, ...
        'FontSize', FS_TITLE, 'FontWeight', 'bold');
    boxTxt = strsplit(sprintf('%s\n%s', regexprep(regexprep(upliftLabels{k}, ' uplift:', ''), 'no data', 'n/a'), regexprep(slipLabels{k}, 'Seismic slip:', 'Slip')), newline);
    text(ax, lon_max - 0.02*(lon_max-lon_min), lat_top - 0.01*(lat_top-lat_min), boxTxt, ...
        'FontSize', FS_BOX, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'BackgroundColor', 'w', 'EdgeColor', [0.6 0.6 0.6], 'Margin', 1, 'LineWidth', 0.4);
    text(ax, lon_min + 0.03*(lon_max-lon_min), lat_top - 0.01*(lat_top-lat_min), frontlabel{k}, ...
        'FontWeight', 'bold', 'FontSize', FS_PANEL, 'BackgroundColor', 'w', ...
        'Margin', 0.5, 'VerticalAlignment', 'top', 'EdgeColor', 'none');
    colormap(ax, flipud(copper));

    fprintf('Slice %2d: %5d in slice, %5d drawn in the east box  %s -> %s  (%d cells shown, %d blanked)\n', ...
        k, numel(ev), numel(evb), datestr(ev(1).on,'yyyy-mm-dd'), ...
        datestr(ev(end).on,'yyyy-mm-dd'), nShown, nHidden);
end

axMapLast = ax;

%% (k) Uplift at MJ03E and MJ03F with the cumulative earthquake count,
% with the ten slice intervals of the map panels marked. Elevation = -relative
% depth, daily means, each station zeroed at its first sample after 2015-05-19;
% isolated daily glitches (> 0.15 m from a 15-day running median) dropped.
axK = nexttile(tlOut, 4);  hold(axK, 'on');  box(axK, 'on');
M = load(fullfile(root, '02-data', 'BOTPT_DEF_B_D_E_F_2015_2026.mat'), 'all_dates', 'rel_depth');
tA = datetime(date_DR, 'ConvertFrom', 'datenum');  tB = datetime(ends(end), 'ConvertFrom', 'datenum');
inBoxAll = [Felix.lon] >= lon_min & [Felix.lon] <= lon_max & [Felix.lat] >= lat_min & [Felix.lat] <= lat_max;
tEq = sort(datetime([Felix(inBoxAll).on], 'ConvertFrom', 'datenum'));
tEq = tEq(tEq <= tB);
yyaxis(axK, 'right');
hC = plot(axK, tEq, (1:numel(tEq))', '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.2);
ylabel(axK, 'Cumulative earthquakes', 'FontSize', FS_LABEL);
axK.YAxis(2).Color = [0.25 0.25 0.25];
ylim(axK, [0 1.18*numel(tEq)]);
yyaxis(axK, 'left');
stCol = struct('MJ03E', [0.85 0.33 0.10], 'MJ03F', [0.47 0.67 0.19]);
hL = gobjects(0);  lab = {};
for st = {'MJ03E', 'MJ03F'}
    t = M.all_dates.(st{1})(:);  z = M.rel_depth.(st{1})(:);
    keep = t >= tA & t <= tB & isfinite(z);
    TT = retime(timetable(t(keep), -z(keep)), 'daily', 'mean');
    e = TT.Var1;
    e(abs(e - movmedian(e, 15, 'omitnan')) > 0.15) = NaN;
    e = e - e(find(isfinite(e), 1));
    hL(end+1) = plot(axK, TT.Time, e, '-', 'Color', stCol.(st{1}), 'LineWidth', 1); %#ok<AGROW>
    lab{end+1} = st{1}; %#ok<AGROW>
end
ylabel(axK, 'Uplift (m)', 'FontSize', FS_LABEL);
axK.YAxis(1).Color = 'k';
yl = ylim(axK);  yTop = yl(2) + 0.18*diff(yl);  ylim(axK, [yl(1) yTop]);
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

c = colorbar(axMapLast);  c.Layout.Tile = 'east';   % maps only
c.Label.String = 'Earthquakes per cell';  c.Label.FontSize = FS_LABEL;  c.FontSize = FS_TICK;
set(gcf, 'UserData', struct('Inflation', inflationTable, 'Reference', referenceTable, 'Slip', slipTable));

%% Export
outFile = fullfile(root, '03-output-graphics', 'FigureS29b_eastSeismicityDensity_regroup_rim_print.png');
exportgraphics(gcf, outFile, 'Resolution', 600, 'BackgroundColor', 'white');
fprintf('\nSaved %s\n', outFile);
