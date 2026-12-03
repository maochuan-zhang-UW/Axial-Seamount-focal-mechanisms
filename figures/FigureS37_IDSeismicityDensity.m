% Figure S29c (V12 Figure S36) PRINT VERSION WITH FISSURES AND SOUTH RIFT ZONE
%
% Identical to FigureS29c_IDSeismicityDensity_print.m (left untouched) except
% that every map panel (a)-(j) also shows the caldera rim, the 1998, 2011 and
% 2015 eruptive fissures, and an arrow marking the direction of the South Rift
% Zone, so that the southward migration of seismicity can be read against the
% rift. Inside this box the fissures are the 2011 set (running SSW from the
% International District into the South Rift Zone) and a short 1998 segment;
% the 2015 fissures lie north of the box and are clipped away.
% Fissure files are from the external FM repo, as in Figure01_5panel_ext2026.m.
% Output: 03-output-graphics/FigureS29c_IDSeismicityDensity_fissures_print.png
%
% ---- print-version header ----
% Figure S29c PRINT VERSION -- compact layout for the supporting information
%
% Same data and calculations as FigureS29c_IDSeismicityDensity.m (left untouched). Layout only, as for
% FigureS29_westSeismicityDensity_ext2026_print.m: drawn at final printed size
% (17 cm wide), titles are the date range only, uplift in a small box in blank
% headroom at the top of each map, the explanatory note under the figure
% removed (it belongs in the caption), compact tile spacing, true map aspect.
% Output: 03-output-graphics/FigureS29c_IDSeismicityDensity_print.png
%
% ---- original header ----
%% Figure S29c -- International District seismicity density
% Adapted from FigureS29b_eastSeismicityDensity_regroup.m.
% Ten approximately equal-count intervals within International District,
% after 2015-05-19; shared 99th-percentile colour scale; cells with fewer
% than two events blanked. Grid spacing matches S29b (~36 m x ~46 m).
% Geographic bounds from FigureS34_ID_fitting_ext2026.m; no surface-fitting
% quality/depth cuts are applied to this epicentral density figure.
% Input: E_Po_ALL_RT2026AGUV2.mat, Felix (lat, lon, on).

clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));

date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);   % reporting split only
MIN_COUNT = 2;
SLICE_ON  = 'ID';                 % 'ID' or 'caldera'
% COMMON_CAXIS. S29 leaves caxis unset, so every panel auto-scales to its own
% maximum while a single colorbar sits beside them -- the colour scale does not
% mean the same thing from panel to panel, which for a density figure whose
% point is the change through time is actively misleading. true puts all ten
% panels on one scale (the 99th percentile of non-blank cell counts, so one hot
% cell cannot flatten the rest); false reproduces S29's behaviour.
COMMON_CAXIS = true;
NSLICE    = 10;

% International District box, as used by FigureS34_ID_fitting_ext2026.m
lat_min = 45.916; lat_max = 45.930;
lon_min = -130.020; lon_max = -129.960;

% Grid: match S29's cell size (~36 m lon, ~46 m lat) rather than its bin count
kmPerDegLat = 111.19;
kmPerDegLon = 111.19 * cosd(mean([lat_min lat_max]));
nLon = round((lon_max - lon_min) * kmPerDegLon * 1000 / 35.7) + 1;
nLat = round((lat_max - lat_min) * kmPerDegLat * 1000 / 45.6) + 1;
xEdges = linspace(lon_min, lon_max, nLon);
yEdges = linspace(lat_min, lat_max, nLat);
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
inID = [Felix.lon] >= lon_min & [Felix.lon] <= lon_max & ...
         [Felix.lat] >= lat_min & [Felix.lat] <= lat_max;
fprintf('  After period: %d events caldera-wide, %d in the International District box\n', ...
    numel(Felix), sum(inID));
fprintf('    International District box: to 2021 %d, 2022-2026 %d\n', ...
    sum(inID & [Felix.on] <  date_EXT), sum(inID & [Felix.on] >= date_EXT));

switch SLICE_ON
    case 'ID',    pool = Felix(inID);
    case 'caldera', pool = Felix;
    otherwise, error('SLICE_ON must be ''ID'' or ''caldera''');
end
n = numel(pool);
per = ceil(n / NSLICE);
slices = arrayfun(@(x) x:min(x+per-1, n), 1:per:n, 'UniformOutput', false);
fprintf('Slicing on the %s catalogue: %d events into %d slices of ~%d\n', ...
    SLICE_ON, n, numel(slices), per);

%% MJ03D and MJ03F: same periods and boundary-window convention
starts = cellfun(@(idx) pool(idx(1)).on, slices);
ends = cellfun(@(idx) pool(idx(end)).on, slices);
[upliftLabels, inflationTable, referenceTable] = density_interval_uplift( ...
    root, 'MJ03D', starts, ends, 'MJ03F');

%% Figure: portrait, five rows by two columns; typography matches S29b
figure('Units','centimeters','Position',[2 2 17 20],'Color','white','InvertHardcopy','off');
tlOut = tiledlayout(6, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
tl = tiledlayout(tlOut, 5, 2, 'TileSpacing', 'compact', 'Padding', 'none');
tl.Layout.Tile = 1;  tl.Layout.TileSpan = [5 1];
FS_TICK = 7;  FS_TITLE = 7;  FS_BOX = 6;  FS_LABEL = 8;  FS_PANEL = 8;
lat_top = lat_max;   % original region kept; the uplift box sits in the empty south-east corner

% Caldera rim and eruptive fissures, loaded once and drawn on every map panel
FM_DATA = [fm4root '/external/FM/02-data/Alldata'];
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);   % axial_calderaRim, as on FM_buildpath3's path
axial_calderaRim;   % defines calderaRim (lon, lat)
fiss = {};
for ff = {'Fissures2015/JdF_Axial_Clague/Axial-2015-fissures-points-geo-v2.txt', ...
          'Fissures2011/JdF_Axial_Clague/Axial-2011-fissures-points-geo-v2.txt', ...
          'Axial-1998-Fissures.txt'}
    fn = fullfile(FM_DATA, ff{1});
    if ~isfile(fn), warning('fissure file not found, skipped:\n  %s', fn); continue, end
    if contains(fn, '1998'), d = load(fn); else, d = importdata(fn); d = d.data; end   % 1998 file has no header
    % one NaN-separated polyline per fissure id (column 1), lon col 2, lat col 3
    ids = unique(d(:,1));  xy = [];
    for i = 1:numel(ids)
        seg = d(d(:,1) == ids(i), 2:3);
        xy = [xy; seg; NaN NaN]; %#ok<AGROW>
    end
    fiss{end+1} = xy; %#ok<AGROW>
end
fissXY = vertcat(fiss{:});
FISS_COL = [0.00 0.35 0.80];   % blue: contrasts with the copper density colours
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
    % what is actually drawn is always the International District subset
    keep = [ev.lon] >= lon_min & [ev.lon] <= lon_max & ...
           [ev.lat] >= lat_min & [ev.lat] <= lat_max;
    evb = ev(keep);

    ax = nexttile(tl, k);  hold(ax,'on');
    if ~isempty(evb)
        N = histcounts2([evb.lon], [evb.lat], xEdges, yEdges);
        nShown  = sum(N(:) >= MIN_COUNT);
        nHidden = sum(N(:) > 0 & N(:) < MIN_COUNT);
        N(N < MIN_COUNT) = NaN;
        imagesc((xEdges(1:end-1)+xEdges(2:end))/2, ...
            (yEdges(1:end-1)+yEdges(2:end))/2, N', 'AlphaData', ~isnan(N'));
    else
        nShown = 0; nHidden = 0;
    end
    axis xy; axis([lon_min lon_max lat_min lat_top]); grid on;
    plot(ax, [lon_min lon_max], [lat_max lat_max], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.4);
    if COMMON_CAXIS && ~isempty(climHi), clim([MIN_COUNT climHi]); end
    pbaspect([(lon_max-lon_min)*kmPerDegLon (lat_top-lat_min)*kmPerDegLat 1]);

    set(ax, 'FontSize', FS_TICK, 'XTick', [-130.01 -129.99 -129.97], 'XTickLabelRotation', 0, 'TickLength', [0.02 0.02], ...
        'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, 'XColor', 'k', 'YColor', 'k');
    yt = get(ax, 'YTick');  set(ax, 'YTick', yt(yt <= lat_max + 1e-9));
    if mod(k, 2) == 1
        ylabel(ax, 'Latitude (°)', 'FontSize', FS_LABEL);
    else
        set(ax, 'YTickLabel', []);
    end
    if k >= 9
        xlabel(ax, 'Longitude (°)', 'FontSize', FS_LABEL);
    else
        set(ax, 'XTickLabel', []);
    end
    title(ax, {datestr(starts(k), 'yyyy-mm-dd'), ['to ' datestr(ends(k), 'yyyy-mm-dd')]}, ...
        'FontSize', FS_TITLE, 'FontWeight', 'bold');
    boxTxt = strsplit(regexprep(regexprep(upliftLabels{k}, ' uplift:', ''), 'no data', 'n/a'), newline);
    text(ax, lon_max - 0.015*(lon_max-lon_min), lat_min + 0.04*(lat_top-lat_min), boxTxt, ...
        'FontSize', FS_BOX, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
        'BackgroundColor', 'w', 'EdgeColor', [0.6 0.6 0.6], 'Margin', 1, 'LineWidth', 0.4);
    text(ax, lon_min + 0.03*(lon_max-lon_min), lat_top - 0.01*(lat_top-lat_min), frontlabel{k}, ...
        'FontWeight', 'bold', 'FontSize', FS_PANEL, 'BackgroundColor', 'w', ...
        'Margin', 0.5, 'VerticalAlignment', 'top', 'EdgeColor', 'none');
    colormap(ax, flipud(copper));

    % Caldera rim, fissures, and the South Rift Zone direction
    hRim  = plot(ax, calderaRim(:,1), calderaRim(:,2), '-', 'Color', 'k', 'LineWidth', 1.2);
    hFiss = plot(ax, fissXY(:,1), fissXY(:,2), '-', 'Color', FISS_COL, 'LineWidth', 1.0);
    % Arrow just east of, and parallel to, the 2011 fissures where they leave the
    % box to the south, labelled in the free space above the uplift box
    quiver(ax, -129.9806, 45.9209, -0.0005, -0.0030, 0, 'Color', FISS_COL, ...
        'LineWidth', 0.9, 'MaxHeadSize', 0.8);
    text(ax, -129.9808, 45.9211, {'to South','Rift Zone'}, 'FontSize', FS_BOX, 'Color', FISS_COL, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    axis(ax, [lon_min lon_max lat_min lat_top]);

    fprintf('Slice %2d: %5d in slice, %5d drawn in the International District box  %s -> %s  (%d cells shown, %d blanked)\n', ...
        k, numel(ev), numel(evb), datestr(ev(1).on,'yyyy-mm-dd'), ...
        datestr(ev(end).on,'yyyy-mm-dd'), nShown, nHidden);
end

axMapLast = ax;
legend(axMapLast, [hRim hFiss], {'Caldera rim','Fissures (1998, 2011, 2015)'}, ...
    'FontSize', FS_LABEL, 'Orientation', 'horizontal', 'Box', 'off');
lgF = findobj(gcf, 'Type', 'Legend');  lgF(1).Layout.Tile = 'north';   % above the maps, off the data

%% (k) Uplift at MJ03D and MJ03F with the cumulative earthquake count,
% with the ten slice intervals of the map panels marked. Elevation = -relative
% depth, daily means, each station zeroed at its first sample after 2015-05-19;
% isolated daily glitches (> 0.15 m from a 15-day running median) dropped.
axK = nexttile(tlOut, 6);  hold(axK, 'on');  box(axK, 'on');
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
stCol = struct('MJ03D', [0.00 0.45 0.74], 'MJ03F', [0.47 0.67 0.19]);
hL = gobjects(0);  lab = {};
for st = {'MJ03D', 'MJ03F'}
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
set(gcf, 'UserData', struct('Inflation', inflationTable, 'Reference', referenceTable));

%% Export: PNG and PDF only
outFile = fullfile(root, '03-output-graphics', 'FigureS29c_IDSeismicityDensity_fissures_print.png');
exportgraphics(gcf, outFile, 'Resolution', 600, 'BackgroundColor', 'white');
fprintf('\nSaved %s\n', outFile);
