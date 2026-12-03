%% Figure 11 v2, extended to 2026 -- regional share as lines + MJ03C temperature
%
%  Redesign of Figure11_Temperature_Share_ext2026.m (left untouched), after
%  review comments:
%
%   (a) "super ugly" monthly stacked bars -> three LINES, one per region (ID,
%       West, East), each the percentage of the three-region total in
%       QUARTERLY (3-month) bins, which smooths the month-to-month noise that
%       made the stacked bars unreadable.
%   (b) As in the original (reliable/unreliable points, '?' marks, monthly ID
%       bars), except that the grey "no data" shading is gone: where there are
%       no samples at all for > 90 days the record is simply left as a gap,
%       labelled "no data".
%
%  Inputs, region boxes and the reliability rule are copied unchanged from
%  Figure11_Temperature_Share_ext2026.m -- see its header, INCLUDING the
%  provenance warning that High_T.mat (2015-2021) is digitized from an image.
%
%  Output: 03-output-graphics/Figure11_Temperature_Share_v2_ext2026.png/.pdf

clear; close all;

root = [fm4root ''];

catfile = fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat');
tempFile = fullfile(root, '02-data', 'High_T.mat');
ncFile   = fullfile(root, 'MJ03C_vent_fluid_temperature_2022_to_2026.nc');

%% ------------------------------------------------------------------ inputs
fprintf('Loading %s ...\n', catfile);
S  = load(catfile, 'Felix');
ev = S.Felix;
clear S;
ev(cellfun(@isempty, {ev.on})) = [];        % drop events with no origin time
lat = [ev.lat];  lon = [ev.lon];  t_dn = [ev.on];
fprintf('  %d events, %s to %s\n', numel(ev), ...
    datestr(min(t_dn), 'yyyy-mm-dd'), datestr(max(t_dn), 'yyyy-mm-dd'));

% --- temperature: digitized 2015-2021, then the real OOI record ------------
T = load(tempFile, 'dn', 'tempe');
dt_old = T.dn(:);  te_old = T.tempe(:);
fprintf('High_T.mat (DIGITIZED): %d pts, %s to %s\n', numel(dt_old), ...
    datestr(min(dt_old), 'yyyy-mm-dd'), datestr(max(dt_old), 'yyyy-mm-dd'));

t_new = double(ncread(ncFile, 'time')) / 86400 + datenum(1970, 1, 1);
T_new = double(ncread(ncFile, 'trhphte_abs'));
qc    = double(ncread(ncFile, 'trhphte_abs_qc_agg'));
good  = ismember(qc, [1 2]) & isfinite(T_new);
fprintf('OOI nc: %d of %d samples pass QARTOD\n', sum(good), numel(qc));
t_new = t_new(good);  T_new = T_new(good);
[t_new, si] = sort(t_new);  T_new = T_new(si);
t_new = t_new(1:15:end);  T_new = T_new(1:15:end);   % 1-min -> 15-min

dt15 = [dt_old; t_new];
te15 = [te_old; T_new];
[dt15, si] = sort(dt15);  te15 = te15(si);

te15(abs(te15) > 500) = NaN;                % basic cleaning
te15(te15 < 0)        = NaN;

% --- reliability flag ------------------------------------------------------
Trel_min = 240;                      % C, vent running hot
trel_end = datenum(2020, 9, 1);      % digitized record degrades after this
tOOI     = datenum(2022, 1, 1);      % real OOI record starts here

valid   = ~isnan(te15);
relMask = valid & te15 >= Trel_min & (dt15 < trel_end | dt15 >= tOOI);
fprintf('Temperature: %d pts (%d reliable, %d unreliable)\n', ...
    numel(te15), sum(relMask), sum(valid & ~relMask));

% Three subregion boxes (enlarged, from the FM3 template) + colors
regions = struct( ...
    'West', struct('Lat', [45.926, 45.962], 'Lon', [-130.041, -130.009]), ...
    'East', struct('Lat', [45.930, 45.987], 'Lon', [-130.009, -129.962]), ...
    'ID',   struct('Lat', [45.914, 45.930], 'Lon', [-130.005, -129.960]));
names = {'West', 'East', 'ID'};
cols  = [0.0000 0.4470 0.7410;   % West  - blue
         0.4660 0.6740 0.1880;   % East  - green
         0.8500 0.1000 0.1000];  % ID    - red

inbox = @(R) lat>=min(R.Lat) & lat<=max(R.Lat) & lon>=min(R.Lon) & lon<=max(R.Lon);

t_start = datenum(2015, 1, 22);
t_end   = max(t_dn);                      % 2026-03-27, end of the catalogue
date_BF = datenum(2015, 4, 24, 8, 0, 0);
date_DR = datenum(2015, 5, 19);

%% ------------------------------------------ quarterly regional share (a)
% Calendar-quarter bins, Jan-Apr-Jul-Oct, from 2015-01 to past the catalogue end
qEdges = datenum(2015, 1:3:(12*(year(t_end) - 2015 + 1) + 4), 1);
qEdges = qEdges(qEdges <= datenum(year(t_end), month(t_end) + 3, 1));
qCtr   = (qEdges(1:end-1) + qEdges(2:end)) / 2;
nReg   = numel(names);
qCounts = zeros(numel(qCtr), nReg);
for r = 1:nReg
    qCounts(:,r) = histcounts(t_dn(inbox(regions.(names{r}))), qEdges);
end
qTotal = sum(qCounts, 2);
qShare = 100 * qCounts ./ max(qTotal, 1);
qShare(qTotal < 30, :) = NaN;                    % too few events to mean anything
% The last bin is partial (catalogue ends 2026-03-27); centre it on its data
qCtr(end) = min(qCtr(end), (qEdges(end-1) + t_end) / 2);
fprintf('  %d quarters, %d blanked (< 30 events)\n', numel(qCtr), sum(qTotal < 30));

%% --------------------------------------------- monthly ID counts (panel b)
lastMonth = datenum(year(t_end), month(t_end) + 1, 1);
mEdges = datenum(2015, 1:(round((lastMonth - datenum(2015,1,1)) / 30.4) + 2), 1);
mEdges = mEdges(mEdges <= lastMonth);
mCtr   = mEdges(1:end-1) + 15;
mTotal = zeros(numel(mCtr), 1);
for r = 1:nReg
    mTotal = mTotal + histcounts(t_dn(inbox(regions.(names{r}))), mEdges)';
end
idMonthly = histcounts(t_dn(inbox(regions.ID)), mEdges);
idMonthly(mTotal < 10) = NaN;                    % Sep 2019, Dec 2022 outages
cntCap = 450;

%% ------------------------------------------------- true no-data gaps (b)
% Panel (b) is drawn as in Figure11_Temperature_Share_ext2026.m (reliable and
% unreliable points). The only change: where there are NO samples at all --
% neither reliable nor unreliable -- for > 90 days, the record is left as a
% gap with a "no data" label, in place of the old grey shading.
tV = dt15(valid);  TV = te15(valid);
gapI = find(diff(tV) > 90);   % 90 not 60: the 62-day mid-2015 gap sat under the legend and the eruption bars
gaps = [tV(gapI) tV(gapI+1)];
for k = 1:size(gaps,1)
    fprintf('  temperature gap %s to %s (%.0f d)\n', datestr(gaps(k,1),'yyyy-mm-dd'), ...
        datestr(gaps(k,2),'yyyy-mm-dd'), gaps(k,2)-gaps(k,1));
end

%% --------------------------------------------------------------- plotting
% AUTHORED AT FINAL PRINTED SIZE: 17 cm wide = AGU two-column width = the
% usable width of a Word page. At the old 26 cm Word shrank it by ~35% and the
% 10 pt text printed at ~6.5 pt. Every font below is >= 8 pt AT THIS SIZE.
FS = 9;   % ticks, axis labels, legends
fig = figure('Color','w','Units','centimeters','Position',[2 2 17 12], ...
    'DefaultAxesFontSize', FS, 'DefaultTextFontSize', FS, 'DefaultLegendFontSize', FS);
tl  = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

% ---- (a) quarterly regional share, one line per region ------------------
ax1 = nexttile; hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
hL = gobjects(1, nReg);
for r = [3 1 2]                                  % ID, West, East
    hL(r) = plot(ax1, qCtr, qShare(:,r), '-o', 'Color', cols(r,:), ...
        'LineWidth', 1.5, 'MarkerSize', 3, 'MarkerFaceColor', cols(r,:));
end
ylim(ax1, [0 100]);
xline(ax1, date_BF, 'r--', 'LineWidth', 1.2, 'HandleVisibility','off');
xline(ax1, date_DR, 'g--', 'LineWidth', 1.2, 'HandleVisibility','off');
ylabel(ax1, 'Share of quarterly total (%)');
legend(ax1, hL([3 1 2]), names([3 1 2]), 'Location','northwest', ...
    'Orientation','horizontal', 'Box','on', 'Color','w');
text(ax1, 0.99, 0.95, '(a)', 'Units','normalized', 'HorizontalAlignment','right', ...
    'VerticalAlignment','top', 'FontWeight','bold', 'FontSize',10, ...
    'BackgroundColor','w', 'Margin',1);
xlim(ax1, [t_start t_end]);  datetick(ax1, 'x', 'yyyy', 'keeplimits');
set(ax1, 'XTickLabel', []);

% ---- (b) temperature + monthly ID counts, as in the original figure ------
ax2 = nexttile; hold(ax2,'on'); box(ax2,'on');
yyaxis(ax2,'right');
bar(ax2, mCtr, idMonthly, 0.88, 'FaceColor', [0.42 0.42 0.42], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.70);
% "no data" labels on the RIGHT ruler, after the bars, so no bar can hide them
% (in a yyaxis axes right-ruler objects always draw above left-ruler ones).
% Placed just under the axis top, over the middle of each gap.
for k = 1:size(gaps,1)
    yLab = 0.93*cntCap;
    if mean(gaps(k,:)) > t_start + 0.85*(t_end - t_start)
        yLab = 0.82*cntCap;       % right-hand gap: drop below the (b) label
    end
    text(ax2, mean(gaps(k,:)), yLab, 'no data', ...
        'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
        'FontSize', 8, 'FontWeight','bold', 'Color', [0.20 0.20 0.20], ...
        'BackgroundColor', 'w', 'Margin', 1);
end
ylabel(ax2, 'Monthly earthquake counts');
ax2.YAxis(2).Color = [0.30 0.30 0.30];
ylim(ax2, [0 cntCap]);
yyaxis(ax2,'left');
hTg = plot(ax2, dt15(relMask),          te15(relMask),          '.', ...
    'Color', [0 0 0.85],    'MarkerSize', 4);
hTb = plot(ax2, dt15(valid & ~relMask), te15(valid & ~relMask), '.', ...
    'Color', [0.90 0.45 0], 'MarkerSize', 4);
lgd = legend(ax2, [hTg hTb], {'reliable','unreliable'}, ...
    'Location','northwest', 'Orientation','horizontal', 'Box','on', 'Color','w');
drawnow;
lgd.Units = 'normalized';
lgd.Position(1) = lgd.Position(1) + 0.045;
ylabel(ax2, 'Temperature (\circC)');
ax2.YAxis(1).Color = [0 0 0.85];
ylim(ax2, [0 390]);
yl = ylim(ax2);
plot(ax2, [date_BF date_BF], yl, 'r--', 'LineWidth', 1.5, 'HandleVisibility','off');
plot(ax2, [date_DR date_DR], yl, 'g--', 'LineWidth', 1.5, 'HandleVisibility','off');
% Questionable intervals, '?' as in the original (see its header)
qmarks = [datenum(2019,8,1) datenum(2020,7,1);
          datenum(2022,8,1) datenum(2023,1,1)];
for k = 1:size(qmarks,1)
    text(ax2, mean(qmarks(k,:)), 386, '?', 'HorizontalAlignment','center', ...
        'VerticalAlignment','top', 'FontSize',16, 'FontWeight','bold', ...
        'Color',[0.30 0.30 0.30]);
end
text(ax2, 0.99, 0.995, '(b)', 'Units','normalized', ...
    'HorizontalAlignment','right', 'VerticalAlignment','top', ...
    'FontWeight','bold', 'FontSize',10, 'BackgroundColor','w', 'Margin',1);
xlim(ax2, [t_start t_end]);  datetick(ax2, 'x', 'yyyy', 'keeplimits');
xlabel(tl, 'Year', 'FontSize', FS);
linkaxes([ax1 ax2], 'x');  xlim(ax2, [t_start t_end]);

%% ------------------------------------------------------------------- save
outPng = fullfile(root, '03-output-graphics', 'Figure11_Temperature_Share_v2_ext2026.png');
outPdf = fullfile(root, '03-output-graphics', 'Figure11_Temperature_Share_v2_ext2026.pdf');
exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(fig, outPdf, 'ContentType', 'vector');
fprintf('Saved %s\n', outPng);
