%% Figure S38 (V13), combined -- (a) uplift relative to the pre-eruption level,
%% (b) recovery of the 2015 co-eruptive subsidence in percent
%
% Combines FigureS38_seafloorUplift_ext2026.m panel (a) with
% FigureS38_seafloorRecovery_percent.m (both left untouched); panel (b) replaces
% the earlier "uplift since Aug 2017" panel, so MJ03B (AXAS2, installed 2017,
% no eruption record) is not shown.
%   * DATUM. Mean over the 6 h before the eruption onset (2015-04-23 23:00 to
%     2015-04-24 05:00 UTC; MJ03D's window is the last 6 h before its gap from
%     22:41 on the 23rd to 16:42 on the 24th).
%   * (b) 100 * (z_base - z) / (z_base - z_pre), z_base = deepest smoothed level
%     between the onset and 2015-07-01: 0% = bottom of the co-eruptive
%     deflation, 100% = back at the pre-eruption level.
%   * SMOOTHING. Daily medians, then a centred 7-day running median.
%   * Panel letters inside the axes, top left; shared time axis.
%
% Input:  02-data/BOTPT_DEF_B_D_E_F_2015_2026.mat
% Output: 03-output-graphics/FigureS38_upliftRecovery_ext2026.png

clear; close all;

root = [fm4root ''];
M = load(fullfile(root, '02-data', 'BOTPT_DEF_B_D_E_F_2015_2026.mat'));

stations = {'MJ03F', 'MJ03E', 'MJ03D'};
labels   = {'MJ03F (AXCC1)', 'MJ03E (AXEC2)', 'MJ03D (AXID1)'};
cols     = {[0.466 0.674 0.188], [0.850 0.325 0.098], [0.000 0.447 0.741]};
styles   = {'-', '--', '-.'};

t_onset  = datetime(2015, 4, 24, 6, 0, 0);
datumWin = [datetime(2015, 4, 23, 23, 0, 0) datetime(2015, 4, 24, 5, 0, 0)];
t0 = datetime(2015, 1, 22);
t1 = datetime(2026, 3, 27);        % end of the earthquake catalogue
days_all = (t0:caldays(1):t1)';
xl = [datetime(2014, 10, 1) t1 + calmonths(9)];   % room left for the panel letter, right for end labels

U = struct();  P = struct();  drop = zeros(numel(stations), 1);
for s = 1:numel(stations)
    st = stations{s};
    d = M.all_dates.(st)(:);  z = M.rel_depth.(st)(:);
    keep = d >= t0 & d < t1 + days(1) & ~isnan(z);
    d = d(keep);  z = z(keep);

    g  = discretize(d, [days_all; days_all(end) + days(1)]);
    dm = accumarray(g, z, [numel(days_all) 1], @median, NaN);
    zs = movmedian(dm, 7, 'omitnan', 'Endpoints', 'shrink');
    zs(isnan(dm)) = NaN;

    wEnd = min(datumWin(2), max(d(d < datumWin(2))));
    zPre = mean(z(d >= wEnd - hours(6) & d <= wEnd));
    inB  = days_all > t_onset & days_all < datetime(2015, 7, 1);
    zBase = max(zs(inB));
    drop(s) = zBase - zPre;
    U.(st) = -(zs - zPre);
    P.(st) = 100 * (zBase - zs) / drop(s);
    fprintf('%s: subsidence %.2f m\n', st, drop(s));
end

% MJ03F mean uplift rates for the annotations in (a)
periods = [datetime(2015,6,1) datetime(2020,1,1); ...
           datetime(2020,1,1) datetime(2024,1,1); ...
           datetime(2024,1,1) t1];
rateF = zeros(size(periods, 1), 1);
for k = 1:size(periods, 1)
    i = days_all >= periods(k,1) & days_all <= periods(k,2) & ~isnan(U.MJ03F);
    p = polyfit(years(days_all(i) - periods(k,1)), U.MJ03F(i), 1);
    rateF(k) = p(1) * 100;
end

%% Plot
FS = 12;
figure('Color', 'w', 'Position', [200 200 900 720]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- (a) uplift relative to the pre-eruption level ----
axA = nexttile(tl);  hold(axA, 'on');  box(axA, 'on');  grid(axA, 'on');
yline(axA, 0, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0, 'HandleVisibility', 'off');
xline(axA, t_onset, '--', 'Color', 'k', 'LineWidth', 1.0, 'HandleVisibility', 'off');
hA = gobjects(numel(stations), 1);
for s = 1:numel(stations)
    hA(s) = plot(axA, days_all, U.(stations{s}), 'LineStyle', styles{s}, 'LineWidth', 1.4, 'Color', cols{s});
end
xlim(axA, xl);  ylim(axA, [-2.6 0.45]);
xtickformat(axA, 'yyyy');  set(axA, 'FontSize', FS, 'Layer', 'top', 'XTickLabel', []);
ylabel(axA, {'Uplift relative to', 'pre-eruption level (m)'});
text(axA, t_onset + days(25), 0.33, '2015 eruption onset', 'FontSize', FS - 1, 'VerticalAlignment', 'middle');
text(axA, datetime(2016,9,1), 0.03, 'Pre-eruption level', 'FontSize', FS - 1, ...
    'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'bottom');
rateOff = [-0.30 -0.24 0.17];
for k = 1:size(periods, 1)
    tm = periods(k,1) + (periods(k,2) - periods(k,1)) / 2;
    [~, im] = min(abs(days_all - tm));
    text(axA, tm, U.MJ03F(im) + rateOff(k), sprintf('%.0f cm/yr', rateF(k)), 'FontSize', FS - 1, ...
        'Color', cols{1}, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
end
endLabels(axA, days_all, U, stations, cols, t1, 0.13, '%+.2f m', FS - 1.5);
legend(axA, hA, labels, 'Location', 'southeast', 'FontSize', FS - 1);
panelLetter(axA, '(a)', FS + 1);

% ---- (b) recovery of the co-eruptive subsidence ----
axB = nexttile(tl);  hold(axB, 'on');  box(axB, 'on');  grid(axB, 'on');
yline(axB, 100, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0, 'HandleVisibility', 'off');
xline(axB, t_onset, '--', 'Color', 'k', 'LineWidth', 1.0, 'HandleVisibility', 'off');
hB = gobjects(numel(stations), 1);
for s = 1:numel(stations)
    hB(s) = plot(axB, days_all, P.(stations{s}), 'LineStyle', styles{s}, 'LineWidth', 1.4, 'Color', cols{s});
end
xlim(axB, xl);  ylim(axB, [-5 118]);
xtickformat(axB, 'yyyy');  set(axB, 'FontSize', FS, 'Layer', 'top', 'YTick', 0:20:100);
xlabel(axB, 'Year');
ylabel(axB, {'Recovery of 2015 co-eruptive', 'subsidence (%)'});
text(axB, datetime(2016,9,1), 101, 'Pre-eruption level', 'FontSize', FS - 1, ...
    'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'bottom');
endLabels(axB, days_all, P, stations, cols, t1, 5, '%.0f%%', FS - 1.5);
leg = cell(numel(stations), 1);
for s = 1:numel(stations), leg{s} = sprintf('%s, subsidence %.2f m', labels{s}, drop(s)); end
legend(axB, hB, leg, 'Location', 'southeast', 'FontSize', FS - 1);
panelLetter(axB, '(b)', FS + 1);
linkaxes([axA axB], 'x');

outFile = fullfile(root, '03-output-graphics', 'FigureS38_upliftRecovery_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 300, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);

%% ---------------------------------------------------------------------------
function panelLetter(ax, s, fs)
% Panel letter inside the axes, top left
text(ax, 0.012, 0.965, s, 'Units', 'normalized', 'FontSize', fs, 'FontWeight', 'bold', ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
end

function endLabels(ax, t, S, stations, cols, t1, minGap, fmt, fs)
% Label each station's last value at the right edge, spread to avoid overlap
v = zeros(numel(stations), 1);
for s = 1:numel(stations)
    u = S.(stations{s});  v(s) = u(find(~isnan(u), 1, 'last'));
end
[sv, order] = sort(v);  y = sv;
for k = 2:numel(y), y(k) = max(y(k), y(k-1) + minGap); end
for k = 1:numel(order)
    s = order(k);
    text(ax, t1 + days(15), y(k), sprintf(fmt, v(s)), 'FontSize', fs, ...
        'Color', cols{s}, 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
end
end
