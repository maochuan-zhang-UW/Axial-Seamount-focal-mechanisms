%% Figure 12 (V15 numbering): Shallow East focal mechanisms before / after the 2015 eruption
%
% Copy of Figure10_before_after_final.m (left untouched), 2026-11-13. Only the function
% name and the output file name change. Before panels: Po_Clu1D from
% Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup_final.mat; after panels: Zenodo 1-D CSV.
%
% Call as  Figure12_before_after_final('1D')
% Output: 03-output-graphics/Figure12_before_after_final_<model>.png
%
%% Figure 11 (V13 numbering), v3: Before panels from the final regrouped catalogue
%
% Copy of Figure10_before_after_v2.m (left untouched), 2026-10-16. The ONLY change:
% panels (a), (b) read the per-earthquake Po_Clu1D or Po_Clu3D from
% Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat (final regrouped catalogue)
% instead of the published 02-data/Event1D_3D_Final.mat. Box, depth cut, quality
% A/B, type-U exclusion and the 06:00 24 Apr 2015 onset are as in v2.
% Panels (c), (d) are unchanged (Zenodo 1-D CSV) for BOTH models.
%
% Call as  Figure10_before_after_v3('1D')  or  Figure10_before_after_v3('3D')
% Output: 03-output-graphics/Figure10_before_after_v3_<model>.png

function Figure12_before_after_final(model)
if nargin < 1, model = '1D'; end
assert(ismember(model, {'1D','3D'}), 'model must be ''1D'' or ''3D''');
close all; set(0, 'DefaultFigureVisible', 'off');
root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);

latLim = [45.940 45.955];  lonLim = [-130.000 -129.985];  DEPTH_MAX = 0.8;
pad = 0.0005;                                  % small margin around the box
mapLon = lonLim + [-pad pad];  mapLat = latLim + [-pad pad];
DOT = 2;                                       % scatter area (pt^2), was 4
cN = [0 0 1];  cS = [0 0.7 0];  cR = [1 0 0];

%% ---- before: final regrouped catalogue, per earthquake ----
pcFile = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup_final.mat');
S = load(pcFile, ['Po_Clu' model]);  Po_Clu = S.(['Po_Clu' model]);  clear S
Po_Clu = double_numeric_fields(Po_Clu);       % mixed int classes round on [ev.field]
date_BF = datenum(2015, 4, 24, 6, 0, 0);
ev = Po_Clu([Po_Clu.on] < date_BF);
ev(cellfun(@isempty, {ev.mechqual}) | cellfun(@isempty, {ev.faultType})) = [];
ev(ismember([ev.mechqual], ['C','D'])) = [];
ev(ismember([ev.faultType], 'U')) = [];
ev([ev.depth] > DEPTH_MAX) = [];
ev([ev.lat] < latLim(1) | [ev.lat] > latLim(2) | [ev.lon] < lonLim(1) | [ev.lon] > lonLim(2)) = [];
[~, idx] = sort([ev.on]);  ev = ev(idx);
idx = 90:300;
idx = idx(ismember([ev(idx).faultType], 'R'));
[ev(idx).faultType] = deal('S');
ft = [ev.faultType];                           % masks computed AFTER sorting
bN = ft == 'N';  bS = ft == 'S';  bR = ft == 'R';
tB = [ev.on];
fprintf('before (%s): %d counted (N %d S %d R %d)\n', model, numel(ev), sum(bN), sum(bS), sum(bR));
clear Po_Clu

% check of the arrow: reverse share and rate before / after 25 Feb 2015
td = datenum(2015, 2, 25);
e1 = tB < td;  e2 = tB >= td;
fprintf('  to 25 Feb: n %d, R %d (%.1f%%), R rate %.2f/day\n', sum(e1), sum(bR & e1), ...
    100*sum(bR & e1)/sum(e1), sum(bR & e1)/(td - min(tB)));
fprintf('  from 25 Feb: n %d, R %d (%.1f%%), R rate %.2f/day\n', sum(e2), sum(bR & e2), ...
    100*sum(bR & e2)/sum(e2), sum(bR & e2)/(date_BF - td));

%% ---- after: final catalogue ----
T = readtable(fullfile(root, 'catalog', 'earthquakes_Focal_Mechanisms_1D.csv'), 'TextType', 'string');
t = datetime(T.time_utc, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSS');
cnt = t >= datetime(2015, 5, 19) & T.lat >= latLim(1) & T.lat <= latLim(2) & ...
      T.lon >= lonLim(1) & T.lon <= lonLim(2) & ...
      T.depth_km <= DEPTH_MAX & ismember(T.quality, ["A","B"]) & T.fault_type ~= "U";
E = T(cnt, :);  tE = t(cnt);  [tE, o] = sort(tE);  E = E(o, :);
aN = E.fault_type == "N";  aS = E.fault_type == "S";  aR = E.fault_type == "R";
fprintf('after: %d counted (N %d S %d R %d)\n', height(E), sum(aN), sum(aS), sum(aR));

%% ---- figure ----
FIG_W_MM = 170;  FIG_H_MM = 190;  FS = 8;  FS_PANEL = 9;  FS_LEGSM = 7;
figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 FIG_W_MM/25.4 FIG_H_MM/25.4], 'InvertHardcopy', 'off');
rowY = [0.555 0.07];  rowH = 0.40;
rng(1);
axial_calderaRim;

maps = gobjects(2,1);  curves = gobjects(2,1);
for row = 1:2
    % map, events in random order so no fault type is always on top
    ax = axes('Position', [0.08 rowY(row) 0.38 rowH]);  hold on; box on; grid on;
    if row == 1
        lon = [ev.lon]';  lat = [ev.lat]';  isN = bN';  isS = bS';  isR = bR';  lab = '(a)';
    else
        lon = E.lon;  lat = E.lat;  isN = aN;  isS = aS;  isR = aR;  lab = '(c)';
    end
    C = zeros(numel(lon), 3);  C(isN,:) = repmat(cN, sum(isN), 1);
    C(isS,:) = repmat(cS, sum(isS), 1);  C(isR,:) = repmat(cR, sum(isR), 1);
    p = randperm(numel(lon));
    scatter(lon(p), lat(p), DOT, C(p,:), 'filled', 'MarkerEdgeColor', 'none');
    plot(calderaRim(:,1), calderaRim(:,2), 'k', 'LineWidth', 1.5);
    plot(lonLim([1 2 2 1 1]), latLim([1 1 2 2 1]), 'k--', 'LineWidth', 1);
    % legend proxies: larger markers than the data dots
    hN = plot(NaN, NaN, 'o', 'MarkerFaceColor', cN, 'MarkerEdgeColor', 'none', 'MarkerSize', 4);
    hS = plot(NaN, NaN, 'o', 'MarkerFaceColor', cS, 'MarkerEdgeColor', 'none', 'MarkerSize', 4);
    hR = plot(NaN, NaN, 'o', 'MarkerFaceColor', cR, 'MarkerEdgeColor', 'none', 'MarkerSize', 4);
    xlim(mapLon); ylim(mapLat);
    pbaspect([diff(mapLon)*cosd(mean(mapLat)) diff(mapLat) 1]);
    set(ax, 'FontSize', FS, 'XTick', -130.000:0.005:-129.985, 'YTick', 45.940:0.005:45.955);
    xtickformat('%.3f');  ytickformat('%.3f');
    xlabel('Longitude (\circ)');  ylabel('Latitude (\circ)');
    lg = legend([hN hS hR], {sprintf('Normal (%d)', sum(isN)), sprintf('Strike-slip (%d)', sum(isS)), ...
        sprintf('Reverse (%d)', sum(isR))}, 'FontSize', FS_LEGSM, 'Location', 'southwest');
    set(lg, 'ItemTokenSize', [5 3]);
    text(ax, 0.03, 0.97, lab, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', FS_PANEL, ...
        'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 1);
    maps(row) = ax;

    % accumulated number
    ax2 = axes('Position', [0.55 rowY(row) 0.42 rowH]);  hold on; box on; grid on;
    if row == 1
        plot(tB(bN), 1:sum(bN), '-b', 'LineWidth', 2);
        plot(tB(bS), 1:sum(bS), '-g', 'LineWidth', 2);
        plot(tB(bR), 1:sum(bR), '-r', 'LineWidth', 2);
        datetick('x', 'mmm dd', 'keepticks');
        xlabel('Time Before 2015 Eruption');
        yl = ylim;
        plot([td td], yl(1) + [0.42 0.26]*diff(yl), 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
        plot(td, yl(1) + 0.26*diff(yl), 'kv', 'MarkerSize', 9, 'MarkerFaceColor', 'k', 'HandleVisibility', 'off');
        lab = '(b)';
    else
        plot(tE(aN), (1:sum(aN))', '-b', 'LineWidth', 2);
        plot(tE(aS), (1:sum(aS))', '-g', 'LineWidth', 2);
        plot(tE(aR), (1:sum(aR))', '-r', 'LineWidth', 2);
        xlim([datetime(2015,5,19) max(tE)]);
        xlabel('Time After 2015 Eruption');
        lab = '(d)';
    end
    ylabel('Accumulated Number');
    legend({'Normal', 'Strike-slip', 'Reverse'}, 'Location', 'northwest', 'FontSize', FS);
    set(ax2, 'FontSize', FS);
    text(ax2, 0.97, 0.03, lab, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', FS_PANEL, ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
    curves(row) = ax2;
end

% close the gap the maps' pbaspect leaves
drawnow;
for row = 1:2
    pos = getpixelposition(maps(row));  pb = get(maps(row), 'PlotBoxAspectRatio');  r = pb(1)/pb(2);
    if pos(3)/pos(4) > r, w = pos(4)*r; else, w = pos(3); end
    mapRight = pos(1) + (pos(3)-w)/2 + w;
    q = getpixelposition(curves(row));  fp = getpixelposition(gcf);
    nl = mapRight + 46;
    setpixelposition(curves(row), [nl, q(2), fp(3) - nl - 12, q(4)]);
end

outFile = fullfile(root, '03-output-graphics', sprintf('Figure12_before_after_final_%s.png', model));
exportgraphics(gcf, outFile, 'Resolution', 600, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
end
