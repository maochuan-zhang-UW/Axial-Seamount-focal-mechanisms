%% Figure 4 (V15 numbering; old Figure 3): station polarities on the West wall
%
% Copy of Figure03_Po_final.m (left untouched) following William's comment on V15:
% the polarity colorbar is replaced by a key of red and blue boxes. Same data, same
% event selection, same tick positions, same colours.
%
% Also authored at final printed size (170 mm wide, AGU two-column maximum) with the
% same type sizes as Figures 1 and 2: the original was built about 330 mm wide, so
% its labels printed near 6 pt.
%
% Output: 03-output-graphics/Figure04_Polarity_boxes.png (600 dpi)

clear; clc; close all;
root = [fm4root ''];
set(0, 'DefaultFigureVisible', 'off');

FS       = 9;     % ticks, axis labels, annotations, key
FS_PANEL = 10;    % (a) (b)
RED  = [1 0 0];   % +1, as in the original colormap
BLUE = [0 0 1];   % -1

%% Data
load([fm4root '/external/FM/02-data/F_Cl_W.mat'], 'Po_Clu');
Po_Clu([Po_Clu.PoALL] < 7) = [];
[~, I] = sort([Po_Clu.on], 'ascend');
Po_Clu = Po_Clu(I);

fields = {'Po_AS1', 'Po_AS2', 'Po_CC1', 'Po_EC1', 'Po_EC2', 'Po_EC3', 'Po_ID1'};
stationNames = cellfun(@(f) ['AX' f(4:end)], fields, 'UniformOutput', false);
nEv = numel(Po_Clu);
M = zeros(nEv, numel(fields));
for i = 1:numel(fields)
    M(:, i) = [Po_Clu.(fields{i})];
end
% The key shows only two colours, so this must really be a two-valued matrix.
assert(all(ismember(M(:), [-1 1])), 'polarity matrix holds values other than +1 and -1');
fprintf('%d events, %s to %s; +1 %d, -1 %d\n', nEv, ...
    datestr(Po_Clu(1).on, 'yyyy-mm-dd'), datestr(Po_Clu(end).on, 'yyyy-mm-dd'), ...
    sum(M(:) == 1), sum(M(:) == -1));

ZOOM = 900:1000;                     % events shown in (b)
ERUPTION = [datenum(2015, 4, 24, 6, 0, 0), datenum(2015, 5, 19, 0, 0, 0)];

%% Layout in millimetres
FIG_W = 170;  FIG_H = 125;
L_MARG = 20;  GAP_X = 22;  R_MARG = 9;  B_MARG = 21;  T_MARG = 9;
axW = (FIG_W - L_MARG - GAP_X - R_MARG) / 2;
axH = FIG_H - B_MARG - T_MARG;
mm = @(q) q ./ [FIG_W FIG_H FIG_W FIG_H];

figure('Units', 'inches', 'Position', [1 1 FIG_W/25.4 FIG_H/25.4], ...
    'Color', 'w', 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');
cmap = [BLUE; RED];

%% (a) All events
axA = axes('Position', mm([L_MARG, B_MARG, axW, axH]));
imagesc(axA, M);
colormap(axA, cmap);  clim(axA, [-1 1]);
ticksA = 1:200:nEv;
set(axA, 'YTick', ticksA, 'YTickLabel', datestr([Po_Clu(ticksA).on], 'dd/mm/yyyy'), ...
    'YTickLabelRotation', 45, 'XTick', 1:numel(fields), 'XTickLabel', stationNames, ...
    'XTickLabelRotation', 45, 'FontSize', FS);
xlabel(axA, 'Stations', 'FontSize', FS);
ylabel(axA, 'Date', 'FontSize', FS);
hold(axA, 'on');
rectangle(axA, 'Position', [0.5, ZOOM(1) - 0.5, numel(fields), numel(ZOOM)], ...
    'EdgeColor', 'g', 'LineWidth', 2, 'Clipping', 'off');
panelLetter(axA, '(a)', FS_PANEL);

%% (b) The events around the 2015 eruption
Pz = Po_Clu(ZOOM);
axB = axes('Position', mm([L_MARG + axW + GAP_X, B_MARG, axW, axH]));
imagesc(axB, M(ZOOM, :));
colormap(axB, cmap);  clim(axB, [-1 1]);
ticksB = 1:15:numel(Pz);
set(axB, 'YTick', ticksB, 'YTickLabel', datestr([Pz(ticksB).on], 'dd/mm/yyyy'), ...
    'YTickLabelRotation', 45, 'XTick', 1:numel(fields), 'XTickLabel', stationNames, ...
    'XTickLabelRotation', 45, 'FontSize', FS);
xlabel(axB, 'Stations', 'FontSize', FS);
ylabel(axB, 'Date', 'FontSize', FS);
hold(axB, 'on');
pos = interp1([Pz.on], 1:numel(Pz), ERUPTION, 'linear', 'extrap');
labels = {'Start', 'End'};
for k = 1:2
    line(axB, [0.5, numel(fields) + 0.5], pos(k) * [1 1], 'Color', 'g', ...
        'LineStyle', '--', 'LineWidth', 1.5);
    text(axB, numel(fields) + 0.58, pos(k), labels{k}, 'FontSize', FS, 'Color', 'k', ...
        'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
end
fprintf('(b) spans %s to %s; Start at row %.1f, End at row %.1f\n', ...
    datestr(Pz(1).on, 'yyyy-mm-dd'), datestr(Pz(end).on, 'yyyy-mm-dd'), pos);
panelLetter(axB, '(b)', FS_PANEL);

%% Key: red and blue boxes, centred above the panels
axKey = axes('Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 FIG_W], 'YLim', [0 FIG_H]);
hold(axKey, 'on');
BOX_W = 5;  BOX_H = 3.2;  yBox = FIG_H - 6.2;  yTxt = yBox + BOX_H/2;
xStart = 53;
text(axKey, xStart, yTxt, 'Polarity:', 'FontSize', FS, 'FontWeight', 'bold', ...
    'VerticalAlignment', 'middle');
rectangle(axKey, 'Position', [xStart + 15, yBox, BOX_W, BOX_H], ...
    'FaceColor', RED, 'EdgeColor', 'k', 'LineWidth', 0.5);
text(axKey, xStart + 21.5, yTxt, 'Up (+1)', 'FontSize', FS, 'VerticalAlignment', 'middle');
rectangle(axKey, 'Position', [xStart + 37, yBox, BOX_W, BOX_H], ...
    'FaceColor', BLUE, 'EdgeColor', 'k', 'LineWidth', 0.5);
text(axKey, xStart + 43.5, yTxt, 'Down (-1)', 'FontSize', FS, 'VerticalAlignment', 'middle');

%% Export
outPng = fullfile(root, '03-output-graphics', 'Figure04_Polarity_boxes.png');
print(outPng, '-dpng', '-r600');
fprintf('Saved %s\n', outPng);

%% ------------------------------------------------------------------------
function panelLetter(ax, s, fs)
% Same style and corner as Figures 1 and 2
text(ax, 0.015, 0.985, s, 'Units', 'normalized', 'FontSize', fs, 'FontWeight', 'bold', ...
    'Color', 'k', 'BackgroundColor', 'w', 'Margin', 0.5, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end
