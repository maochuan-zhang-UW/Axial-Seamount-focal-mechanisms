%% Figure S1, extended to 2026 -- epicentres for the seven CC regions R1-R7
%
% Identical to FigureS01_7regionsOverlap_review.m in layout, axis limits,
% colours, marker sizes, caldera rim, Voronoi boundaries and labelling. The
% only change is the input catalogue: E_Po_ALL_RT2026AGUV2.mat (Felix, 102,193
% events, 2015-01-22 to 2026-03-27) in place of the eleven pre-split per-region
% files in 02-data/A_ID/ (51,561 events, to 2021).
%
% Input:  E_Po_ALL_RT2026AGUV2.mat (Felix), kameanBoundary.mat (C, vx, vy)
% Output: 03-output-graphics/FigureS01_7regionsOverlap_review_ext2026.png
%
% ---------------------------------------------------------------------------
% How the regions are assigned
%
% The published figure reads eleven ready-made files, A_E1 ... A_W12, that were
% written when the regions were first defined. Those files do not exist for the
% 2022-2026 events, so the assignment is recomputed here from the frozen k-means
% centroids C in kameanBoundary.mat. Two rules, both verified against the
% published files before being used:
%
%   Main region.  An event belongs to the region of its nearest centroid.
%     Reproduces the published per-region counts exactly, and those counts are
%     the ones printed in Table S4:
%       R1 3885, R2 8023, R3 14413, R4 8301, R5 3557, R6 3189, R7 10193.
%     Centroid order in C is W1, W2, S1, E4, E3, E2, E1, so region R_k is
%     centroid 8-k.
%
%   Overlap zone.  The light-blue points are events within 0.5 km either side
%     of the boundary between two adjacent regions, i.e. the perpendicular
%     distance to the bisector of that centroid pair is under 0.5 km. Against
%     the published overlap files this gives
%       E12 1718 vs 1733, E23 11584 vs 11605,
%       E34 8346 vs 8474, W12 8628 vs 8642
%     i.e. within 0.2-1.5%. The small shortfall is because the published zones
%     were cut on the bounded Voronoi edge rather than the infinite bisector.
%
% The regions themselves are deliberately NOT recomputed on the 2015-2026
% distribution. Freezing them keeps continuity with the published cross
% correlation runs, the velocity-profile centroids and Table S4.
% ---------------------------------------------------------------------------

clear; close all

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

% 7 main regions
namesClusterv2 = {'R1','R2','R3','R4','R5','R6','R7'};

% 4 overlap zones, given as the centroid pair whose boundary they straddle
extraNames  = {'E12','E23','E34','W12'};
extraPairs  = {[7 6], [6 5], [5 4], [2 1]};
BUFFER_KM   = 0.5;

% which overlap zones are drawn behind each region (unchanged from published)
regionAdds = { {'E12'};              % R1
               {'E12','E23'};        % R2
               {'E23','E34'};        % R3
               {'E34'};              % R4
               {};                   % R5
               {'W12'};              % R6
               {'W12'} };            % R7

load(fullfile(root, '02-data', 'kameanBoundary.mat'))   % C, vx, vy

%% Load the merged polarity catalogue and project to the local km grid
fprintf('Loading E_Po_ALL_RT2026AGUV2.mat ...\n');
load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
fprintf('  %d events, %s to %s\n', numel(Felix), ...
    datestr(min([Felix.on]), 'yyyy-mm-dd'), ...
    datestr(max([Felix.on]), 'yyyy-mm-dd'));

Felix([Felix.SP_All] < 5) = [];
[xAll, yAll] = latlon2xy_no_rotate([Felix.lat], [Felix.lon]);
P  = [xAll', yAll'];
on = [Felix.on]';
clear Felix

date_EXT = datenum(2022, 1, 1);   % reporting split only

%% Nearest and second-nearest centroid for every event
nEv = size(P, 1);
D   = zeros(nEv, size(C, 1));
for c = 1:size(C, 1)
    D(:, c) = hypot(P(:,1) - C(c,1), P(:,2) - C(c,2));
end
[~, ord] = sort(D, 2);
nn1 = ord(:, 1);
nn2 = ord(:, 2);

%% Overlap zones: within BUFFER_KM of the boundary between the paired centroids
extraXY = struct();
for ii = 1:numel(extraNames)
    pr  = extraPairs{ii};
    a   = C(pr(1), :);
    b   = C(pr(2), :);
    mid = (a + b) / 2;
    nv  = (b - a) / norm(b - a);
    perp = abs((P - mid) * nv');

    inPair = (nn1 == pr(1) & nn2 == pr(2)) | (nn1 == pr(2) & nn2 == pr(1));
    sel    = inPair & perp < BUFFER_KM;
    extraXY.(extraNames{ii}) = P(sel, :);
    fprintf('  overlap %-4s n = %6d\n', extraNames{ii}, sum(sel));
end

%% Figure
figure;
set(gcf, 'Position', [1000 421 820 628], 'Color', 'white', ...
    'InvertHardcopy', 'off')
t = tiledlayout(2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

subplot_labels = arrayfun(@(x) ['(' char('a'+x-1) ')'], 1:8, ...
    'UniformOutput', false);

for kz = 1:7
    ax = nexttile;

    %% Main region: events whose nearest centroid is 8-kz
    sel = (nn1 == 8 - kz);
    XY  = P(sel, :);

    nOld = sum(on(sel) <  date_EXT);
    nNew = sum(on(sel) >= date_EXT);
    fprintf('  %-3s n = %6d   (to 2021: %6d, 2022-2026: %6d)\n', ...
        namesClusterv2{kz}, size(XY,1), nOld, nNew);

    scatter(XY(:,1), XY(:,2), 3, 'filled', ...
        'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', 'none');
    hold on;

    %% Overlap events
    lightColor = [0.75 0.75 0.95];
    regionsToAdd = regionAdds{kz};
    for ii = 1:length(regionsToAdd)
        XYextra = extraXY.(regionsToAdd{ii});
        scatter(XYextra(:,1), XYextra(:,2), 2, 'filled', ...
            'MarkerFaceColor', lightColor, 'MarkerEdgeColor', 'none');
    end

    %% Formatting
    axis equal; xlim([-3 3]); ylim([-4.5 4.5]);

    axial_calderaRim
    [calderaRim(:,2), calderaRim(:,1)] = ...
        latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));
    plot(calderaRim(:,2), calderaRim(:,1), 'k', 'LineWidth', 3)

    [vx, vy] = voronoi(C(:,1), C(:,2));
    plot(vx, vy, 'k-')

    title([namesClusterv2{kz}, ', ' num2str(size(XY,1)), ' Eqs'])
    set(gca, 'FontSize', 12)
    box on; grid on;

    %% Subplot label
    xlims = xlim; ylims = ylim;
    text(xlims(1)+0.2, ylims(2)-0.4, subplot_labels{kz}, ...
        'FontSize', 12, 'FontWeight', 'bold', 'BackgroundColor', 'w', ...
        'Margin', 2)

    %% Axis labels
    if kz == 1 || kz == 5
        ylabel('y (km)', 'FontSize', 12)
    end
    if kz >= 4 && kz <= 7
        xlabel('x (km)', 'FontSize', 12)
    end
end

%% Export
outFile = fullfile(root, '03-output-graphics', ...
    'FigureS01_7regionsOverlap_review_ext2026.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
