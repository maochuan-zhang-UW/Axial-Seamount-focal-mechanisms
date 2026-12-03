%% Figure 9 -- journal-page layout, REGROUP2026 (final) catalogue
%
% Answers the review comment "can you fix this figure so that the circles take
% up most of the space and the figure is sized to fit a journal page.  The
% figure will become taller".
%
% Two changes from Figure09_StressInversion_qc2026_tight.m, which is left
% untouched, as are all the other Figure 9 scripts:
%
%   1. DATA. Reads tag `regroup`, the final regrouped catalogue.
%
%   2. LAYOUT. tiledlayout is replaced by explicit axes positions in inches.
%      tiledlayout reserves uniform tile boxes and its own padding, and the
%      measured result was a stereonet occupying only 48% of its tile width
%      (235 px of a 489 px tile in Figure09_StressInversion_qc2026_tight.png).
%      Positioning the axes directly removes that slack.
%
% SIZING. The figure is built in inches at AGU's full page width so that point
% sizes are physically correct on the printed page and nothing is rescaled on
% import. Placing the old render at 7.5 in wide gives a 0.60 in stereonet; this
% layout gives ~1.11 in, i.e. about 1.85x. That is more than the 1.5x asked for
% because 1.5x (a 0.90 in circle) only needs a 6.2 in wide figure, which would
% leave a blank strip down the page and lose the "take up most of the space"
% half of the comment. Set TARGET_RATIO below to 1.5 to get exactly 1.5x on a
% narrower figure; leave it empty to fill the page width.
%
% Output: 03-output-graphics/Figure09_StressInversion_regroup_page.png
%
% COLOR. Left in RGB, deliberately. AGU asks for CMYK so that print and online
% color match, but MATLAB has no CMYK export and AGU converts during
% production. The only colors here are the red/blue P/T symbols and the blue
% Mohr points, which convert without trouble.
%
% Inherited caveats, as in the sibling scripts: the group boundaries and the
% two plotting helpers are reconstructions (see Export_StressInput_ext2026.m).

clearvars; close all;

root = [fm4root ''];
addpath(fullfile(root, '01-scripts'));
addpath([fm4root '/external/Stressinverse/Programs_MATLAB']);

tag          = 'regroup';   % final stress inversion results (as archived on Zenodo)
BASELINE_IN  = 0.60;    % stereonet diameter of the current render, placed at 7.5 in
TARGET_RATIO = [];      % [] = fill the page width; or e.g. 1.5

periods    = {'Before', 'During', 'After'};
groupNames = {'West_North', 'West_South', 'East_Shallow', ...
              'East_Deep North', 'East_Deep South', 'ID_'};
groupLabel = {'Northwest', 'Southwest', 'Shallow East', ...
              'Deep Northeast', 'Deep Southeast', 'ID'};
periodLabels = {'(a)', '(b)', '(c)'};

%% === Geometry, inches ===
PAGE_W   = 170/25.4;   % AGU full-page figure width, 170 mm (the hard maximum)
MAX_H    = 228/25.4;   % AGU maximum figure height, 228 mm
marginL  = 0.10;  marginR = 0.06;
blockGap = 0.13;    % between the three period columns
panelGap = 0.03;    % between a stereonet and its Mohr circle
titleH   = 0.19;    % strip above each panel for the group / "N, R =" labels
rowGap   = 0.035;
topPad   = 0.34;    % for (a)(b)(c)
botPad   = 0.40;    % for the shared sigma legend

if isempty(TARGET_RATIO)
    W      = PAGE_W;
    blockW = (W - marginL - marginR - 2*blockGap)/3;
    panelW = (blockW - panelGap)/2;
else
    panelW = TARGET_RATIO * BASELINE_IN * 2.1/2;   % invert the xmax = 1.05 box
    blockW = 2*panelW + panelGap;
    W      = 3*blockW + 2*blockGap + marginL + marginR;
end
panelH = panelW;                        % square, so the focal sphere is full-bleed
rowH   = panelH + titleH + rowGap;
H      = 6*rowH + topPad + botPad;

if H > MAX_H
    error('Figure is %.1f mm tall; AGU allows %.0f mm.', H*25.4, MAX_H*25.4);
end

circleIn = panelW * 2/2.1;              % the sphere spans -1..1 inside -1.05..1.05
fprintf('\n=== Figure 9, %s ===\n', tag);
fprintf('  figure       %.2f x %.2f in  =  %.1f x %.1f mm  (AGU max 170 x 228)\n', ...
        W, H, W*25.4, H*25.4);
fprintf('  stereonet    %.3f in diameter  (%.2fx the %.2f in baseline)\n', ...
        circleIn, circleIn/BASELINE_IN, BASELINE_IN);

%% === Load the 18 inversions ===
outDir = fullfile(root, 'stress_inversion', 'output', tag);
R = struct('project', {}, 'tau', {}, 'strike', {}, 'dip', {}, 'rake', {}, ...
           'p_strike', {}, 'p_dip', {}, 'p_rake', {}, 'shape_ratio', {});
for g = 1:numel(groupNames)
    for p = 1:numel(periods)
        project = sprintf('%s_%s', groupNames{g}, periods{p});
        f = fullfile(outDir, [project '_Output_P.mat']);
        if exist(f, 'file')
            D = load(f);
            R(end+1) = struct('project', project, 'tau', D.tau_optimum, ...
                'strike', D.strike, 'dip', D.dip, 'rake', D.rake, ...
                'p_strike', D.principal_strike, 'p_dip', D.principal_dip, ...
                'p_rake', D.principal_rake, 'shape_ratio', D.shape_ratio); %#ok<SAGROW>
        end
    end
end
fprintf('  loaded       %d of %d inversions\n', numel(R), numel(groupNames)*numel(periods));

%% === Draw ===
set(groot, 'defaultAxesFontName', 'Helvetica', 'defaultTextFontName', 'Helvetica');
fig = figure('Units', 'inches', 'Position', [1 1 W H], ...
             'Color', 'w', 'InvertHardcopy', 'off');
set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 W H], 'PaperSize', [W H]);

nrm = @(x, y, w, h) [x/W, y/H, w/W, h/H];

for p = 1:numel(periods)
    blockX = marginL + (p-1)*(blockW + blockGap);

    annotation('textbox', nrm(blockX, H - topPad + 0.02, 0.8, 0.26), ...
        'String', periodLabels{p}, 'FontWeight', 'bold', 'FontSize', 10, ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle');

    for g = 1:numel(groupNames)
        rowTop  = H - topPad - (g-1)*rowH;
        panelY  = rowTop - titleH - panelH;
        idx     = find(strcmp({R.project}, sprintf('%s_%s', groupNames{g}, periods{p})), 1);

        % --- stereonet ---
        axes('Position', nrm(blockX, panelY, panelW, panelH)); %#ok<LAXES>
        axis off; hold on;
        if ~isempty(idx)
            plot_stress_no_figurev2(R(idx).tau, R(idx).strike, R(idx).dip, ...
                                    R(idx).rake, '', 1.05);
        else
            text(0.5, 0.5, 'N/A', 'HorizontalAlignment', 'center', 'FontSize', 8);
        end
        if p == 1
            title(groupLabel{g}, 'FontSize', 8, 'FontWeight', 'bold');
        end

        % --- Mohr circle ---
        axes('Position', nrm(blockX + panelW + panelGap, panelY, panelW, panelH)); %#ok<LAXES>
        axis off; hold on;
        if ~isempty(idx)
            plot_mohr_no_figurev2(R(idx).tau, R(idx).strike, R(idx).dip, ...
                R(idx).rake, R(idx).p_strike, R(idx).p_dip, R(idx).p_rake, '');
            title(sprintf('%d, R = %.2f', numel(R(idx).strike), R(idx).shape_ratio), ...
                  'FontSize', 8, 'FontWeight', 'normal');
        else
            text(0.5, 0.5, 'N/A', 'HorizontalAlignment', 'center', 'FontSize', 8);
        end
    end
end

%% === Shared principal-stress legend, bottom centre ===
legW = 1.9; legH = 0.24;
axL = axes('Position', nrm((W - legW)/2, 0.09, legW, legH));
hold(axL, 'on'); axis(axL, 'off'); xlim(axL, [0 3]); ylim(axL, [0 1]);
plot(axL, 0.18, 0.5, 'ko', 'MarkerSize', 6, 'LineWidth', 1.6);
text(axL, 0.38, 0.5, '\sigma_1', 'FontSize', 8, 'VerticalAlignment', 'middle');
plot(axL, 1.18, 0.5, 'kx', 'MarkerSize', 6, 'LineWidth', 1.6);
text(axL, 1.38, 0.5, '\sigma_2', 'FontSize', 8, 'VerticalAlignment', 'middle');
plot(axL, 2.18, 0.5, 'k+', 'MarkerSize', 6, 'LineWidth', 1.6);
text(axL, 2.38, 0.5, '\sigma_3', 'FontSize', 8, 'VerticalAlignment', 'middle');
plot(axL, [0.03 2.95 2.95 0.03 0.03], [0.06 0.06 0.94 0.94 0.06], 'k-', 'LineWidth', 0.8);

%% === Export ===
% .pdf is an AGU-accepted format and keeps the type as vector, so it is the
% file to submit. The .png is for the repository and for pasting into drafts;
% AGU does not accept .png.
% print, not exportgraphics: exportgraphics tight-crops and rescales the
% vector output (it produced an 83 mm page from a 170 mm figure), whereas
% print honours PaperSize, so the .pdf page is natively 170 mm wide and no
% one has to rescale it on import.
pdfFile = fullfile(root, '03-output-graphics', ...
                   ['Figure09_StressInversion_' tag '_page.pdf']);
set(fig, 'PaperPositionMode', 'manual', 'PaperUnits', 'inches', ...
         'PaperSize', [W H], 'PaperPosition', [0 0 W H]);
print(fig, pdfFile, '-dpdf', '-vector', '-r0');

pngFile = fullfile(root, '03-output-graphics', ...
                   ['Figure09_StressInversion_' tag '_page.png']);
exportgraphics(fig, pngFile, 'Resolution', 400, 'BackgroundColor', 'white');

fprintf('  raster       %.0f ppi at final size (AGU wants 300-600)\n', 400);
fprintf('  saved        %s\n', pdfFile);
fprintf('  saved        %s\n\n', pngFile);
set(groot, 'defaultAxesFontName', 'remove', 'defaultTextFontName', 'remove');
