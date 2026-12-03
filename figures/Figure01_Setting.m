%% Split Figure 1, part 1 of 2: regional setting (old panels (a) and (c))
%
% Requested in William's comment on FM_ZhangV15.docx: (a) and (c) show the
% background details of the region, (b), (d) and (e) show the data, so make two
% figures at large scale. The other part is Figure02_Seismicity_split.m.
%
%   new (a) = old (a)  bathymetry, fissures, lava flows, OBSs, globe inset
%   new (b) = old (c)  AMC depth, S1-S4, Kent funnels, vents
%
% Derived from Figure01_5panel_ext2026.m, which is left untouched.
%
% COLOUR OPTIONS: set the environment variable FIG_SPLIT_OPT to A, B or C before
% running, and the output gains the suffix _optA etc. Unset or empty gives the V15
% colours. See 01-scripts/split_palette.m.
%
% Layout: 170 mm wide (AGU two-column maximum), both maps the same height, drawn
% with the same lon:lat scale factor. Every piece of text is FS pt except the
% panel letters, which are FS_PANEL pt.
%
% Output: 03-output-graphics/Figure01_Setting_split<suffix>.png (600 dpi)

clear; clc; close all;

root = [fm4root ''];
set(0, 'DefaultFigureVisible', 'off');

addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);
addpath([fm4root '/external/FM_ML/07-files']);

p = split_palette(getenv('FIG_SPLIT_OPT'));

FM_DATA = [fm4root '/external/FM/02-data/Alldata'];
OUT     = fullfile(root, '03-output-graphics');
outPng  = fullfile(OUT, ['Figure01_Setting_split' p.suffix '.png']);

grdFile = firstExisting({ ...
    fullfile(FM_DATA, 'Axial-em300-gmt-25m.grd'), ...
    [fm4root '/external/FM_ML/07-files/Axial-em300-gmt-25m.grd']});

FS       = 9;     % ticks, axis labels, annotations, legend, colorbars
FS_PANEL = 10;    % (a) (b)
LW_MIN   = 0.5;

%% Map extents. One lon:lat factor for both maps.
lonLimA = [-130.10 -129.90];   latLimA = [45.85 46.10];
lonLimC = [-130.061 -129.936]; latLimC = [45.878 46.051];
LAT_REF = mean(latLimA);
aspA = diff(lonLimA)*cosd(LAT_REF) / diff(latLimA);
aspC = diff(lonLimC)*cosd(LAT_REF) / diff(latLimC);

%% Layout in millimetres
FIG_W  = 170;
L_MARG = 15;  GAP_X = 15;  R_MARG = 3;  B_MARG = 14;  T_MARG = 3;
MAP_H  = (FIG_W - L_MARG - GAP_X - R_MARG) / (aspA + aspC);   % same height, fills the width
FIG_H  = B_MARG + MAP_H + T_MARG;
wA = MAP_H * aspA;   wC = MAP_H * aspC;
posA = [L_MARG,            B_MARG, wA, MAP_H];
posC = [L_MARG+wA+GAP_X,   B_MARG, wC, MAP_H];
fprintf('Canvas %.0f x %.1f mm; (a) %.1f x %.1f mm, (b) %.1f x %.1f mm\n', ...
    FIG_W, FIG_H, wA, MAP_H, wC, MAP_H);
assert(FIG_H <= 228, 'taller than the AGU maximum');
mm = @(q) q ./ [FIG_W FIG_H FIG_W FIG_H];

figure('Units', 'inches', 'Position', [1 1 FIG_W/25.4 FIG_H/25.4], ...
    'Color', 'w', 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');

%% =========================================================================
%  (a) Bathymetric map
%  =========================================================================
ax1 = axes('Position', mm(posA));

x = ncread(grdFile, 'x');  y = ncread(grdFile, 'y');  z = ncread(grdFile, 'z');
[X, Y] = meshgrid(x, y);
Z = reshape(z, [numel(x), numel(y)])';
x_idx = x >= lonLimA(1) & x <= lonLimA(2);
y_idx = y >= latLimA(1) & y <= latLimA(2);
ZA = double(Z(y_idx, x_idx));
zlimA = [min(ZA(:)) max(ZA(:))];

if p.isBase
    contourf(X(y_idx, x_idx), Y(y_idx, x_idx), ZA, 20, 'LineColor', 'none');
    colormap(ax1, bathyColormap(root, FM_DATA) * 0.7 + 0.3);
else
    image(ax1, x(x_idx), y(y_idx), shadedRelief(ZA, p.bathyRamp, zlimA));
    set(ax1, 'YDir', 'normal');
    colormap(ax1, p.bathyRamp);
    clim(ax1, zlimA);
end
hold on;

% Solid box: extent of the seismicity map, now Figure 2a
lat_box = [45.9142 45.9952 45.9952 45.9142];
lon_box = [-130.0438 -130.0438 -129.9649 -129.9649];
plot(lon_box([1 2 3 4 1]), lat_box([1 2 3 4 1]), '-', 'Color', p.box, 'LineWidth', p.boxWidth);
% Dashed box: extent of panel (b)
plot(lonLimC([1 1 2 2 1]), latLimC([1 2 2 1 1]), 'k--', 'LineWidth', 1.5);

fissure_plot = plotFissures(fullfile(FM_DATA, ...
    'Fissures2015/JdF_Axial_Clague/Axial-2015-fissures-points-geo-v2.txt'), true);
plotFissures(fullfile(FM_DATA, ...
    'Fissures2011/JdF_Axial_Clague/Axial-2011-fissures-points-geo-v2.txt'), true);
plotFissures(fullfile(FM_DATA, 'Axial-1998-Fissures.txt'), false);

axial_calderaRim;
plot(calderaRim(:,1), calderaRim(:,2), '-k', 'LineWidth', 2);

axial_lava2011;
for i = 1:numel(lava)
    lava_flow_2011 = fill(lava(i).xy(:,1), lava(i).xy(:,2), p.lava2011, ...
        'EdgeColor', 'none', 'FaceAlpha', p.lavaAlpha);
end
axial_lava2015;
for i = 1:numel(flow2015)
    lava_flow_2015 = fill(flow2015(i).lon, flow2015(i).lat, p.lava2015, ...
        'EdgeColor', 'none', 'FaceAlpha', p.lavaAlpha);
end
axial_lava1998;
for i = 1:numel(lava)
    lava_flow_1998 = fill(lava(i).xy(:,1), lava(i).xy(:,2), p.lava1998, ...
        'EdgeColor', 'none', 'FaceAlpha', p.lavaAlpha);
end

station = axial_stationsNewOrder;
station = station(1:7);
station_plot = plot([station.lon], [station.lat], 'sk', ...
    'MarkerFaceColor', 'k', 'MarkerSize', 4);

lgd1 = legend([station_plot, fissure_plot, lava_flow_1998, lava_flow_2011, lava_flow_2015], ...
    {'OBS', 'Fissures', 'Lava 1998', 'Lava 2011', 'Lava 2015'}, ...
    'Location', 'southwest', 'FontSize', FS);
set(lgd1, 'ItemTokenSize', [8 5], 'Box', 'on');

text(-130.040, 45.960, 'AXIAL CALDERA', 'FontSize', FS, 'Color', p.mapLabel, 'FontWeight', 'bold');
% NORTH RIFT sits west of its fissure, north of the dashed box and clear of the
% small lava patch at 46.03-46.045. SOUTH RIFT runs across the dashed box's lower
% edge, between the fissure and the 1998 lava.
text(-130.022, 46.053, 'NORTH RIFT', 'FontSize', FS, 'Color', 'k', 'Rotation', 70);
text(-129.979, 45.866, 'SOUTH RIFT', 'FontSize', FS, 'Color', 'k', 'Rotation', 75);

set(ax1, 'FontSize', FS, 'XTick', -130.10:0.05:-129.90, 'YTick', 45.85:0.05:46.10, ...
    'XTickLabelRotation', 0, 'Layer', 'top');
xlabel(ax1, 'Longitude', 'FontSize', FS);  ylabel(ax1, 'Latitude', 'FontSize', FS);
grid(ax1, 'on');  xlim(ax1, lonLimA);  ylim(ax1, latLimA);
pbaspect(ax1, [diff(lonLimA)*cosd(LAT_REF) diff(latLimA) 1]);
panelLetter(ax1, '(a)', FS_PANEL);

% Colorbar inside the map, west side at mid-height. Elevation in m in the grid,
% ticks relabelled as positive depth in km below sea level.
cb1 = colorbar(ax1, 'Location', 'manual', 'Position', ...
    mm([posA(1) + 0.03*posA(3), posA(2) + 0.42*posA(4), 0.03*posA(3), 0.22*posA(4)]));
cl1 = caxis(ax1);
tk1 = ceil(cl1(1)/200)*200 : 200 : floor(cl1(2)/200)*200;
set(cb1, 'Ticks', tk1, 'TickLabels', compose('%.1f', -tk1(:)/1000), ...
    'AxisLocation', 'in', 'Color', 'k', 'Box', 'on', 'FontSize', FS);
title(cb1, '(km)', 'FontSize', FS, 'FontWeight', 'normal');
cb1.Title.Units = 'normalized';  cb1.Title.HorizontalAlignment = 'left';
cb1.Title.Position(1) = 0;

% Globe inset, top right of the map, above the dashed box so it hides no corner
insetPng = fullfile(root, '02-data', 'globe_inset.png');
if isfile(insetPng)
    inset_ax = axes('Position', mm([posA(1) + 0.66*posA(3), posA(2) + 0.81*posA(4), ...
                                    0.34*posA(3), 0.185*posA(4)]));
    [img, ~, alphaCh] = imread(insetPng);
    if p.greyGlobe
        img = greyExceptRed(img);
    end
    image(inset_ax, img, 'AlphaData', alphaCh);
    axis(inset_ax, 'image', 'off');
else
    warning('no cached globe inset: %s', insetPng);
end

%% =========================================================================
%  (b) Magma-reservoir map (old (c))
%  =========================================================================
% Sources are documented in Figure01_5panel_ext2026.m.
ax5 = axes('Position', mm(posC));
hold(ax5, 'on');  box(ax5, 'on');

xiC = x >= lonLimC(1) - 0.005 & x <= lonLimC(2) + 0.005;
yiC = y >= latLimC(1) - 0.005 & y <= latLimC(2) + 0.005;
Zc  = double(Z(yiC, xiC));
if p.panelBHypso
    image(ax5, x(xiC), y(yiC), shadedRelief(Zc, p.bathyRamp, zlimA));
else
    shade = hillshade(Zc);
    grey  = 0.62 + 0.33 * shade;
    image(ax5, x(xiC), y(yiC), repmat(grey, 1, 1, 3));
end
set(ax5, 'YDir', 'normal');

% AMC depth below the seafloor
amcS = load(fullfile(FM_DATA, 'magma_chamber_dimensions/axial_amc_Arnulf.mat'), 'axial_amc');
amcC = amcS.axial_amc;
depC = amcC.top - amcC.bathy;
depC((amcC.top - amcC.bot) == 0) = NaN;
AMC_LEV = 1.0:0.1:2.5;
contourf(ax5, amcC.lon, amcC.lat, depC, AMC_LEV, 'LineColor', 'none', 'FaceAlpha', 0.85);
colormap(ax5, p.amcRamp);  clim(ax5, p.amcClim);
contour(ax5, amcC.lon, amcC.lat, depC, 1.25:0.25:2.25, 'LineColor', p.amcLine, ...
    'LineWidth', LW_MIN);
contour(ax5, amcC.lon, amcC.lat, double(isfinite(depC)), [0.5 0.5], ...
    'LineColor', p.amcLine, 'LineWidth', 1);

% Eruptive fissures
FISS_STYLE = {'-', 'Color', p.fissure2, 'LineWidth', 1.5};
plotFissures(fullfile(FM_DATA, ...
    'Fissures2015/JdF_Axial_Clague/Axial-2015-fissures-points-geo-v2.txt'), true, FISS_STYLE{:});
plotFissures(fullfile(FM_DATA, ...
    'Fissures2011/JdF_Axial_Clague/Axial-2011-fissures-points-geo-v2.txt'), true, FISS_STYLE{:});
plotFissures(fullfile(FM_DATA, 'Axial-1998-Fissures.txt'), false, FISS_STYLE{:});

axial_calderaRim;
plot(ax5, calderaRim(:,1), calderaRim(:,2), 'k-', 'LineWidth', 2);

% Kent et al. (2025) funnels A and B plus the central sills
KF = load(fullfile(root, '02-data', 'Kent2025_funnels.mat'));
for fn = {'A', 'B', 'sill1', 'sill2', 'sill3', 'sill4'}
    P = KF.(fn{1});
    brk = [0; find(isnan(P(:,1))); size(P,1)+1];
    for q = 1:numel(brk)-1
        seg = P(brk(q)+1:brk(q+1)-1, :);
        if size(seg,1) < 3, continue; end
        if startsWith(fn{1}, 'sill')
            % shading only: their vector paths contain long closing strokes
            fill(ax5, seg(:,1), seg(:,2), p.funnel, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
        else
            fill(ax5, seg(:,1), seg(:,2), p.funnel, 'FaceAlpha', 0.18, ...
                'EdgeColor', p.funnel, 'LineWidth', 0.8);
        end
    end
end
funTxt = {'FontSize', FS, 'FontWeight', 'bold', 'Color', p.funnelTxt, ...
          'BackgroundColor', 'w', 'Margin', 0.5, ...
          'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle'};
text(ax5, -130.0335, 46.0330, 'Funnel A', funTxt{:});
text(ax5, -129.962,  45.9050, 'Funnel B', funTxt{:});

% Hydrothermal vents
VENTS = KF.vents;
plot(ax5, VENTS(:,1), VENTS(:,2), '^', 'MarkerSize', 6, ...
    'MarkerFaceColor', p.vent, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
ventTxt = {'FontSize', FS, 'Color', 'k', 'BackgroundColor', 'w', 'Margin', 0.5};
text(ax5, -130.02524, 45.9870, 'CASM', ventTxt{:}, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax5, -130.0109, 45.9270, 'ASHES', ventTxt{:}, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax5, -129.9870, 45.9140, 'ID', ventTxt{:}, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

% S1-S4 on the AMC's four shallow highs
S_LAB = {'S1', -129.9693, 45.9298, 'center'; ...
         'S2', -129.9790, 45.9459, 'left'; ...
         'S3', -129.9972, 45.9740, 'center'; ...
         'S4', -130.0168, 46.0029, 'center'};
for k = 1:size(S_LAB, 1)
    text(ax5, S_LAB{k,2}, S_LAB{k,3}, S_LAB{k,1}, 'FontSize', FS, ...
        'FontWeight', 'bold', 'Color', p.sLabel, 'BackgroundColor', 'w', ...
        'Margin', 0.5, 'HorizontalAlignment', S_LAB{k,4}, 'VerticalAlignment', 'middle');
end

xlim(ax5, lonLimC);  ylim(ax5, latLimC);
pbaspect(ax5, [diff(lonLimC)*cosd(LAT_REF) diff(latLimC) 1]);
set(ax5, 'FontSize', FS, 'XTick', -130.04:0.04:-129.94, 'YTick', 45.9:0.05:46.05, ...
    'XTickLabelRotation', 0, 'Layer', 'top');
xlabel(ax5, 'Longitude', 'FontSize', FS);
ylabel(ax5, 'Latitude',  'FontSize', FS);
panelLetter(ax5, '(b)', FS_PANEL);

% AMC depth colorbar inside the map, top right, shallow at the top. In the options
% the colour limits are 0-2.5 km so that the scale matches Figure 2a; the bar shows
% only the 1-2.5 km part that the AMC occupies.
cb5 = colorbar(ax5, 'Location', 'manual', 'Position', ...
    mm([posC(1) + posC(3) - 2.5 - 0.045*posC(3), posC(2) + 0.94*posC(4) - 0.28*posC(4), ...
        0.045*posC(3), 0.28*posC(4)]));
set(cb5, 'Limits', [1 2.5], 'Ticks', 1.0:0.5:2.5, 'FontSize', FS, 'AxisLocation', 'in', ...
    'Color', 'k', 'Box', 'on', 'Direction', 'reverse');
ylabel(cb5, 'AMC depth (km)', 'FontSize', FS);

%% Export
print(outPng, '-dpng', '-r600');
fprintf('Saved %s\n', outPng);

%% ------------------------------------------------------------------------
function panelLetter(ax, s, fs)
% Same style and same corner on every panel of both split figures
text(ax, 0.015, 0.985, s, 'Units', 'normalized', 'FontSize', fs, 'FontWeight', 'bold', ...
    'Color', 'k', 'BackgroundColor', 'w', 'Margin', 0.5, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

function s = hillshade(Zg)
% 0-1 hillshade of a 25 m grid, lit from the north-west
[gx, gy] = gradient(Zg, 25, 25);
nrm  = sqrt(gx.^2 + gy.^2 + 1);
Lsun = [-1 1 1.5] / norm([-1 1 1.5]);
s = (-gx*Lsun(1) - gy*Lsun(2) + Lsun(3)) ./ nrm;
s = (s - prctile(s(:), 1)) / diff(prctile(s(:), [1 99]));
s = min(max(s, 0), 1);
end

function rgb = shadedRelief(Zg, cmap, zlim)
% Depth colour from cmap, darkened or lightened by the hillshade
t = (Zg - zlim(1)) / diff(zlim);
t = min(max(t, 0), 1);
idx = 1 + round(t * (size(cmap, 1) - 1));
s = 0.72 + 0.38 * hillshade(Zg);
rgb = zeros([size(Zg) 3]);
for c = 1:3
    ch = cmap(:, c);
    rgb(:,:,c) = min(reshape(ch(idx), size(Zg)) .* s, 1);
end
end

function img = greyExceptRed(img)
% Land to neutral grey, keeping the red star that marks Axial
d = double(img);
isRed = d(:,:,1) > 1.5*d(:,:,2) & d(:,:,1) > 1.5*d(:,:,3);
g = 0.3*d(:,:,1) + 0.59*d(:,:,2) + 0.11*d(:,:,3);
for c = 1:3
    ch = d(:,:,c);
    gc = g;
    ch(~isRed) = gc(~isRed);
    d(:,:,c) = ch;
end
img = cast(d, class(img));
end

function q = firstExisting(candidates)
q = '';
for k = 1:numel(candidates)
    if isfile(candidates{k}), q = candidates{k}; return; end
end
error('none of these exist:\n  %s', strjoin(candidates, sprintf('\n  ')));
end

function cmap = bathyColormap(root, dataDir)
% As in Figure01_5panel_ext2026.m: ColormapZMC.mat if it can be found, else jet.
candidates = { ...
    fullfile(root, 'ColormapZMC.mat'), ...
    fullfile(root, '02-data', 'ColormapZMC.mat'), ...
    fullfile(dataDir, 'ColormapZMC.mat'), ...
    fullfile(getenv('HOME'), 'Downloads', 'ColormapZMC.mat')};
for k = 1:numel(candidates)
    if isfile(candidates{k})
        S = load(candidates{k}, 'ColormapZMC');
        cmap = S.ColormapZMC;
        fprintf('  bathymetry colormap: %s\n', candidates{k});
        return
    end
end
warning('ColormapZMC.mat not found; panel (a) uses jet.');
cmap = jet(256);
end

function h = plotFissures(file, hasHeader, varargin)
if isempty(varargin), varargin = {'k-', 'LineWidth', 1}; end
h = gobjects(1);
if ~isfile(file)
    warning('fissure file not found, skipped:\n  %s', file);
    return
end
if hasHeader
    d = importdata(file);  d = d.data;
else
    d = load(file);
end
ids = unique(d(:,1));
for i = 1:numel(ids)
    seg = d(d(:,1) == ids(i), :);
    h = plot(seg(:,2), seg(:,3), varargin{:});
end
end
