%% Split Figure 1, part 2 of 2: the seismicity data (old panels (b), (d), (e))
%
% ESCARGOT VERSION (2026-11-15): identical to Figure02_Seismicity_split.m except
% that panel (a) also marks the Escargot vent (ID field), where the OOI vent-fluid
% temperature probe RS03INT1-MJ03C-10-TRHPHA301 sits. Position 45.926367 N,
% -129.979205 E, from the OOI asset-management sheet RS03INT1_Deploy.csv
% (deployments 1-9, 2014-2025, all within 3 m of each other; about 1514 m depth)
% and the netCDF geospatial attributes. It is 117 m WNW of the MJ03D node.
%
% Requested in William's comment on FM_ZhangV15.docx. The other part is
% Figure01_Setting_split.m. If this becomes Figure 2 the later main figures all
% move up by one.
%
%   new (a) = old (b)  seismicity map coloured by depth, regions R1-R7
%   new (b) = old (d)  magnitude histogram
%   new (c) = old (e)  cross-section at y = -1.4 km (+-0.5 km) in the rotated frame
%
% Derived from Figure01_5panel_ext2026.m, which is left untouched.
%
% Panel (c) follows William's comment on V15: no separate strip, the seafloor is
% drawn on the section at the same 1:1 scale, and both caldera edges are marked.
% ASSUMPTION: depth 0 is set at the caldera floor along the profile, because the
% catalogue's depth datum is not documented and its shallowest events sit there.
% The west edge is the rim crossing; the east edge (x = 1.9 km) was chosen by the
% author, because the rim line stops short of the section on that side.
%
% COLOUR OPTIONS: set the environment variable FIG_SPLIT_OPT to A, B or C before
% running, and the output gains the suffix _optA etc. Unset or empty gives the V15
% colours. See 01-scripts/split_palette.m.
%
% Layout: 170 mm wide (AGU two-column maximum). The map fills the left column,
% and the histogram and the 1:1 section share the right column, which together
% span the map's height. Every piece of text is FS pt except the panel letters,
% which are FS_PANEL pt.
%
% Output: 03-output-graphics/Figure02_Seismicity_split<suffix>.png (600 dpi)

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
outPng  = fullfile(OUT, ['Figure02_Seismicity_split_Escargot' p.suffix '.png']);

grdFile = firstExisting({ ...
    fullfile(FM_DATA, 'Axial-em300-gmt-25m.grd'), ...
    [fm4root '/external/FM_ML/07-files/Axial-em300-gmt-25m.grd']});

FS       = 9;     % ticks, axis labels, annotations, colorbars
FS_PANEL = 10;    % (a) (b) (c)
LW_MIN   = 0.5;

%% Catalogue
S = load(fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'), 'Felix');
Felix = S.Felix;  clear S;
nEv = numel(Felix);
lat_all = [Felix.lat];  lon_all = [Felix.lon];
dep_all = [Felix.depth]; mw_all  = [Felix.Mw];  id_all = [Felix.ID];
assert(isequal(numel(lat_all), numel(lon_all), numel(dep_all), ...
               numel(mw_all),  numel(id_all),  nEv), ...
    'a Felix field contains empties; the [Felix.f] arrays are misaligned');
mw_all(mw_all < -8) = NaN;
fprintf('%d events, %s to %s, %d with a magnitude\n', nEv, ...
    datestr(min([Felix.on]), 'yyyy-mm-dd'), datestr(max([Felix.on]), 'yyyy-mm-dd'), ...
    sum(isfinite(mw_all)));

%% Region counts, from the frozen centroids
load(fullfile(root, '02-data', 'kameanBoundary.mat'), 'C', 'vx', 'vy');
[x_all, y_all] = latlon2xy_no_rotate(lat_all, lon_all);
d2 = (x_all(:) - C(:,1)').^2 + (y_all(:) - C(:,2)').^2;
[~, regIdx] = min(d2, [], 2);
regCount = accumarray(regIdx, 1, [size(C,1) 1]);
namesCluster = {'R7', 'R6', 'R5', 'R4', 'R3', 'R2', 'R1'};   % centroid order
regReport = [namesCluster; num2cell(regCount')];
fprintf('region counts:');  fprintf(' %s=%d', regReport{:});
fprintf('  (sum %d)\n', sum(regCount));

%% Rotated frame of the cross-section
rot_d   = -20;
lat0_d  = 45.9547;  lon0_d = -130.0089;
xltkm_d = 111.19;   xlnkm_d = xltkm_d * cosd(lat0_d);
snr_d   = sind(rot_d);  csr_d = cosd(rot_d);
Y_SLICE = -1.4;   HALF_W = 0.5;   X_SEC = [-3 3];
X_EAST_EDGE = 1.9;   % km along the section, chosen by the author

%% Layout in millimetres
FIG_W  = 170;
L_MARG = 15;  R_MARG = 3;  B_MARG = 12;  T_MARG = 3;
ROW_GAP = 12;  COL_GAP = 14;
MAP_XLIM = [-2.7 3.4];  MAP_YLIM = [-4.5 4.5];
SEC_YLIM = [-0.5 2.5];   % headroom above depth 0 for the seafloor and the letter

% Width is the constraint, so the map height sets how the 170 mm is shared: a
% taller map narrows the right column, and the 1:1 section with it.
mapH = 105;
mapW = mapH * diff(MAP_XLIM) / diff(MAP_YLIM);   % 1:1
colX = L_MARG + mapW + COL_GAP;
colW = FIG_W - colX - R_MARG;
secH = colW * diff(SEC_YLIM) / diff(X_SEC);      % 1:1

posMap   = [L_MARG, B_MARG, mapW, mapH];
posSec   = [colX, B_MARG, colW, secH];
histY    = B_MARG + secH + ROW_GAP;
posHist  = [colX, histY, colW, B_MARG + mapH - histY];
FIG_H    = B_MARG + mapH + T_MARG;
fprintf('Canvas %.0f x %.1f mm; map %.1f x %.1f, histogram %.1f x %.1f, section %.1f x %.1f mm\n', ...
    FIG_W, FIG_H, mapW, mapH, posHist(3), posHist(4), colW, secH);
assert(FIG_H <= 228, 'taller than the AGU maximum');
mm = @(q) q ./ [FIG_W FIG_H FIG_W FIG_H];

figure('Units', 'inches', 'Position', [1 1 FIG_W/25.4 FIG_H/25.4], ...
    'Color', 'w', 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');

%% =========================================================================
%  (a) Seismicity map coloured by depth (old (b))
%  =========================================================================
ax2 = axes('Position', mm(posMap));
hold on;  box on;

shallow = dep_all <= 2;
scatter(x_all(shallow), y_all(shallow), 1, dep_all(shallow), 'filled');
colormap(ax2, p.depthRamp);
clim(ax2, [0 2.5]);
daspect(ax2, [1 1 1]);  xlim(MAP_XLIM);  ylim(MAP_YLIM);

for i = 1:7
    if strcmp(namesCluster{i}, 'R4')    % between the MJ03E and AXAS1 labels
        tx = C(i,1) - 0.22;  ty = C(i,2) + 0.17;  hAl = 'right';  vAl = 'middle';
    elseif strcmp(namesCluster{i}, 'R6')
        tx = C(i,1) - 0.28;  ty = C(i,2);  hAl = 'right';  vAl = 'middle';
    elseif strcmp(namesCluster{i}, 'R2')
        tx = C(i,1) + 0.20;  ty = C(i,2);  hAl = 'left';   vAl = 'middle';
    else
        tx = C(i,1);  ty = C(i,2) + 0.22;  hAl = 'center';  vAl = 'bottom';
    end
    text(tx, ty, namesCluster{i}, ...
        'HorizontalAlignment', hAl, 'VerticalAlignment', vAl, ...
        'FontWeight', 'bold', 'FontSize', FS, 'BackgroundColor', 'w', 'Margin', 0.5);
end
plot(C(:,1), C(:,2), 'kx', 'MarkerSize', 11, 'LineWidth', 2);
plot(vx, vy, 'k-.');

axial_calderaRim;
[rimY, rimX] = latlon2xy_no_rotate(calderaRim(:,2), calderaRim(:,1));
plot(rimY, rimX, 'k', 'LineWidth', 2);

sta = axial_stationsNewOrder;  sta = sta(1:7);
for i = 1:numel(sta)
    [sx, sy] = latlon2xy_no_rotate(sta(i).lat, sta(i).lon);
    plot(sx, sy, 'sk', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
    if strcmp(sta(i).name, 'AXCC1')    % to the right it would cover the R2 centroid
        text(sx, sy + 0.30, sta(i).name, 'FontSize', FS, 'BackgroundColor', 'w', ...
            'Margin', 0.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    else
        text(sx + 0.21, sy, sta(i).name, 'FontSize', FS, ...
            'BackgroundColor', 'w', 'Margin', 0.5, 'VerticalAlignment', 'middle');
    end
end

% BOTPT sites. Coordinates are those of the OBS on the same seafloor node.
BOTPT = struct( ...
    'name', {'MJ03F', 'MJ03E', 'MJ03D', 'MJ03B'}, ...
    'lat',  {45.954681, 45.939671, 45.925732, 45.933769}, ...
    'lon',  {-130.008896, -129.973801, -129.977997, -130.014099}, ...
    'dx',   {-0.21, -0.21, 0, 0}, ...
    'dy',   {0, 0, -0.24, -0.24}, ...
    'ha',   {'right', 'right', 'center', 'center'}, ...
    'va',   {'middle', 'middle', 'top', 'top'});
for i = 1:numel(BOTPT)
    [bx, by] = latlon2xy_no_rotate(BOTPT(i).lat, BOTPT(i).lon);
    plot(bx, by, '^', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', p.botpt, ...
        'MarkerSize', 11, 'LineWidth', 1.5);
    text(bx + BOTPT(i).dx, by + BOTPT(i).dy, BOTPT(i).name, ...
        'FontSize', FS, 'Color', p.botpt, 'FontWeight', 'bold', ...
        'BackgroundColor', 'w', 'Margin', 0.5, ...
        'HorizontalAlignment', BOTPT(i).ha, 'VerticalAlignment', BOTPT(i).va);
end

% Escargot vent (OOI TRHPHA301), drawn above the MJ03D triangle it nearly overlaps
ESC_LAT = 45.926367;  ESC_LON = -129.979205;
[ex, ey] = latlon2xy_no_rotate(ESC_LAT, ESC_LON);
plot(ex, ey, 'p', 'MarkerSize', 10, 'MarkerFaceColor', [0.85 0.10 0.10], ...
    'MarkerEdgeColor', 'k', 'LineWidth', LW_MIN);
% No text label: it covered the R5 label. The red star is named in the caption.
fprintf('Escargot at x = %.3f, y = %.3f km\n', ex, ey);

% The earthquakes behind the polarity-matrix example (V15 Figure 2c)
highlight_ids = [1225535;1341701;1334022;1225960;1316811;1321478;1315292; ...
                 1315619;1346145;1340523;1335762;1346359;1501394;1336032; ...
                 1225536;1343586;1347474;1325518;1340556;1315224;1330369; ...
                 1225831;1327219;1328527;1298463;1312638];
hi = find(ismember(id_all, highlight_ids));
fprintf('highlighted events found: %d of %d\n', numel(hi), numel(highlight_ids));
if numel(hi) > 1
    scatter(x_all(hi(2:end)), y_all(hi(2:end)), 5, p.highlightOth, 'filled');
end
if ~isempty(hi)
    scatter(x_all(hi(1)), y_all(hi(1)), 15, p.highlightOne, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', LW_MIN);
end

% Trace of the cross-section
x_cs_rot = linspace(X_SEC(1), X_SEC(2), 200);
dlat_cs  = csr_d * Y_SLICE - snr_d * x_cs_rot;
dlon_cs  = snr_d * Y_SLICE + csr_d * x_cs_rot;
plot(dlon_cs, dlat_cs, '--', 'Color', p.trace, 'LineWidth', 1.5);
plot(dlon_cs(end), dlat_cs(end), '>', 'Color', p.trace, 'MarkerSize', 5, 'MarkerFaceColor', p.trace);

set(ax2, 'FontSize', FS);
xlabel(ax2, 'x (km)', 'FontSize', FS);  ylabel(ax2, 'y (km)', 'FontSize', FS);
grid(ax2, 'on');  box(ax2, 'on');
panelLetter(ax2, '(a)', FS_PANEL);
climB = clim(ax2);

cb2 = colorbar(ax2, 'Location', 'manual', 'Position', ...
    mm([posMap(1) + 0.88*posMap(3), posMap(2) + 0.66*posMap(4), ...
        0.035*posMap(3), 0.28*posMap(4)]));
set(cb2, 'AxisLocation', 'in', 'Color', 'k', 'Box', 'on', 'FontSize', FS);
ylabel(cb2, 'Depth (km)', 'FontSize', FS);

%% =========================================================================
%  (b) Magnitude histogram (old (d))
%  =========================================================================
ax3 = axes('Position', mm(posHist));
hold on;  box on;

mw_valid = mw_all(isfinite(mw_all));
% Bin edges half a bin off the tenths: the post-2022 catalogue is reported to
% 0.1, and edges on the tenths give the histogram a comb.
binEdges = (floor(min(mw_valid)*10) - 0.5)/10 : 0.1 : (ceil(max(mw_valid)*10) + 0.5)/10;
hHist = histogram(mw_valid, binEdges, 'FaceColor', p.histFace, 'EdgeColor', 'w', 'LineWidth', LW_MIN);
ylim([0 1.3 * max(hHist.Values)]);
xline(mean(mw_valid), '--', 'Color', p.meanLine, 'LineWidth', 1.5);
yl = ylim;
text(mean(mw_valid), yl(2), sprintf('  Mean = %.2f', mean(mw_valid)), ...
    'Color', p.meanLine, 'FontSize', FS, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
set(ax3, 'FontSize', FS, 'YGrid', 'on', 'GridAlpha', 0.3);
xlabel(ax3, 'Magnitude (M_W)', 'FontSize', FS);
ylabel(ax3, 'Count', 'FontSize', FS);
xlim(ax3, [-0.5 2.5]);
panelLetter(ax3, '(b)', FS_PANEL);
fprintf('magnitudes: n=%d, mean %.2f, median %.2f, range %.2f to %.2f\n', ...
    numel(mw_valid), mean(mw_valid), median(mw_valid), min(mw_valid), max(mw_valid));

%% =========================================================================
%  (c) Cross-section (old (e))
%  =========================================================================
dlat_f  = (lat_all - lat0_d) * xltkm_d;
dlon_f  = (lon_all - lon0_d) * xlnkm_d;
y_rot_f = csr_d * dlat_f + snr_d * dlon_f;
x_rot_f = csr_d * dlon_f - snr_d * dlat_f;
inSlice = abs(y_rot_f - Y_SLICE) <= HALF_W & dep_all <= 3;
x_ev   = x_rot_f(inSlice);
dep_ev = dep_all(inSlice);
mw_ev  = mw_all(inSlice);
fprintf('section: %d events within %.1f km of y = %.1f km\n', sum(inSlice), HALF_W, Y_SLICE);

% Seafloor along the section, for drawing at scale below
x = ncread(grdFile, 'x');  y = ncread(grdFile, 'y');  z = ncread(grdFile, 'z');
[bathy_X, bathy_Y] = meshgrid(x, y);
bathy_Z = reshape(z, [numel(x), numel(y)])';
x_prof = linspace(X_SEC(1), X_SEC(2), 400);
dlat_p = csr_d * Y_SLICE - snr_d * x_prof;
dlon_p = snr_d * Y_SLICE + csr_d * x_prof;
lat_p  = dlat_p / xltkm_d + lat0_d;
lon_p  = dlon_p / xlnkm_d + lon0_d;
z_prof = interp2(bathy_X, bathy_Y, bathy_Z, lon_p, lat_p);
axial_calderaRim;
dlat_r = (calderaRim(:,2) - lat0_d) * xltkm_d;
dlon_r = (calderaRim(:,1) - lon0_d) * xlnkm_d;
y_rim  = csr_d * dlat_r + snr_d * dlon_r;
x_rim  = csr_d * dlon_r - snr_d * dlat_r;
xCross = [];
for ii = 1:numel(y_rim)-1
    dy1 = y_rim(ii) - Y_SLICE;  dy2 = y_rim(ii+1) - Y_SLICE;
    if dy1 * dy2 < 0
        t = -dy1 / (dy2 - dy1);
        xCross(end+1) = x_rim(ii) + t * (x_rim(ii+1) - x_rim(ii)); %#ok<AGROW>
    end
end
xCross = unique(round(xCross * 10) / 10);
xCross = xCross(xCross >= X_SEC(1) & xCross <= X_SEC(2));
fprintf('rim crossings of the section at x = %s km\n', mat2str(xCross));
assert(numel(xCross) == 1 && xCross < 0, 'expected only the west rim crossing');
xEdges = [xCross, X_EAST_EDGE];

% Depth 0 = caldera floor: median seafloor between the two edges
floorZ = median(z_prof(x_prof > xEdges(1) + 0.3 & x_prof < xEdges(2)), 'omitnan');
z_rel  = (floorZ - z_prof) / 1000;     % km, positive down, same axis as the events
zEdges = interp1(x_prof, z_rel, xEdges);
fprintf('caldera floor %.0f m below sea level; seafloor at edges %s km; shallowest %.3f km\n', ...
    -floorZ, mat2str(zEdges, 3), min(z_rel));

% As in V15, events above depth 0 are not drawn
above = dep_ev < 0;
fprintf('%d of %d section events above depth 0 are not drawn\n', sum(above), numel(dep_ev));
x_ev = x_ev(~above);  dep_ev = dep_ev(~above);  mw_ev = mw_ev(~above);

% Hypocentres. The vertical axis already gives depth, so the options use one
% neutral dot colour; the V15 colours keep the depth-coloured dots.
ax4 = axes('Position', mm(posSec));
hold on;  box on;
big = mw_ev >= 1.5;
if p.isBase
    scatter(x_ev(~big), dep_ev(~big), 1.2, dep_ev(~big), 'filled');
    colormap(ax4, p.depthRamp);
    clim(ax4, climB);
else
    scatter(x_ev(~big), dep_ev(~big), 1.2, p.sectionDot, 'filled');
end
scatter(x_ev(big), dep_ev(big), 5, p.big, 'filled', ...
    'MarkerEdgeColor', [0.15 0.15 0.15], 'LineWidth', LW_MIN);
fprintf('  %d of them at Mw >= 1.5\n', sum(big));

% AMC reflector interpolated onto the section
A = load(fullfile(FM_DATA, 'magma_chamber_dimensions/axial_amc_Arnulf.mat'), 'axial_amc');
amc = A.axial_amc;
amc.top((amc.top - amc.bot) == 0) = NaN;
depth_amc = amc.top - amc.bathy;
dlat_a = (amc.lat(:) - lat0_d) * xltkm_d;
dlon_a = (amc.lon(:) - lon0_d) * xlnkm_d;
y_amc  = csr_d * dlat_a + snr_d * dlon_a;
x_amc  = csr_d * dlon_a - snr_d * dlat_a;
ok_a   = ~isnan(depth_amc(:));
F_amc  = scatteredInterpolant(x_amc(ok_a), y_amc(ok_a), depth_amc(ok_a), 'linear', 'none');
xq = linspace(X_SEC(1), X_SEC(2), 500)';
dq = F_amc(xq, Y_SLICE * ones(size(xq)));
plot(xq, dq, '-', 'Color', p.amcSection, 'LineWidth', 2);
[~, iLbl] = min(abs(xq - (-0.1)));
if isfinite(dq(iLbl))
    text(xq(iLbl), dq(iLbl) - 0.1, 'AMC', 'Color', p.amcSection, 'FontSize', FS, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
end

% Seafloor at scale, with a triangle standing on each caldera edge
plot(x_prof, z_rel, 'k-', 'LineWidth', 1);
plot(xEdges, zEdges - 0.11, 'kv', 'MarkerSize', 6, 'MarkerFaceColor', 'k');
text(ax4, -2.45, -0.30, 'W', 'FontSize', FS, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
text(ax4, X_SEC(2)-0.08, -0.30, 'E', 'FontSize', FS, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');

set(ax4, 'YDir', 'reverse', 'FontSize', FS, 'YTick', 0:0.5:2.5);
daspect(ax4, [1 1 1]);  xlim(ax4, X_SEC);  ylim(ax4, SEC_YLIM);
xlabel(ax4, 'Distance (km)', 'FontSize', FS);
ylabel(ax4, 'Depth (km)',    'FontSize', FS);
panelLetter(ax4, '(c)', FS_PANEL);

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

function q = firstExisting(candidates)
q = '';
for k = 1:numel(candidates)
    if isfile(candidates{k}), q = candidates{k}; return; end
end
error('none of these exist:\n  %s', strjoin(candidates, sprintf('\n  ')));
end
