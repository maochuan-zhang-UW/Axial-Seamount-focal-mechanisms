% BOX (a)+(c) VARIANT, 2026-10-19: copy of Figure07_East_extSK_Loose_QC_regroup_print_box.m
% (left untouched) that also outlines the Shallow East box of Figure 11 in panel (a), so both
% the Before and After panels show it. Output *_print_box_ac.png.
%
% BOX VARIANT of Figure07_East_extSK_Loose_QC_regroup_print.m (left untouched), 2026-10-15:
% identical except panel (c) outlines the Shallow East box of Figure 11
% (45.940-45.955 N, 130.000-129.985 W), as the reviewer asked. Output *_print_box.png.
%
% PRINT VERSION of Figure07_East_extSK_Loose_QC_regroup.m (left untouched): same figure, text
% sized to print at 8-10 pt when Word scales it to 17 cm (see
% 01-scripts/exportForPrint.m). Output <original name>_print.png.
% Magnitude key moved from (b) to the bottom left of (a), 7 pt, box widened.
%% Figure 7, east wall, from Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat
% REGROUP VARIANT, 2026-09-01. Reads the regrouped final catalogue
% (Event1D_3D_Extend_SKAHSH_*_Loose_QC_regroup.mat, 6,961 groups,
% every group satisfying eq. 5 and 6). The 240/60 ray-coverage screen
% is ALREADY BAKED INTO THAT FILE, so the inline screen below is neutralised
% (thresholds set to Inf) rather than deleted, which keeps the diagnostic
% print and the code shape identical to the sibling script.
% NOTE: a split group inherits its parent's solution, so the 6,961 rows carry
% only 6,605 DISTINCT mechanisms; 356 are duplicates.
% The script this was derived from is left untouched.
%
%
% A NEW-DATA version of Figure07_East_FM_ext2026.m; that script is untouched.
% Call as   Figure07_East_extSK('1D')   or   Figure07_East_extSK('3D')
%
% Input: data/Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat
%          Po_Clu1D   45,810 events, 70 fields
%          Po_Clu3D   45,810 events, 67 fields
%
% Both carry the full plotting field set (faultType, avfnorm, avslip, color,
% mechqual, on), so no adapt_newFM call is needed. Two things do need handling:
%
%  1. Po_Clu3D has NO Mw, Mw2 or Mo -- the three magnitude fields are the only
%     ones it lacks against Po_Clu1D -- and this figure scales every beachball
%     by Mw. Magnitudes are joined by event ID from E_Po_ALL_RT2026AGUV2.mat,
%     the same route used for the earlier new-data figures (99.7% hit rate).
%     For Po_Clu1D the stored Mw is used as-is and nothing is joined.
%
%  2. Storage classes are mixed in this export -- some rows hold a numeric
%     field as int16/uint8/int64 rather than double, which crashes plot_balloon
%     when it reaches coordinate arithmetic. double_numeric_fields fixes the
%     container without touching any value.
%
%
% WHAT IS NEW HERE, and nothing else is:
%
%   an extra screen on ray coverage, applied to the whole catalogue before the
%   per-panel filters,
%
%       max_azimgap <= 240 deg   AND   max_takeoff <= 60 deg
%
% Reference values. Po_Clu3D carries max_azimgap/max_takeoff for only 23,587 of
% its 45,810 rows -- the carried-over published half has neither field -- so
% screening 3-D on its own values would silently delete the whole 2015 core.
% Both models are therefore screened on the 1-D values, which are complete and
% are a property of the station geometry rather than of the velocity model.
% Consequence: the 1-D and 3-D versions of this figure are drawn from an
% IDENTICAL event set, so every difference between them is the velocity model
% and not the screening. The lookup (02-data/gapfilter_ref_1D_Loose.mat) is
% keyed on Po_Clu.Cluster == composite id, and was checked to reproduce the
% per-event file's own max_azimgap/max_takeoff exactly.
%
% Output: 03-output-graphics/Figure07_East_extSK_Loose_QC_<model>.png

%
% LOOSE VARIANT. Identical to Figure07_East_extSK.m except for the input: the
% loose SKHASH run, which returns a mechanism for all 9,051 clusters rather
% than the strict run's 7,511 (1-D) / 8,377 (3-D). The per-event catalogue it
% reads is built by Build_PoClu_Loose.m, which swaps the mechanism fields of
% the strict per-event file for the loose solution of the same cluster, keyed
% on Po_Clu.Cluster == composite id. Quality grades are NOT comparable with
% the strict version -- looser acceptance means an A here is not an A there.

function Figure07_East_extSK_Loose_QC_regroup_print_box_ac(model)

if nargin < 1, model = '1D'; end
assert(ismember(model, {'1D','3D'}), 'model must be ''1D'' or ''3D''');
close all;
set(0, 'DefaultFigureVisible', 'off');   % a visible figure blocks in -batch


root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);
addpath([fm4root '/external/FM_ML/07-files']);

project    = {'BF', 'DR', 'AF'};
projects   = {'Before', 'During', 'After'};
region     = {'West', 'East', 'All'};
frontlabel = {'(a)', '(b)', '(c)'};

date_BF  = datenum(2015, 4, 24, 8, 0, 0);
date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);   % reporting split only, not a panel boundary

regions = struct( ...
    'West', struct('Lat', [45.925, 45.955], 'Lon', [-130.03,  -130.006]), ...
    'East', struct('Lat', [45.93,  45.97 ], 'Lon', [-130.00,  -129.975]), ...
    'All',  struct('Lat', [45.9,   46.01 ], 'Lon', [-130.00,  -129.9  ]));

positions = [0.07 0.12 0.27 0.78;
             0.37 0.12 0.27 0.78;
             0.67 0.12 0.27 0.78];

lonLim = [-130.00 -129.975];
latLim = [45.93 45.97];

%% Load the static inputs once
load([fm4root '/external/FM/02-data/Alldata/magma_chamber_dimensions/axial_amc_Arnulf.mat']);
F = find(axial_amc.top - axial_amc.bot == 0);
axial_amc.top(F) = NaN;
axial_amc.bot(F) = NaN;
levels   = 0.1:0.1:2.1;
amc_data = axial_amc.top - axial_amc.bathy;

load(fullfile(root, '02-data', 'East_fitting_contour.mat'));   % contour_data

axial_calderaRim;

pcFile = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat');
fprintf('Loading %s  (Po_Clu%s)\n', pcFile, model);
S = load(pcFile, sprintf('Po_Clu%s', model));
Po_Clu = S.(sprintf('Po_Clu%s', model));  clear S;
Po_Clu = double_numeric_fields(Po_Clu);
if ~isfield(Po_Clu, 'Mw')
    Po_Clu = join_Mw_by_id(Po_Clu, fullfile(root, 'E_Po_ALL_RT2026AGUV2.mat'));
end
fprintf('  %d events, %s to %s\n', numel(Po_Clu), ...
    datestr(min([Po_Clu.on]), 'yyyy-mm-dd'), ...
    datestr(max([Po_Clu.on]), 'yyyy-mm-dd'));

%% NEW: ray-coverage screen, max_azimgap <= 240 and max_takeoff <= 60.
% Applied once, here, so all three panels inherit it. Keyed on the 1-D values
% for BOTH models -- see the header for why. Cluster is read element by element
% because [Po_Clu.Cluster] would silently drop any empty entry and misalign the
% mask against the struct array.
MAX_AZGAP  = Inf;   % already applied in the regrouped catalogue
MAX_TKOGAP = Inf;  % already applied in the regrouped catalogue
G  = load(fullfile(root, '02-data', 'gapfilter_ref_1D_Loose.mat'));
cl = nan(numel(Po_Clu), 1);
for i = 1:numel(Po_Clu)
    if ~isempty(Po_Clu(i).Cluster)
        cl(i) = double(Po_Clu(i).Cluster(1));
    end
end
[tf, loc] = ismember(cl, G.gap_cluster);
az  = nan(size(cl));  tko = nan(size(cl));
az(tf)  = G.gap_azimgap(loc(tf));
tko(tf) = G.gap_takeoff(loc(tf));
bad = (az > MAX_AZGAP) | (tko > MAX_TKOGAP);
fprintf('  gap screen: %d of %d events have no cluster match\n', sum(~tf), numel(cl));
fprintf('  gap screen: %d fail azimgap > %d, %d fail takeoff > %d, %d fail either\n', ...
    sum(az > MAX_AZGAP), MAX_AZGAP, sum(tko > MAX_TKOGAP), MAX_TKOGAP, sum(bad));
Po_Clu(bad) = [];
fprintf('  %d events remain after the gap screen\n', numel(Po_Clu));

%% Figure
figure('Visible', 'off');
set(gcf, 'Position', [280 378 1236 981], 'Color', 'white', ...
    'InvertHardcopy', 'off');

for reg = 2
    define_region = region{reg};

    for kp = 1:length(project)
        event = Po_Clu;

        % Filter by time period
        if kp == 1
            indEv = find([event.on] < date_BF);
        elseif kp == 2
            indEv = find([event.on] >= date_BF & [event.on] < date_DR);
        else
            indEv = find([event.on] >= date_DR);
        end
        event = event(indEv);

        % Events with no mechanism at all must go before any [event.field] mask
        event(cellfun(@isempty, {event.mechqual})) = [];

        % Events still without a magnitude after the ML fill
        % Magnitudes. The previous guard removed only EMPTY Mw, but this catalogue
        % also stores thousands as NaN and a few as <= 0. Those give a NaN or
        % negative beachball radius, so plot_balloon drew nothing while the event
        % still counted in the totals below. fill_Mw treats all three cases alike,
        % fills from 02-data/Mw_lookup_ext2026.mat (E_Po_ALL + Axial.MLDDRT2026.txt
        % + the older MLDD table, 318,899 IDs) and drops whatever is left.
        event = fill_Mw(event);

        % Filter events
        event([event.mechqual] == 'C' | [event.mechqual] == 'D') = [];
        event([event.faultType] == 'U') = [];
        event([event.lat] > 45.969) = [];
        event([event.lon] < -130.03) = [];

        if strcmp(define_region, 'East')
            event([event.lat] < regions.East.Lat(1) | [event.lat] > regions.East.Lat(2)) = [];
            event([event.lon] < regions.East.Lon(1) | [event.lon] > regions.East.Lon(2)) = [];
        end

        nOld = sum([event.on] <  date_EXT);
        nNew = sum([event.on] >= date_EXT);
        fprintf('  %-7s n = %5d   (to 2021: %5d, 2022-2026: %5d)\n', ...
            projects{kp}, numel(event), nOld, nNew);

        ax = subplot('Position', positions(kp, :));
        hold on;
        box on;

        Axial_base;

        [C, h] = contour(axial_amc.lon, axial_amc.lat, amc_data, levels, ...
            'LineWidth', 1);
        clabel(C, h);
        caxis([0 3]);
        hold on;
        plot(axial_amc.contour.lon, axial_amc.contour.lat, 'k', 'linewidth', 0.5)
        hold on;

        % Fitted fault-surface contours, densified before converting to lat/lon
        index = 1;
        while index < size(contour_data, 2)
            level      = contour_data(1, index);
            num_points = contour_data(2, index);
            next_index = index + num_points + 1;

            x = contour_data(1, index+1:index+num_points);
            y = contour_data(2, index+1:index+num_points);

            num_dense = 10 * length(x);
            t  = 1:length(x);
            tq = linspace(1, length(x), num_dense);

            x_dense = interp1(t, x, tq, 'spline');
            y_dense = interp1(t, y, tq, 'spline');

            [xx, yy] = xy2latlon_fitting(x_dense, y_dense);

            scatter(yy, xx, 3, 'filled', ...
                'MarkerFaceColor', [0.5 0.5 0.5], ...
                'MarkerEdgeColor', 'none', ...
                'MarkerFaceAlpha', 0.5);

            index = next_index;
            hold on;
        end

        % NB: set after Axial_base, which defines its own `scale` internally
        radius = 0.0002;
        MW_FLOOR = 0.1;   % smallest magnitude that still gets a visible symbol
        scale  = 1.45;

        % Plot balloons
        eventp = event;
        for i = 1:length(eventp)
            hold on;
            if isempty(eventp(i).avfnorm)
                continue;
            end
            h = plot_balloon(eventp(i).avfnorm, eventp(i).avslip, ...
                eventp(i).lon, eventp(i).lat, ...
                eventp(i).Mw * radius * 1.5, scale, eventp(i).color2);
        end
        grid on;
        hold on;

        xlabel(ax, 'Longitude (°)', 'fontsize', 14);

        if kp == 1   % PRINT: key moved from (b) to the bottom left of (a), just east of the OBS square
            i = 10;
            legend_lon       = -129.9969;
            legend_lat_start = 45.9349;
            % PRINT: white box drawn FIRST so contours and fault lines do not run
            % through the key; sized to enclose the 7 pt labels and the scale bar
            kx0 = legend_lon - 0.0014;  kx1 = legend_lon + 0.0077;
            ky1 = legend_lat_start + 0.0010;  ky0 = legend_lat_start - 0.0046;
            fill(ax, [kx0 kx1 kx1 kx0], [ky1 ky1 ky0 ky0], 'w', 'EdgeColor', 'k', 'LineWidth', 1);

            plot_balloon(event(i).avfnorm, event(i).avslip, legend_lon, ...
                legend_lat_start, 2 * radius * 1.5, scale, event(i).color);
            text(legend_lon + 0.0013, legend_lat_start, 'Mw=2.0', 'Tag', 'small');
            plot_balloon(event(i).avfnorm, event(i).avslip, legend_lon, ...
                legend_lat_start - 0.001, 1 * radius * 1.5, scale, event(i).color);
            text(legend_lon + 0.0013, legend_lat_start - 0.001, 'Mw=1.0', 'Tag', 'small');
            plot_balloon(event(i).avfnorm, event(i).avslip, legend_lon, ...
                legend_lat_start - 0.002, 0.5 * radius * 1.5, scale, event(i).color);
            text(legend_lon + 0.0013, legend_lat_start - 0.002, 'Mw=0.5', 'Tag', 'small');

            % (outline now drawn by the white box above)
            lat_center    = mean(latLim);
            km_to_deg     = 0.3 / 111.32;
            km_to_deg_lon = km_to_deg / cosd(lat_center);

            scale_lat       = legend_lat_start - 0.0031;
            scale_lon_start = legend_lon - 0.0008;
            scale_lon_end   = scale_lon_start + km_to_deg_lon;

            plot([scale_lon_start, scale_lon_end], [scale_lat, scale_lat], ...
                'k-', 'LineWidth', 1.5);
            plot([scale_lon_start, scale_lon_start], ...
                [scale_lat - 0.00008, scale_lat + 0.00008], 'k-', 'LineWidth', 1.5);
            plot([scale_lon_end, scale_lon_end], ...
                [scale_lat - 0.00008, scale_lat + 0.00008], 'k-', 'LineWidth', 1.5);

            text((scale_lon_start + scale_lon_end)/2, scale_lat - 0.00055, ...
                '0.3 km', 'HorizontalAlignment', 'center', 'FontSize', 10, 'Tag', 'small');
        end

        if kp == 1
            ylabel(ax, 'Latitude (°)', 'fontsize', 14);
        else
            set(ax, 'YTickLabel', []);
            ylabel(ax, '');
        end
        set(gca, 'fontSize', 12);
        hold on;

        pbaspect(ax, [diff(lonLim) * cosd(mean(latLim)) diff(latLim) 1]);
        axis([-130.001, -129.975, 45.93, 45.97]);
        hold on;

        % Depth labels along the fitted surface
        lon_points = [-130.0000; -129.9998; -130.0000; -129.9998; ...
                      -129.9998; -129.9977; -129.9934; -129.9894];
        lat_points = [ 45.9521;   45.9546;   45.9575;   45.9614; ...
                       45.9660;   45.9682;   45.9687;   45.9689];
        depths = [-0.3000 -0.6000 -0.9000 -1.2000 -1.5000 -1.8000 -2.1000 -2.4000];

        for i = 1:length(depths)
            text(lon_points(i), lat_points(i), sprintf('%.1f', -depths(i)), ...
                'FontSize', 10, 'Color', [0.5 0.5 0.5], ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
        end

        % BOX: Shallow East box of Figure 11, Before (a) and After (c) panels
        if kp == 1 || kp == 3
            bLat = [45.940 45.955];  bLon = [-130.000 -129.985];
            plot(ax, bLon([1 2 2 1 1]), bLat([1 1 2 2 1]), 'k--', 'LineWidth', 1.5);
        end

        xlims = xlim;
        ylims = ylim;
        text(min(xlims) + 0.02 * range(xlims), ...
            max(ylims) - 0.01 * range(ylims), ...
            frontlabel{kp}, 'FontWeight', 'bold', 'FontSize', 14, ...
            'BackgroundColor', 'w', 'Margin', 1, ...
            'VerticalAlignment', 'top', 'EdgeColor', 'none');
        set(gca, 'fontSize', 12);

        hold off;
    end
end

%% Export
outFile = fullfile(root, '03-output-graphics', sprintf('Figure07_East_extSK_Loose_QC_regroup_%s_print_box_ac.png', model));
exportForPrint(gcf, outFile);
fprintf('Saved %s\n', outFile);

end

function S = join_Mw_by_id(S, lutFile)
% Po_Clu3D carries no magnitude. Join Mw by event ID from the location
% catalogue; events with no match keep an empty Mw and the figure drops them.
L = load(lutFile, 'Felix');
lutID = [L.Felix.ID];  lutMw = [L.Felix.Mw];  clear L;
lutMw(lutMw < -8) = NaN;
theID = [S.ID];
assert(numel(theID) == numel(S), 'ID has empty entries; the join would misalign');
[tf, loc] = ismember(theID, lutID);
got = 0;
for i = 1:numel(S)
    if tf(i) && isfinite(lutMw(loc(i)))
        S(i).Mw = lutMw(loc(i));  got = got + 1;
    else
        S(i).Mw = [];
    end
end
fprintf('  Mw joined by ID for %d of %d (%.1f%%)\n', got, numel(S), 100*got/numel(S));
end
