%% Figure 8, International District, from Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat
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
% A NEW-DATA version of Figure08_ID_FM_ext2026.m; that script is untouched.
% Call as   Figure08_ID_extSK('1D')   or   Figure08_ID_extSK('3D')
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
% Output: 03-output-graphics/Figure08_ID_extSK_Loose_QC_<model>.png

%
% LOOSE VARIANT. Identical to Figure08_ID_extSK.m except for the input: the
% loose SKHASH run, which returns a mechanism for all 9,051 clusters rather
% than the strict run's 7,511 (1-D) / 8,377 (3-D). The per-event catalogue it
% reads is built by Build_PoClu_Loose.m, which swaps the mechanism fields of
% the strict per-event file for the loose solution of the same cluster, keyed
% on Po_Clu.Cluster == composite id. Quality grades are NOT comparable with
% the strict version -- looser acceptance means an A here is not an A there.

function Figure08_ID_extSK_Loose_QC(model)

if nargin < 1, model = '1D'; end
assert(ismember(model, {'1D','3D'}), 'model must be ''1D'' or ''3D''');
close all;
set(0, 'DefaultFigureVisible', 'off');   % a visible figure blocks in -batch


root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);
addpath([fm4root '/external/FM_ML/07-files']);

groups     = {'E1', 'E2', 'W1', 'W2', 'S1', 'E3', 'E4'};
project    = {'BF', 'DR', 'AF'};
projects   = {'Before', 'During', 'After'};
region     = {'West', 'East', 'South'};
frontlabel = {'(a)', '(b)', '(c)'};

date_BF  = datenum(2015, 4, 24, 8, 0, 0);
date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);   % reporting split only, not a panel boundary

regions = struct( ...
    'West',  struct('Lat', [45.925, 45.955], 'Lon', [-130.03,  -130.006]), ...
    'East',  struct('Lat', [45.93,  45.97 ], 'Lon', [-130.00,  -129.975]), ...
    'South', struct('Lat', [45.92,  45.93 ], 'Lon', [-130.004, -129.97 ]));

positions = [0.1, 0.6466, 0.85, 0.2533;
             0.1, 0.3833, 0.85, 0.2533;
             0.1, 0.12,   0.85, 0.2533];

lonLim = [-130.004 -129.97];
latLim = [45.92, 45.93];

%% Load the static inputs once
axial_calderaRim;

load(fullfile(root, '02-data', 'South_contour_data.mat'));   % contour_data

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
set(gcf, 'Position', [280 378 702 963], 'Color', 'white', ...
    'InvertHardcopy', 'off');

for reg = 3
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

        if strcmp(define_region, 'South')
            event([event.lat] < regions.South.Lat(1) | [event.lat] > regions.South.Lat(2)) = [];
            event([event.lon] < regions.South.Lon(1) | [event.lon] > regions.South.Lon(2)) = [];
        end

        nOld = sum([event.on] <  date_EXT);
        nNew = sum([event.on] >= date_EXT);
        fprintf('  %-7s n = %5d   (to 2021: %5d, 2022-2026: %5d)\n', ...
            projects{kp}, numel(event), nOld, nNew);

        ax = subplot('Position', positions(kp, :));
        text(-130.0035, 45.9292, frontlabel{kp}, 'FontSize', 14, ...
            'FontWeight', 'bold');
        hold on;
        box on;

        plot(calderaRim(:,1), calderaRim(:,2), '-k', 'linewidth', 3);
        Axial_base;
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

        ylabel('Latitude (°)');
        grid on;
        hold on;

        if kp == 2
            i = 10;
            legend_lon       = -129.974;
            legend_lat_start = 45.9235;

            plot_balloon(event(i).avfnorm, event(i).avslip, legend_lon, ...
                legend_lat_start, 2 * radius * 1.5, scale, event(i).color);
            text(legend_lon + 0.0009, legend_lat_start, 'Mw=2.0');
            plot_balloon(event(i).avfnorm, event(i).avslip, legend_lon, ...
                legend_lat_start - 0.001, 1 * radius * 1.5, scale, event(i).color);
            text(legend_lon + 0.0009, legend_lat_start - 0.001, 'Mw=1.0');
            plot_balloon(event(i).avfnorm, event(i).avslip, legend_lon, ...
                legend_lat_start - 0.002, 0.5 * radius * 1.5, scale, event(i).color);
            text(legend_lon + 0.0009, legend_lat_start - 0.002, 'Mw=0.5');

            box_lon = [-129.9751, -129.9704, -129.9704, -129.9751, -129.9751];
            box_lat = [45.9243, 45.9243, 45.9203, 45.9203, 45.9243];
            plot(box_lon, box_lat, 'k-', 'LineWidth', 1);

            lat_center    = mean(latLim);
            km_to_deg     = 0.3 / 111.32;
            km_to_deg_lon = km_to_deg / cosd(lat_center);

            scale_lat       = 45.9209;
            scale_lon_start = -129.9746;
            scale_lon_end   = scale_lon_start + km_to_deg_lon;

            plot([scale_lon_start, scale_lon_end], [scale_lat, scale_lat], ...
                'k-', 'LineWidth', 1.5);
            plot([scale_lon_start, scale_lon_start], ...
                [scale_lat - 0.00005, scale_lat + 0.00005], 'k-', 'LineWidth', 1.5);
            plot([scale_lon_end, scale_lon_end], ...
                [scale_lat - 0.00005, scale_lat + 0.00005], 'k-', 'LineWidth', 1.5);

            text((scale_lon_start + scale_lon_end)/2, scale_lat - 0.0003, ...
                '0.3 km', 'HorizontalAlignment', 'center', 'FontSize', 10);
        end

        if kp == 3
            xlabel(ax, 'Longitude (°)', 'fontsize', 14);
        else
            set(ax, 'XTickLabel', []);
            xlabel(ax, '');
        end
        set(gca, 'fontSize', 12);
        hold on;

        pbaspect(ax, [diff(lonLim) * cosd(mean(latLim)) diff(latLim) 1]);
        axis([-130.004, -129.97, 45.92, 45.93]);
        hold on;

        % Depth labels along the fitted surface
        lon_points = [-129.9954; -129.9976; -129.9990];
        lat_points = [  45.9254;   45.9221;   45.9205];
        depths     = [0.9000 1.2000 1.5000];

        for i = 1:length(depths)
            text(lon_points(i), lat_points(i), sprintf('%.1f', -depths(i)), ...
                'FontSize', 10, 'Color', [0.5 0.5 0.5], ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
        end
        box on;

        hold off;
    end
end

%% Export
outFile = fullfile(root, '03-output-graphics', sprintf('Figure08_ID_extSK_Loose_QC_regroup_%s.png', model));
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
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
