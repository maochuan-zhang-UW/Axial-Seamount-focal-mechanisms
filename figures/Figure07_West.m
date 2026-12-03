% PRINT VERSION of Figure06_West_extSK_Loose_QC_regroup.m (left untouched): same figure, text
% sized to print at 8-10 pt when Word scales it to 17 cm (see
% 01-scripts/exportForPrint.m). Output <original name>_print.png.
% Magnitude key and 0.3 km scale moved from (b) to the bottom left of (a), at 7 pt.
%% Figure 6, west wall, from Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat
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
% A NEW-DATA version of Figure06_West_FM_ext2026.m; that script is untouched.
% Call as   Figure06_West_extSK('1D')   or   Figure06_West_extSK('3D')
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
% Output: 03-output-graphics/Figure06_West_extSK_Loose_QC_<model>.png

%
% LOOSE VARIANT. Identical to Figure06_West_extSK.m except for the input: the
% loose SKHASH run, which returns a mechanism for all 9,051 clusters rather
% than the strict run's 7,511 (1-D) / 8,377 (3-D). The per-event catalogue it
% reads is built by Build_PoClu_Loose.m, which swaps the mechanism fields of
% the strict per-event file for the loose solution of the same cluster, keyed
% on Po_Clu.Cluster == composite id. Quality grades are NOT comparable with
% the strict version -- looser acceptance means an A here is not an A there.

function Figure06_West_extSK_Loose_QC(model)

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

positions = [0.05 0.15 0.3 0.75;
             0.35 0.15 0.3 0.75;
             0.65 0.15 0.3 0.75];

lonLim = [-130.029, -130.008];
latLim = [45.93, 45.95];

regions = struct('West', struct('Lat', latLim, 'Lon', lonLim));

%% Load the static inputs once
load([fm4root '/external/FM/02-data/Alldata/magma_chamber_dimensions/axial_amc_Arnulf.mat']);
F = find(axial_amc.top - axial_amc.bot == 0);
axial_amc.top(F) = NaN;
axial_amc.bot(F) = NaN;
levels  = 0.1:0.1:2.1;
amc_data = axial_amc.top - axial_amc.bathy;

load(fullfile(root, '02-data', 'West_Fitting.mat'));   % fit_x, fit_y
[fxx, fyy] = xy2latlon_fitting(fit_x, fit_y);

% ML magnitudes for the events the new runs left without Mw. Built by
% 05-Python/make_Mw_from_MLDD_ext2026.py from the two double-difference
% catalogues (Axial.MLDD.v202112.txt for IDs < 1e7, Axial.MLDDRT2026 for the
% 2022-2026 nine-digit IDs), joined on Po_Clu.ID.
MLtab = load(fullfile(root, '02-data', 'Mw_from_MLDD_ext2026.mat'));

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
for reg = 1:1
    define_region = regions.(region{reg});
    figure('Visible', 'off');
    set(gcf, 'Position', [280 378 1040 535], 'Color', 'white', ...
        'InvertHardcopy', 'off');

    for kp = 1:length(project)
        ax = subplot('Position', positions(kp, :));
        hold on;
        box on;
        basemap_2015v2(lonLim, latLim, 100, [0 0], 1, false, ax);
        hold on;

        [C, h] = contour(axial_amc.lon, axial_amc.lat, amc_data, levels, ...
            'LineWidth', 1);
        clabel(C, h);
        caxis([0 3]);
        hold on;
        plot(axial_amc.contour.lon, axial_amc.contour.lat, 'k', 'linewidth', 0.5)

        event = Po_Clu;

        % The merged catalogue contains events with no focal mechanism at all
        % (empty mechqual/faultType/avfnorm/avslip/color, source_flag 1 and 2).
        % They must go first: [event.mechqual] silently omits empty entries, so
        % the logical masks below would be shorter than event and would delete
        % the wrong elements. The published catalogue had no such events, which
        % is why the original script does not need this line.
        event(cellfun(@isempty, {event.mechqual})) = [];

        % Fill the missing magnitudes from the ML catalogues. ML is used
        % directly, not converted: on the 20,140 published events that carry
        % both, median(Mw - ML) = 0.018 with a scatter of 0.267, so ML is an
        % unbiased stand-in at this magnitude range. Any event still without a
        % magnitude after the fill is dropped rather than drawn at the Mw = 0.1
        % fallback, which would render it as an invisible speck.
        % Magnitudes. The previous guard removed only EMPTY Mw, but this catalogue
        % also stores thousands as NaN and a few as <= 0. Those give a NaN or
        % negative beachball radius, so plot_balloon drew nothing while the event
        % still counted in the totals below. fill_Mw treats all three cases alike,
        % fills from 02-data/Mw_lookup_ext2026.mat (E_Po_ALL + Axial.MLDDRT2026.txt
        % + the older MLDD table, 318,899 IDs) and drops whatever is left.
        event = fill_Mw(event);

        % Filter events
        event([event.lat] < regions.West.Lat(1) | [event.lat] > regions.West.Lat(2)) = [];
        event([event.lon] < regions.West.Lon(1) | [event.lon] > regions.West.Lon(2)) = [];
        event([event.mechqual] == 'C' | [event.mechqual] == 'D') = [];
        event([event.faultType] == 'U') = [];

        % Filter by time period
        if kp == 1
            indEv = find([event.on] < date_BF);
        elseif kp == 2
            indEv = find([event.on] >= date_BF & [event.on] < date_DR);
        else
            indEv = find([event.on] >= date_DR);
        end
        event = event(indEv);

        % Sort by depth
        [~, I] = sort([event.depth], 'ascend');
        event = event(I);

        nOld = sum([event.on] <  date_EXT);
        nNew = sum([event.on] >= date_EXT);
        fprintf('  %-7s n = %5d   (to 2021: %5d, 2022-2026: %5d)\n', ...
            projects{kp}, numel(event), nOld, nNew);

        % Region limits
        x1 = define_region.Lon(1);
        x2 = define_region.Lon(2);
        y1 = define_region.Lat(1);
        y2 = define_region.Lat(2);
        radius = 0.0002;
        MW_FLOOR = 0.1;   % smallest magnitude that still gets a visible symbol

        xlim([x1, x2]);
        ylim([y1, y2]);

        % Fitted fault-surface trace
        scatter(fyy(1:1:end), fxx(1:1:end), 1, 'LineWidth', 0.5, ...
            'MarkerEdgeColor', [0.5 0.5 0.5], 'MarkerFaceAlpha', 0.5);

        % Plot balloons
        for i = 1:length(event)
            plot_balloon(event(i).avfnorm, event(i).avslip, event(i).lon, ...
                event(i).lat, max(event(i).Mw, MW_FLOOR) * radius * 1.5, 1.35, event(i).color);
        end

        if kp == 1 && ~isempty(event)   % PRINT: key moved from (b) to the bottom left of (a)
            i = min(20, numel(event));
            plot_balloon(event(i).avfnorm, event(i).avslip, -130.0275, 45.934, ...
                2 * radius * 1.5, 1.35, event(i).color);
            text(-130.0260, 45.934, 'Mw=2.0', 'Tag', 'small');
            plot_balloon(event(i).avfnorm, event(i).avslip, -130.0275, 45.933, ...
                1 * radius * 1.5, 1.35, event(i).color);
            text(-130.0260, 45.933, 'Mw=1.0', 'Tag', 'small');
            plot_balloon(event(i).avfnorm, event(i).avslip, -130.0275, 45.932, ...
                0.5 * radius * 1.5, 1.35, event(i).color);
            text(-130.0260, 45.932, 'Mw=0.5', 'Tag', 'small');

            scale_box_lon = [-130.0285, -130.0218, -130.0218, -130.0285, -130.0285];   % PRINT: right edge clears the 'Mw=2.0' text
            scale_box_lat = [45.9348, 45.9348, 45.9302, 45.9302, 45.9348];
            plot(scale_box_lon, scale_box_lat, 'k-', 'LineWidth', 1);
            lat_center     = mean(latLim);
            km_to_deg      = 0.3 / 111.32;
            km_to_deg_lon  = km_to_deg / cosd(lat_center);

            scale_lat       = 45.9311;
            scale_lon_start = -130.0276;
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

        % Labels and ticks
        xlabel(ax, 'Longitude (°)', 'FontSize', 14);
        specificYTicks = [45.930, 45.935, 45.940, 45.945, 45.950];
        yticks(specificYTicks);
        if kp == 1
            ylabel(ax, 'Latitude (°)', 'FontSize', 14);
        else
            set(ax, 'YTickLabel', []);
            ylabel(ax, '');
        end
        set(ax, 'FontSize', 11);
        grid on;

        % Northwest / Southwest divide
        x = [-130.0308, -130.0056];
        y = [45.944, 45.944];
        plot(x, y, 'r-.', 'LineWidth', 2);

        % Depth labels along the fitted surface
        lon_points = [-130.0265, -130.0263, -130.0253, -130.0242, ...
                      -130.0225, -130.0202, -130.0175, -130.0132];
        lat_points = [45.9431, 45.9454, 45.9468, 45.9478, ...
                      45.9487, 45.9490, 45.9492, 45.9490];
        depths = [1.5, 1.3, 1.1, 0.9, 0.7, 0.5, 0.3, 0.1];
        for i = 1:length(depths)
            text(lon_points(i), lat_points(i), sprintf('%.1f', depths(i)), ...
                'FontSize', 10, 'Color', [0.5 0.5 0.5], ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
        end

        hold on;
        pbaspect(ax, [diff(lonLim) * cosd(mean(latLim)) diff(latLim) 1]);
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
outFile = fullfile(root, '03-output-graphics', sprintf('Figure06_West_extSK_Loose_QC_regroup_%s_print.png', model));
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
