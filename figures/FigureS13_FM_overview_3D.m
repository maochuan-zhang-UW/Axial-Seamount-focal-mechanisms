% Copy of Figure05_S13_QC_regroup_print_Fig789.m (left untouched), 2026-12-03, for Figure S13:
% the Fig.7/8/9 labels are removed; the dashed region boxes are drawn only if keepBoxes is true.
% Call as  FigureS13_overview_noFigLabels('3D')  or  FigureS13_overview_noFigLabels('3D', true)
% Copy of Figure04_S16_extSK_Loose_QC_regroup_print.m (left untouched) whose only
% changes are the region-box labels, now Fig.7/8/9, and the _Fig789 output name.
% Makes new Figure 5 (1-D) and Figure S13 (3-D) in the V15 documents.
% PRINT VERSION of Figure04_S16_extSK_Loose_QC_regroup.m (left untouched): same figure, text
% sized to print at 8-10 pt when Word scales it to 17 cm (see
% 01-scripts/exportForPrint.m). Output <original name>_print.png.
% Fault-type key moved from (a) to the empty NW corner of (b), labels shortened.
%% Figure 4 (1-D) / Figure S16 (3-D), loose SKHASH + take-off/azimuth screen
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
% A NEW-DATA version of Figure04_S16_extSK_Loose.m; that script is untouched.
% Call as   Figure04_S16_extSK_Loose_QC('1D')   or   ..._QC('3D')
%
% Input: data/Event1D_3D_Extend_SKAHSH_Loose.mat
%          event1D  9,051 composites   2015-01-27 to 2026-03-23
%          event3D  9,051 composites   same span
%        02-data/gapfilter_ref_1D_Loose.mat   (gap_cluster, gap_azimgap, gap_takeoff)
%
% WHAT IS NEW HERE, and nothing else is:
%
%   an extra screen on ray coverage, applied after the published A/B and
%   map-extent filters,
%
%       max_azimgap <= 240 deg   AND   max_takeoff <= 60 deg
%
% Reference values. event3D carries max_azimgap/max_takeoff for only 5,152 of
% its 9,051 rows -- the 3,899 carried-over published composites have neither
% field -- so screening 3-D on its own values would silently delete the whole
% 2015 core. Both models are therefore screened on the 1-D values, which are
% complete (9,051/9,051) and are a property of the station geometry rather than
% of the velocity model. Consequence: Figure 4 and Figure S16 are drawn from an
% IDENTICAL event set, so every difference between them is the velocity model
% and not the screening. The lookup is keyed on composite id == Po_Clu.Cluster
% and was checked to agree exactly with the per-event file's own fields.
%
% Of the 9,051 composites, 770 fail the azimuth cut, 1,654 fail the take-off
% cut, 2,277 fail either. The counts surviving each panel are printed on run.
%
% Output: 03-output-graphics/Figure04_S16_extSK_Loose_QC_<model>.png

function Figure04_S16_extSK_Loose_QC(model, keepBoxes)
if nargin < 2, keepBoxes = false; end   % true: keep the dashed region boxes, drop only the labels

if nargin < 1, model = '1D'; end
assert(ismember(model, {'1D','3D'}), 'model must be ''1D'' or ''3D''');
close all;
set(0, 'DefaultFigureVisible', 'off');   % a visible figure blocks in -batch


root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath(fullfile(root, '04-final-paper'));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);
addpath([fm4root '/external/FM_ML/07-files']);

projects = {'Before', 'During', 'After'};
date_BF  = datenum(2015, 4, 24, 8, 0, 0);
date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);           % reporting split only, not a panel

regions = struct( ...
    'West', struct('Lat', [45.930, 45.950], 'Lon', [-130.029, -130.008]), ...
    'East', struct('Lat', [45.970, 45.930], 'Lon', [-130.0015, -129.975]), ...
    'ID',   struct('Lat', [45.921, 45.929], 'Lon', [-130.004, -129.975]));
lonLim = [-130.031 -129.97];
latLim = [45.92 45.970];

labels     = {'(a)', '(b)', '(c)'};
labels_fig = {'Fig.7', 'Fig.8', 'Fig.9'};   % V15 numbering, after Figure 1 was split
x_fig = [-130.028, -130.00, -130.003];    % west, east and ID
y_fig = [45.931, 45.9315, 45.9225];

%% Load the merged composite mechanisms
S = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat'), ...
         sprintf('event%s', model));
event1D = S.(sprintf('event%s', model));  clear S;
% Guard against mixed storage classes -- see 01-scripts/double_numeric_fields.m
event1D = double_numeric_fields(event1D);
fprintf('Loaded %d composite mechanisms (%s to %s)\n', numel(event1D), ...
    datestr(min([event1D.time]), 'yyyy-mm-dd'), ...
    datestr(max([event1D.time]), 'yyyy-mm-dd'));

event1D([event1D.lat] > 45.969)    = [];
event1D([event1D.lon] < -130.03)   = [];
event1D([event1D.mechqual] == 'C') = [];
event1D([event1D.mechqual] == 'D') = [];
fprintf('  %d remain after the published A/B and map-extent filters\n', ...
    numel(event1D));

%% NEW: ray-coverage screen, max_azimgap <= 240 and max_takeoff <= 60.
% Keyed on the 1-D values for BOTH models -- see the header for why.
MAX_AZGAP  = Inf;   % already applied in the regrouped catalogue
MAX_TKOGAP = Inf;  % already applied in the regrouped catalogue
G = load(fullfile(root, '02-data', 'gapfilter_ref_1D_Loose.mat'));
[tf, loc] = ismember([event1D.id], G.gap_cluster);
az  = nan(size(tf));  tko = nan(size(tf));
az(tf)  = G.gap_azimgap(loc(tf));
tko(tf) = G.gap_takeoff(loc(tf));
% The regrouped catalogue contains ids the gap lookup does not know: the 356
% new split ids and the Figure 10 clusters. That is expected -- the 240/60
% screen is already applied in the data -- so this is a note, not an assert.
if ~all(tf)
    fprintf('  %d composites have no gap reference (new ids; screen already applied)\n', sum(~tf));
end
bad = (az > MAX_AZGAP) | (tko > MAX_TKOGAP);
fprintf('  gap screen: %d fail azimgap > %d, %d fail takeoff > %d, %d fail either\n', ...
    sum(az > MAX_AZGAP), MAX_AZGAP, sum(tko > MAX_TKOGAP), MAX_TKOGAP, sum(bad));
event1D(bad) = [];
fprintf('  %d remain after the gap screen\n', numel(event1D));

for i = 1:length(event1D)
    if event1D(i).mechqual == 'A' || event1D(i).mechqual == 'B'
        event1D(i).color3 = event1D(i).color2;
    else
        event1D(i).color3 = event1D(i).color2 + 0.5 * (1 - event1D(i).color2);
    end
end

%% Figure: three panels, exactly as published
figure('Visible', 'off');
set(gcf, 'Position', [744, 309, 1465, 622], ...
    'InvertHardcopy', 'off', ...
    'Color', 'white');

positions = [0.07 0.12 0.27 0.78;
             0.37 0.12 0.27 0.78;
             0.67 0.12 0.27 0.78];

for kp = 1:length(projects)
    ax = subplot('Position', positions(kp, :));
    set(ax, 'XTick', linspace(-130.03, -129.97, 7));

    basemap_2015v2(lonLim, latLim, 100, [0 0], 1, false, ax);
    pbaspect(ax, [diff(lonLim)*cosd(mean(latLim)) diff(latLim) 1]);
    hold(ax, 'on');
    set(ax, 'XTick', -130.02:0.01:-129.98);   % PRINT: end ticks ran into the next panel's
    set(ax, 'GridLineStyle', '-', 'LineWidth', 0.5, 'GridColor', [0.5 0.5 0.5]);
    grid(ax, 'on');

    if kp == 1
        indEv = find([event1D.time] < date_BF);
    elseif kp == 2
        indEv = find([event1D.time] >= date_BF & [event1D.time] < date_DR);
    else
        indEv = find([event1D.time] >= date_DR);
    end
    eventsPeriod = event1D(indEv);
    eventsPeriod([eventsPeriod.lat] > 45.97)   = [];
    eventsPeriod([eventsPeriod.lon] < -130.03) = [];
    nmec = length(eventsPeriod);

    radius      = 0.0005;
    scale_event = 1.3;

    for i = 1:nmec
        if ~isempty(eventsPeriod(i).avfnorm)
            plot_balloon(eventsPeriod(i).avfnorm, eventsPeriod(i).avslip, ...
                eventsPeriod(i).lon, eventsPeriod(i).lat, radius, ...
                scale_event, eventsPeriod(i).color3);
            hold(ax, 'on');
        end
    end

    grid(ax, 'on');
    text(-130.029, 45.968, labels{kp}, 'FontSize', 12, 'FontWeight', 'bold');
    xlabel(ax, 'Longitude (°)', 'fontsize', 12);
    if kp == 1
        ylabel(ax, 'Latitude (°)', 'fontsize', 12);
    else
        set(ax, 'YTickLabel', []);
        ylabel(ax, '');
    end

    nOld = sum([eventsPeriod.time] <  date_EXT);
    nNew = sum([eventsPeriod.time] >= date_EXT);
    fprintf('  %-7s n = %4d   (to 2021: %4d, 2022-2026: %4d)\n', ...
        projects{kp}, nmec, nOld, nNew);

    if kp == 2   % PRINT: key moved to (b), whose NW corner is empty; in (a) it covered data
        % PRINT: key starts right of the (b) label (which ends ~lonLim(1)+0.007)
        % and is packed tighter, so the two no longer overlap
        legendX  = lonLim(1) + 0.0125;
        legendYs = linspace(latLim(2)-0.0022, latLim(2)-0.0082, 4);

        faultTypes  = {'N', 'R', 'S', 'U'};
        faultLabels = {'Normal', 'Reverse', 'Strike-slip', 'Unclassified'};   % PRINT: shorter

        for k = 1:length(faultTypes)
            idx = find(strcmp({eventsPeriod.faultType}, faultTypes{k}), 3, 'first');
            if ~isempty(idx)
                repEvent = eventsPeriod(idx(min(2, numel(idx))));
                plot_balloon(repEvent.avfnorm, repEvent.avslip, ...
                    legendX, legendYs(k), radius, scale_event, repEvent.color2);
            else
                defaultColors = containers.Map( ...
                    {'N','R','S','U'}, {[0,0,1], [1,0,0], [0,1,0], [0,0,0]});
                plot_balloon(0, 0, legendX, legendYs(k), radius, ...
                    scale_event, defaultColors(faultTypes{k}));
            end
            text(legendX + 0.0024, legendYs(k), faultLabels{k}, ...
                'HorizontalAlignment', 'left', 'FontSize', 10, 'Tag', 'small');
        end

        legendLeft   = legendX - 0.0015;
        legendRight  = legendX + 0.0215;   % PRINT: room for the 7 pt labels
        legendBottom = min(legendYs) - 0.0015;
        legendTop    = max(legendYs) + 0.0012;
        rectangle(ax, 'Position', [legendLeft, legendBottom, ...
            legendRight-legendLeft, legendTop-legendBottom], ...
            'EdgeColor', 'k', 'LineWidth', 0.5);
    end
    if kp == 1 && keepBoxes   % region boxes only on request; the Fig. labels are never drawn
        hold on;
        regionNames = fieldnames(regions);
        for i = 1:length(regionNames)
            region = regions.(regionNames{i});
            latitudes  = [region.Lat(1), region.Lat(1), region.Lat(2), ...
                          region.Lat(2), region.Lat(1)];
            longitudes = [region.Lon(1), region.Lon(2), region.Lon(2), ...
                          region.Lon(1), region.Lon(1)];
            plot3(longitudes, latitudes, zeros(size(latitudes)), 'k--', ...
                'LineWidth', 2, 'DisplayName', [regionNames{i} ' Region']);
        end
    end
end

%% Export
outFile = fullfile(root, '03-output-graphics', sprintf('FigureS13_overview_%s_print_%s.png', model, tern(keepBoxes, 'boxes_noLabels', 'noBoxes')));
exportForPrint(gcf, outFile);
fprintf('Saved %s\n', outFile);

end

function o = tern(c, a, b)
if c, o = a; else, o = b; end
end
