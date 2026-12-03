% PRINT VERSION of Figure05_seismicity_ext2026.m (left untouched): same figure, text
% sized to print at 8-10 pt when Word scales it to 17 cm (see
% 01-scripts/exportForPrint.m). Output <original name>_print.png.
% Region legend in (a), below the panel label, at 6 pt.
% Events in the file that fall in NO subregion (outside the boxes or the depth
% cuts) are drawn as light grey dots underneath, so the straight subregion
% edges do not read as data having been cut away.
%% Figure 5, extended to 2026 -- epicentres of the six subregions
%
% Identical to Figure05_seismicity.m in layout, subregion definitions, colours,
% marker size, depth sorting and legend. The only change is the input
% catalogue: F_Cl_Merge.mat (Po_Clu, 45,810 clustered events, 2015-01-22 to
% 2026-03-27) in place of Event1D_3D_Final_polish.mat (23,221 events, to 2021).
%
% The three published panels are kept as they are:
%
%   (a) Before   -> 24 Apr 2015 08:00
%   (b) During   24 Apr 2015 08:00 - 19 May 2015
%   (c) After    19 May 2015 onward
%
% so panels (a) and (b) are unchanged by construction and every new earthquake
% lands in panel (c).
%
% Input:  F_Cl_Merge.mat (Po_Clu)
% Output: 03-output-graphics/Figure05_seismicity_ext2026.png
%
% Note on the subregion boundaries: the Shallow East / Deep Northeast / Deep
% Southeast split uses a fixed 0.8 km depth cut. The 2022-2026 hypocentres sit
% on a shallower depth datum than the published ones (median offset ~0.22 km),
% so this cut does not mean quite the same thing in both halves of panel (c).
% The boundaries are held exactly at the published values here so that any
% change is the catalogue and not the definition.

clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

%% Setup: paths, map limits, time periods, region definitions
dataFile = fullfile(root, 'F_Cl_Merge_withFM.mat');
lonLim = [-130.03 -129.97];
latLim = [ 45.92    45.97];
labels = {'(a)', '(b)', '(c)'};

date_BF  = datenum(2015, 4, 24, 8, 0, 0);
date_DR  = datenum(2015, 5, 19);
date_EXT = datenum(2022, 1, 1);   % reporting split only, not a panel boundary
periods = struct( ...
    'name', {'Before', 'During', 'After'}, ...
    'test', {@(t) t <  date_BF, ...
             @(t) t >= date_BF & t < date_DR, ...
             @(t) t >= date_DR});

% Subdivision parameters
lat_split      = 45.9443;   % West: split by latitude
depth_split    = 0.8;       % East: depth threshold (km)
east_lon_split = -129.992;  % East: split the deep events by longitude

% Regions: geographic box + named subdivisions
regions = struct( ...
    'name', {'West', 'East', 'ID'}, ...
    'Lat',  {[45.930 45.950], [45.930 45.970], [45.921 45.929]}, ...
    'Lon',  {[-130.029 -130.008], [-130.0015 -129.975], [-130.004 -129.975]}, ...
    'subNames', {{'Northwest', 'Southwest'}, ...
                 {'Shallow East', 'Deep Northeast', 'Deep Southeast'}, ...
                 {'ID'}}, ...
    'subTests', {{@(e) [e.lat] >= lat_split, ...
                  @(e) [e.lat] <  lat_split}, ...
                 {@(e) [e.depth] <  depth_split & [e.lon] <  -129.985 & [e.lat] < 45.955 & [e.lat] > 45.94, ...
                  @(e) [e.depth] >= depth_split & [e.lon] <  east_lon_split & [e.lat] > 45.95, ...
                  @(e) [e.depth] >= depth_split & [e.lon] >= east_lon_split}, ...
                 {@(e) true(1, numel(e))}});

%% Load event data
fprintf('Loading %s ...\n', dataFile);
load(dataFile);  % provides Po_Clu
fprintf('  %d events, %s to %s\n', numel(Po_Clu), ...
    datestr(min([Po_Clu.on]), 'yyyy-mm-dd'), ...
    datestr(max([Po_Clu.on]), 'yyyy-mm-dd'));

all_events = Po_Clu([Po_Clu.lat] <= 45.969 & [Po_Clu.lon] >= -130.03);
clear Po_Clu;
fprintf('  %d within the map extent\n', numel(all_events));

%% Group events by region / period / subdivision, collect plot data
empty = struct('data', {}, 'label', {});
assigned = false(1, numel(all_events));   % PRINT: which events fall in a subregion
evIdx    = 1:numel(all_events);
plotData = struct('Before', empty, 'During', empty, 'After', empty);

for r = 1:numel(regions)
    reg = regions(r);
    inBox = [all_events.lat] >= reg.Lat(1) & [all_events.lat] <= reg.Lat(2) & ...
            [all_events.lon] >= reg.Lon(1) & [all_events.lon] <= reg.Lon(2);
    events_region = all_events(inBox);
    idx_region    = evIdx(inBox);

    for tp = 1:numel(periods)
        inT         = periods(tp).test([events_region.on]);
        events_time = events_region(inT);
        idx_time    = idx_region(inT);

        for sd = 1:numel(reg.subNames)
            inSd      = reg.subTests{sd}(events_time);
            events_sd = events_time(inSd);
            assigned(idx_time(inSd)) = true;

            if isempty(events_sd)
                continue
            end

            nOld = sum([events_sd.on] <  date_EXT);
            nNew = sum([events_sd.on] >= date_EXT);
            fprintf('  %-7s %-15s n = %5d   (to 2021: %5d, 2022-2026: %5d)\n', ...
                periods(tp).name, reg.subNames{sd}, numel(events_sd), nOld, nNew);

            % Sort by ascending depth, then keep [lon lat depth] for the map
            [~, I] = sort([events_sd.depth], 'ascend');
            events_sd = events_sd(I);
            plotData.(periods(tp).name)(end+1) = struct( ...
                'data',  [[events_sd.lon]', [events_sd.lat]', [events_sd.depth]'], ...
                'label', reg.subNames{sd});
        end
    end
end

%% Plot: one map per time period (Before, During, After)
figure('Position', [744, 309, 1000, 400], 'Color', 'white', 'InvertHardcopy', 'off');
colors    = lines(10);
positions = [0.07 0.12 0.27 0.78
             0.37 0.12 0.27 0.78
             0.67 0.12 0.27 0.78];

for tp = 1:numel(periods)
    ax = subplot('Position', positions(tp, :));
    pbaspect(ax, [diff(lonLim)*cosd(mean(latLim)) diff(latLim) 1]);
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');

    % PRINT: unassigned events of this period, light grey, underneath
    ua = all_events(~assigned & periods(tp).test([all_events.on]));
    fprintf('  %-7s unassigned (grey): %d\n', periods(tp).name, numel(ua));
    scatter3(ax, [ua.lon], [ua.lat], -[ua.depth] - 10, 5, [0.80 0.80 0.80], ...
        'filled', 'DisplayName', 'Other');
    pd = plotData.(periods(tp).name);
    for k = 1:numel(pd)
        scatter3(ax, pd(k).data(:,1), pd(k).data(:,2), -pd(k).data(:,3), ...
            5, colors(k,:), 'filled', 'DisplayName', pd(k).label);
    end

    axial_calderaRim;
    plot(ax, calderaRim(:,1), calderaRim(:,2), '-k', ...
        'linewidth', 3, 'HandleVisibility', 'off');

    axis(ax, [lonLim latLim]);
    xlabel(ax, 'Longitude (°)', 'fontsize', 14);
    if tp == 1
        ylabel(ax, 'Latitude (°)', 'fontsize', 14);
        % Pinned to the upper left and then nudged down, so it clears the
        % (a) panel label. 'best' put it flush with the top-left corner,
        % where it sat on top of the label.
    else
        set(ax, 'YTickLabel', []);
    end
    if tp == 1   % PRINT: legend in (a), 6 pt, in the empty strip between the
                 % (a) label and the Northwest cluster (top right hid the east data)
        lg = legend(ax, 'show', 'Location', 'northwest', 'Tag', 'tiny');
        lg.ItemTokenSize = [6 6];
        lg.Units = 'normalized';
        lgPos = lg.Position;  lgPos(2) = lgPos(2) - 0.069;  lgPos(1) = lgPos(1) + 0.012;  lg.Position = lgPos;   % right, off the axes frame
    end
    text(ax, -130.029, 45.968, labels{tp}, 'FontSize', 12, 'FontWeight', 'bold');
    hold(ax, 'off');
end

%% Export
outFile = fullfile(root, '03-output-graphics', 'Figure05_seismicity_ext2026_print.png');
exportForPrint(gcf, outFile);
fprintf('Saved %s\n', outFile);
