function sixregion_histmap_ext2026(ev, values, desc, cbarLabel, histXLim, outFile, binEdges)
%SIXREGION_HISTMAP_EXT2026  Map + six regional histograms, the S19-S24 template.
%
%   Shared layout for Figures S19 to S24 extended to 2026. Those six published
%   scripts are the same figure with a different quantity each time, so the
%   ext2026 versions call this instead of repeating 180 lines apiece.
%
%   (a)     map of the composites coloured by VALUES
%   (b)-(g) histogram of VALUES in each of the six subregions, titled with the
%           regional median
%
%   ev         filtered composite struct array (needs lat, lon, depth)
%   values     one value per element of ev
%   desc       map title, e.g. 'Maximum Takeoff Angle'
%   cbarLabel  colour bar label, e.g. 'Angle (°)'
%   histXLim   [lo hi] for the histograms, or [] to autoscale
%   outFile    full path of the PNG to write
%   binEdges   OPTIONAL edge vector shared by all six histograms. Omit it (or
%              pass []) to keep the original behaviour, ten bins spanning each
%              panel's own data range -- which makes the bin WIDTH differ from
%              panel to panel, so the six cannot be compared by eye. Callers
%              that care about that pass a common edge vector instead.
%
%   Region boxes are those of the published S19-S24 (the sixregion.py boxes):
%   West [45.934 45.95] x [-130.027 -130.009], East [45.93 45.97] x
%   [-130.00 -129.975], ID [45.90 45.93] x [-130.00 -129.97], split at
%   lat 45.9443, depth 0.8 km and lon -129.992. These are NOT the Figure 5
%   boxes used by Figure 9 -- the published supplement uses both sets.

lonLim = [-130.03 -129.97];
latLim = [45.92 45.97];

regions = struct( ...
    'West', struct('Lat', [45.934, 45.95], 'Lon', [-130.027, -130.009]), ...
    'East', struct('Lat', [45.93,  45.97], 'Lon', [-130.00,  -129.975]), ...
    'ID',   struct('Lat', [45.90,  45.93], 'Lon', [-130.00,  -129.97]));

lat_split      = 45.9443;
depth_split    = 0.8;
east_lon_split = -129.992;

subRegions   = {'West North','West South','East Shallow', ...
                'East Deep North','East Deep South','ID'};
subRegionstt = {'Northwest','Southwest','Shallow East', ...
                'Deep Northeast','Deep Southeast','ID'};

lat = [ev.lat];
lon = [ev.lon];
dep = [ev.depth];

%% Figure
figure('Position', [100, 100, 841, 867], 'Color', 'w', 'InvertHardcopy', 'off');

%% (a) map
subplot('Position', [0.08 0.65 0.85 0.28]);
ax = gca;
pbaspect(ax, [diff(lonLim)*cosd(mean(latLim)) diff(latLim) 1]);
hold on;

axial_calderaRim;
plot(calderaRim(:,1), calderaRim(:,2), 'k', 'LineWidth', 2);

valid = ~isnan(values) & isfinite(values);
scatter(lon(valid), lat(valid), 5, values(valid), 'filled');
colormap(jet);
c = colorbar;
c.Label.String   = cbarLabel;
c.Label.FontSize = 11;
xlabel('Longitude (°)'); ylabel('Latitude (°)');
title(desc);
grid on; box on;
xlim(lonLim); ylim(latLim);
set(gca, 'FontSize', 10);
text(0.02, 0.97, '(a)', 'Units', 'normalized', 'VerticalAlignment', 'top', ...
    'FontWeight', 'bold', 'FontSize', 12, 'BackgroundColor', 'w', 'Margin', 0.5);

%% (b)-(g) regional histograms
subplot_positions = { ...
    [0.08 0.33 0.25 0.22], [0.39 0.33 0.25 0.22], [0.70 0.33 0.25 0.22], ...
    [0.08 0.06 0.25 0.22], [0.39 0.06 0.25 0.22], [0.70 0.06 0.25 0.22]};

for s = 1:numel(subRegions)
    switch subRegions{s}
        case 'West North'
            R = regions.West;
            ind = inBox(lat, lon, R) & lat >= lat_split;
        case 'West South'
            R = regions.West;
            ind = inBox(lat, lon, R) & lat <  lat_split;
        case 'East Shallow'
            R = regions.East;
            ind = inBox(lat, lon, R) & dep < depth_split & ...
                  lon < -129.985 & lat < 45.955 & lat > 45.94;
        case 'East Deep North'
            R = regions.East;
            ind = inBox(lat, lon, R) & dep >= depth_split & ...
                  lon < east_lon_split & lat > 45.95;
        case 'East Deep South'
            R = regions.East;
            ind = inBox(lat, lon, R) & dep >= depth_split & lon >= east_lon_split;
        case 'ID'
            R = regions.ID;
            ind = inBox(lat, lon, R);
    end

    subData = values(ind & valid);

    subplot('Position', subplot_positions{s});

    if isempty(subData)
        text(0.5, 0.5, [subRegions{s} ' (No Data)'], 'HorizontalAlignment', 'center');
        axis off;
        continue
    end

    if nargin >= 7 && ~isempty(binEdges)
        hh = histogram(subData, binEdges, 'FaceColor', 'b', 'EdgeColor', 'k');
    else
        hh = histogram(subData, 10, 'FaceColor', 'b', 'EdgeColor', 'k');
    end
    % Headroom above the tallest bar so the panel letter is not buried by it.
    ylim([0 max(hh.Values) * 1.20]);
    title(sprintf('%s, Median: %.1f', subRegionstt{s}, median(subData, 'omitnan')));
    xlabel(cbarLabel); ylabel('Count');
    grid on; box on;
    set(gca, 'FontSize', 10, 'PlotBoxAspectRatio', [1.2 1 1]);
    if ~isempty(histXLim)
        xlim(histXLim);
    end
    text(0.02, 0.97, ['(' char('a'+s) ')'], 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', 'w', 'Margin', 0.5);

    fprintf('  %-16s n = %5d, median %.2f\n', subRegionstt{s}, numel(subData), ...
        median(subData, 'omitnan'));
end

set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, outFile, 'Resolution', 300, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
end

function m = inBox(lat, lon, R)
m = lat >= R.Lat(1) & lat <= R.Lat(2) & lon >= R.Lon(1) & lon <= R.Lon(2);
end
