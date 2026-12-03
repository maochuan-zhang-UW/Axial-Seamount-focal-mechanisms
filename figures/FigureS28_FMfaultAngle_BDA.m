%% Figure S28, extended to 2026 -- FM fault plane vs fitted fault, three periods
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
% Same 3x2 layout as FigureS28_FMfaultAngle_BDA.m: for each period a histogram
% of the angle between the event's fault plane and the reference fault surface
% (west blue, east red), beside a map of the same events coloured by that angle.
%
% Input changes from the pre-computed 02-data/FM_Fitting_angle_East_West.mat
% (18,904 events, 2015-01 to 2021-12) to F_Cl_Merge_withFM_Mw.mat (Po_Clu,
% 45,810 events, 2015-01 to 2026-03), with the angle recomputed here. This is
% the per-event catalogue, matching the published figure, which was also
% per-event rather than per-composite.
%
% Selection, matching Figure 4 plus the restrictions asked for:
%   lat <= 45.969, lon >= -130.03, quality C and D dropped (so A/B only),
%   and fault type U dropped.
%
% ONLY THE WEST AND EAST WALLS ARE KEPT. The published script split every event
% at lon = -130.005, which silently swept the intra-caldera (ID) population and
% the scattered off-wall events into the "east" histogram. Here the two walls
% are defined by the Figure 5 region boxes and anything outside both is dropped:
%
%   west   lat 45.930-45.950, lon -130.029 to -130.008
%   east   lat 45.930-45.970, lon -130.0015 to -129.975
%
% Because the merged composites carry the published solutions unchanged for
% 2015-2021, panels (a)-(d) (Before and During) reproduce the published
% populations; every new mechanism lands in the After row.
%
% WHY IT IS RECOMPUTED. No script on this machine writes
% FM_Fitting_angle_East_West.mat, so its `angle` cannot simply be extended.
% The recipe below is taken from the group-wise HASH driver, which is the
% script that does define these quantities:
%
%   n1 = fp2fnorm(strike,     dip,      rake)     % == avfnorm, verified 100%
%   n2 = fp2fnorm(strike+180, 90-dip,  -rake)
%   angle_k = acosd(dot(avgFaultNormal, n_k))
%   rightPlaneNormal = the n_k with the smaller angle; angle = that angle
%
% with a fixed reference plane per region:
%
%   west   Fault_Strike 342, Fault_dip -40, Fault_Rake 90
%   east   Fault_Strike 330, Fault_dip  68, Fault_Rake 90
%
% VERIFICATION against the published file, on its own 18,775 usable events:
%   * rightPlaneNormal is always n1 or n2                        100%
%   * this rule reproduces the stored rightPlaneNormal            94.4%
%   * stored angle == angle(rightPlaneNormal, normalvector)      100%
%
% The last line is the one difference that matters. The published file measures
% the angle against a per-event `normalvector` -- the local normal of the fitted
% curved surface, which sits about 10 deg (west) to 15 deg (east) away from the
% fixed reference plane and varies event to event. That surface-normal step
% happens in a later script that is not on this machine, so the angle here is
% measured against the fixed reference plane instead. It is therefore the same
% quantity the HASH driver computes, but NOT numerically identical to the
% published panel. State that in the caption.
%
% Output: 03-output-graphics/FigureS28_FMfaultAngle_BDA_extSK_Loose_QC.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);  % axial_calderaRim

project    = {'BF', 'DR', 'AF'};
projects   = {'Before', 'During', 'After'};
date_BF    = datenum(2015, 4, 24, 8, 0, 0);
date_DR    = datenum(2015, 5, 19);
date_EXT   = datenum(2022, 1, 1);
lon_split  = -130.005;

lonLim = [-130.03 -129.97];
latLim = [45.92 45.97];
frontlabel = {'(a)', '(b)', '(c)', '(d)', '(e)', '(f)'};

% Reference fault planes, from the HASH driver
avgFaultNormal_W = fp2fnorm(342, -40, 90);
avgFaultNormal_E = fp2fnorm(330,  68, 90);

%% Load the merged per-event catalogue and compute the angle
% NEW DATA: the gap-screened final per-event catalogue, 1-D solutions, in
% place of F_Cl_Merge_withFM_Mw.mat. The caption specifies 1-D mechanisms, so
% Po_Clu1D is the right column. double_numeric_fields is called because avmech
% and friends are stored int16 on part of the file and MATLAB would round them.
set(0, 'DefaultFigureVisible', 'off');   % a visible figure blocks in -batch
fprintf('Loading Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat (Po_Clu1D) ...\n');
S = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat'), 'Po_Clu1D');
eventAll = double_numeric_fields(S.Po_Clu1D, false);
clear S;
fprintf('  %d events\n', numel(eventAll));

% Events with no mechanism must go before any [event.field] mask: the merged
% catalogue has 5,968 of them, and [event.mechqual] silently omits empties,
% which would misalign every logical mask below.
eventAll(cellfun(@isempty, {eventAll.mechqual})) = [];
eventAll(cellfun(@(m) numel(m) < 3, {eventAll.avmech})) = [];
fprintf('  %d with a mechanism\n', numel(eventAll));

eventAll([eventAll.lat] > 45.969)    = [];
eventAll([eventAll.lon] < -130.03)   = [];
eventAll([eventAll.mechqual] == 'C') = [];
eventAll([eventAll.mechqual] == 'D') = [];
fprintf('  %d after the map and A/B quality filters\n', numel(eventAll));
eventAll([eventAll.faultType] == 'U') = [];
fprintf('  %d after dropping unclassified fault types\n', numel(eventAll));

% Keep only the west and east walls; drop ID and anything off-wall
inWest = [eventAll.lat] >= 45.930 & [eventAll.lat] <= 45.950 & ...
         [eventAll.lon] >= -130.029 & [eventAll.lon] <= -130.008;
inEast = [eventAll.lat] >= 45.930 & [eventAll.lat] <= 45.970 & ...
         [eventAll.lon] >= -130.0015 & [eventAll.lon] <= -129.975;
nDropped = sum(~(inWest | inEast));
for i = 1:numel(eventAll)
    if inWest(i), eventAll(i).wall = 'W'; else, eventAll(i).wall = 'E'; end
end
eventAll(~(inWest | inEast)) = [];
fprintf('  %d after keeping only the west and east walls (%d dropped)\n', ...
    numel(eventAll), nDropped);

for i = 1:numel(eventAll)
    m      = reshape(eventAll(i).avmech, 1, 3);
    strike = m(1); dip = m(2); rake = m(3);

    n1 = fp2fnorm(strike,       dip,      rake);
    n2 = fp2fnorm(strike + 180, 90 - dip, -rake);

    if eventAll(i).wall == 'W'
        ref = avgFaultNormal_W;
    else
        ref = avgFaultNormal_E;
    end

    angle1 = acosd(dot(ref, n1));
    angle2 = acosd(dot(ref, n2));

    if angle1 < angle2
        eventAll(i).rightPlaneNormal = n1;
        eventAll(i).angle = angle1;
    else
        eventAll(i).rightPlaneNormal = n2;
        eventAll(i).angle = angle2;
    end

    strike_vector = cross([0 0 1], eventAll(i).rightPlaneNormal);
    dip_vector    = cross(strike_vector, eventAll(i).rightPlaneNormal);
    eventAll(i).rightSlip = cosd(rake) * strike_vector + sind(rake) * dip_vector;
end
fprintf('  angle: median %.1f deg over %d events\n', ...
    median([eventAll.angle], 'omitnan'), numel(eventAll));

%% Figure
figure('Position', [100, 100, 725, 962], 'Color', 'white', 'InvertHardcopy', 'off');

for kp = 1:length(project)
    if kp == 1
        indEv = find([eventAll.on] <  date_BF);
    elseif kp == 2
        indEv = find([eventAll.on] >= date_BF & [eventAll.on] < date_DR);
    else
        indEv = find([eventAll.on] >= date_DR);
    end
    event = eventAll(indEv);

    west_events = event([event.wall] == 'W');
    east_events = event([event.wall] == 'E');

    mean_west = mean([west_events.angle], 'omitnan');
    mean_east = mean([east_events.angle], 'omitnan');

    nOld = sum([event.on] <  date_EXT);
    nNew = sum([event.on] >= date_EXT);
    fprintf('  %-7s n = %5d (west %5d, east %5d)   to 2021: %5d, 2022-2026: %5d\n', ...
        projects{kp}, numel(event), numel(west_events), numel(east_events), nOld, nNew);

    idx1 = 2*(kp-1) + 1;
    idx2 = 2*(kp-1) + 2;

    %% Left column: histograms
    subplot(3, 2, idx1);
    [~, edges] = histcounts([event.angle], 20);
    histogram([west_events.angle], edges, 'FaceColor', 'b', 'EdgeColor', 'k', ...
        'FaceAlpha', 0.6);
    hold on;
    histogram([east_events.angle], edges, 'FaceColor', 'r', 'EdgeColor', 'k', ...
        'FaceAlpha', 0.6);
    hold off;

    title(sprintf('West, Mean: %.1f°, East, Mean: %.1f°', mean_west, mean_east), ...
        'FontWeight', 'bold', 'FontSize', 12);
    xlabel('Angle (°)'); ylabel('Count');
    grid on; box on;
    set(gca, 'FontSize', 12);

    yl = ylim; ylim([0 yl(2)*1.15]);       % headroom for the panel letter
    xl = xlim; yl = ylim;
    text(min(xl) + 0.02*range(xl), max(yl) - 0.02*range(yl), frontlabel{idx1}, ...
        'FontWeight', 'bold', 'FontSize', 12, 'BackgroundColor', 'w', ...
        'Margin', 1, 'VerticalAlignment', 'top', 'EdgeColor', 'none');

    %% Right column: map
    subplot(3, 2, idx2);
    hold on; axis tight;
    pbaspect([diff(lonLim)*cosd(mean(latLim)) diff(latLim) 1]);

    axial_calderaRim;
    plot(calderaRim(:,1), calderaRim(:,2), 'k', 'LineWidth', 2);

    scatter3([event.lon], [event.lat], [event.depth], 5, [event.angle], 'filled');
    set(gca, 'ZDir', 'reverse', 'FontSize', 12);

    sta = axial_stationsNewOrder;
    sta = sta(1:7);
    for ind = 1:7
        plot(sta(ind).lon, sta(ind).lat, 's', 'MarkerEdgeColor', 'k', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 8);
    end

    colormap(jet);
    cb = colorbar;
    cb.Label.String = 'Angle (°)';
    xlabel('Longitude (°)'); ylabel('Latitude (°)'); zlabel('Depth (km)');
    title('Angle Difference', 'FontWeight', 'bold', 'FontSize', 12);
    xlim(lonLim); ylim(latLim);
    text(-130.028, 45.9694, frontlabel{idx2}, 'FontWeight', 'bold', 'FontSize', 12, ...
        'BackgroundColor', 'w', 'Margin', 1, 'VerticalAlignment', 'top', ...
        'EdgeColor', 'none');
    grid on; box on;
    set(gca, 'FontSize', 12);
end

h = findobj(gcf, 'Type', 'axes');
set(h, 'LineWidth', 1.5, 'Box', 'on');

%% Export
outFile = fullfile(root, '03-output-graphics', 'FigureS28_FMfaultAngle_BDA_extSK_Loose_QC_regroup.png');
exportgraphics(gcf, outFile, 'Resolution', 200, 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);
