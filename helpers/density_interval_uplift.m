function [labels, result, referenceResult] = density_interval_uplift(root, station, starts, ends, referenceStation)
% Compare stations with identical 10-day windows; positive means upward.
M = load(fullfile(root, '02-data', 'BOTPT_DEF_B_D_E_F_2015_2026.mat'), ...
    'all_dates', 'rel_depth');
[labels, result] = window_means(M.all_dates.(station)(:), ...
    M.rel_depth.(station)(:), station, starts, ends);
referenceResult = table();
if nargin >= 5 && ~isempty(referenceStation)
    [referenceLabels, referenceResult] = window_means(M.all_dates.(referenceStation)(:), ...
        M.rel_depth.(referenceStation)(:), referenceStation, starts, ends);
    labels = cellfun(@(a,b) sprintf('%s\n%s', a,b), labels, referenceLabels, ...
        'UniformOutput', false);
end
end

function [labels, result] = window_means(t, z, station, starts, ends)
% Finite native-sample means in [boundary date, boundary date + 10 days).
startDate = dateshift(datetime(starts(:), 'ConvertFrom', 'datenum'), 'start', 'day');
endDate = dateshift(datetime(ends(:), 'ConvertFrom', 'datenum'), 'start', 'day');
n = numel(startDate);
startMean = nan(n,1); endMean = startMean;
startSamples = zeros(n,1); endSamples = startSamples;
startDays = startSamples; endDays = startSamples;
labels = cell(n,1);
for k = 1:n
    ms = t >= startDate(k) & t < startDate(k)+days(10) & isfinite(z);
    me = t >= endDate(k) & t < endDate(k)+days(10) & isfinite(z);
    startSamples(k) = sum(ms); endSamples(k) = sum(me);
    startDays(k) = numel(unique(dateshift(t(ms), 'start', 'day')));
    endDays(k) = numel(unique(dateshift(t(me), 'start', 'day')));
    startMean(k) = mean(z(ms), 'omitnan');
    endMean(k) = mean(z(me), 'omitnan');
    uplift = startMean(k)-endMean(k);
    if isfinite(uplift)
        labels{k} = sprintf('%s uplift: %+.2f m', station, uplift);
        if startDays(k) < 10 || endDays(k) < 10
            labels{k} = [labels{k} ' *'];
        end
    else
        labels{k} = sprintf('%s uplift: no data', station);
    end
end
result = table((1:n)', repmat(string(station),n,1), startDate, endDate, ...
    startDate+days(10), endDate+days(10), startMean, endMean, startMean-endMean, ...
    startSamples, endSamples, startDays, endDays, 'VariableNames', ...
    {'Panel','Station','StartDate','EndDate','StartWindowEndExclusive', ...
    'EndWindowEndExclusive','StartMeanRelativeDepth_m','EndMeanRelativeDepth_m', ...
    'Uplift_m','StartSamples','EndSamples','StartDaysWithData','EndDaysWithData'});
disp(result);
end
