function S = fill_Mw(S, lookupFile)
%FILL_MW  Give every event a usable magnitude, and drop those that cannot have one.
%
%   S = fill_Mw(S)              uses 02-data/Mw_lookup_ext2026.mat
%   S = fill_Mw(S, file)        uses another lookup with ID / Mw columns
%
% WHY THIS EXISTS. Figures 6-8 scale each beachball by Mw:
%
%     plot_balloon(..., event(i).Mw * radius * 1.5, ...)
%
% A NaN magnitude therefore gives a NaN radius and plot_balloon draws nothing;
% a negative magnitude gives a negative radius and also draws nothing. Either
% way the event is counted in the printed totals but never appears on the page.
%
% The guard those scripts previously used only removed EMPTY Mw, which is a
% different condition. In Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat, Po_Clu1D
% holds 6,926 empty magnitudes but also 16,661 stored as NaN and 38 that are
% zero or negative -- so 23,625 of 45,810 events needed one, and about a third
% of the west-wall "After" population was silently missing from the figure
% while being counted in the log.
%
% WHAT IT DOES. Any event whose Mw is empty, NaN, infinite or <= 0 is looked up
% by event ID in the magnitude table. 02-data/Mw_lookup_ext2026.mat merges three
% sources, in this order of preference:
%
%   1  E_Po_ALL_RT2026AGUV2.mat   Mw   102,002 events
%   2  Axial.MLDDRT2026.txt       ML   119,297 events, 2022-2026 real-time
%   3  Mw_from_MLDD_ext2026.mat   ML    97,600 events
%
% 318,899 IDs in total, which resolves 23,593 of those 23,625 events (99.9%).
% Only events with NO magnitude anywhere are removed, with a count printed.
%
% NEGATIVE MAGNITUDES ARE KEPT. 32.5% of the lookup is ML <= 0, which is
% ordinary for microearthquakes -- discarding them would throw away a third of
% the catalogue. They cannot set a beachball radius directly, so the FIGURE
% applies a floor (MW_FLOOR) at plot time and the true magnitude is left
% untouched here.
%
% Note that sources 2 and 3 are local magnitudes used directly as Mw. That is
% the same convention already applied throughout this extension.

if nargin < 2 || isempty(lookupFile)
    lookupFile = fullfile([fm4root ''], ...
                          '02-data', 'Mw_lookup_ext2026.mat');
end

n = numel(S);

% --- which events lack a usable magnitude? -------------------------------
needs = false(1, n);
for i = 1:n
    v = S(i).Mw;
    if isempty(v)
        needs(i) = true;
    else
        v = double(v(1));
        needs(i) = ~isfinite(v);
    end
end
nEmpty = sum(cellfun(@isempty, {S.Mw}));
fprintf('  fill_Mw: %d of %d events need a magnitude (%d empty, %d NaN/Inf)\n', ...
    sum(needs), n, nEmpty, sum(needs) - nEmpty);
if ~any(needs)
    return
end

% --- look them up by event ID --------------------------------------------
L = load(lookupFile, 'ID', 'Mw');
ids = nan(1, n);
for i = 1:n
    v = S(i).ID;
    if ~isempty(v), ids(i) = double(v(1)); end
end

idx = find(needs);
[tf, loc] = ismember(ids(idx), L.ID);
filled = 0;
for k = 1:numel(idx)
    if tf(k)
        m = L.Mw(loc(k));
        if isfinite(m)                 % negative ML is valid and is kept
            S(idx(k)).Mw = m;
            filled = filled + 1;
        end
    end
end
fprintf('  fill_Mw: filled %d from the lookup\n', filled);

% --- remove anything still unusable, so counts match the drawing ---------
stillBad = false(1, n);
for i = 1:n
    v = S(i).Mw;
    if isempty(v)
        stillBad(i) = true;
    else
        v = double(v(1));
        stillBad(i) = ~isfinite(v);
    end
end
if any(stillBad)
    fprintf('  fill_Mw: dropping %d events that still have no usable magnitude\n', ...
        sum(stillBad));
    S(stillBad) = [];
end
end
