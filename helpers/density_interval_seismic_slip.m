function [labels, result] = density_interval_seismic_slip(root, starts, ends, wall)
% Slip follows TableS6_slip_ext2026.m: full selected-wall location catalogue,
% NOT only the tighter map footprint or the focal-mechanism catalogue.
% Pre-2022 magnitudes: evMw.txt; post-2022: ML treated as Mw, as in Table S6.
% M0 [N m] = 10^(1.5*M + 9.1); D = sum(M0)/(mu*A).
% Sum over exact event-time boundaries of each panel, inclusively.
% The default preserves S29's West-wall calculation.
if nargin < 4, wall = 'West'; end
B2022 = datenum(2022,1,1);
mu = 10e9;
switch wall
    case 'West'
        area = 5e6;
        latBounds = [45.926 45.962]; lonBounds = [-130.041 -130.009];
    case 'East'
        area = 10e6;
        latBounds = [45.930 45.987]; lonBounds = [-130.009 -129.962];
    otherwise
        error('Wall must be West or East.');
end
fprintf('%s-wall seismic slip: mu = %.0f GPa, area = %.0f km^2\n', wall, mu/1e9, area/1e6);
%% ---- 2015-2021 from Felix_DD_NSP, magnitudes joined from the ML lookup ----
S = load(fullfile(root, '02-data', 'A_All', 'Felix_DD_NSP.mat'), 'Felix');
F = S.Felix;  clear S;

% 14 of the 147,897 events have empty `on` and `ID`. [F.on] silently omits
% them, so it returns 147,883 values against 147,897 from [F.lat] -- every
% event after the first empty would be paired with the wrong time and
% magnitude. Drop them before extracting anything.
bad = cellfun(@isempty, {F.on}) | cellfun(@isempty, {F.ID}) | ...
      cellfun(@isempty, {F.lat}) | cellfun(@isempty, {F.lon});
if any(bad)
    fprintf('dropping %d events with an empty on/ID/lat/lon field\n', sum(bad));
    F(bad) = [];
end

lat1 = [F.lat];  lon1 = [F.lon];  on1 = [F.on];  id1 = [F.ID];
clear F;

evFile = [fm4root '/external/FM3/02-data/A_All/evMw.txt'];
E = load(evFile);                      % columns: event ID, Mw
[tf, loc] = ismember(id1, E(:,1));
mw1 = nan(size(id1));
mw1(tf) = E(loc(tf), 2);
fprintf('Felix_DD_NSP: %d events, %d with Mw from evMw.txt (%.1f%%), %s to %s\n', ...
    numel(id1), sum(tf), 100*mean(tf), ...
    datestr(min(on1), 'yyyy-mm-dd'), datestr(max(on1), 'yyyy-mm-dd'));

%% ---- 2022-2026 from the real-time MLDD catalogue -------------------------
% columns: Y M D H M S LAT LON DEP EX EY EZ MAG ID VER, then two text fields
rtFile = fullfile(root, 'Axial.MLDDRT2026 2.txt');
if ~isfile(rtFile)
    rtFile = fullfile(root, 'Axial.MLDDRT2026.txt');      % fallback name
end
fid = fopen(rtFile, 'r');
if fid < 0
    error('cannot open the real-time catalogue: %s', rtFile);
end
fprintf('reading %s\n', rtFile);
while true
    p = ftell(fid);
    ln = fgetl(fid);
    if ~ischar(ln), error('no data lines'); end
    if ~isempty(regexp(strtrim(ln), '^(19|20)\d\d\s', 'once'))
        fseek(fid, p, 'bof'); break
    end
end
C = textscan(fid, [repmat('%f', 1, 15) '%*[^\n]'], 'MultipleDelimsAsOne', true);
fclose(fid);

on2  = datenum(C{1}, C{2}, C{3}, C{4}, C{5}, C{6});
lat2 = C{7};  lon2 = C{8};  mw2 = C{13};
% Drop the -inf sentinel, keep 2022 onward, and truncate at the end of the
% FM4 earthquake catalogue -- the file runs to 2026-06-26, three months past
% it, and those 8,711 events do not belong in the paper's After period.
catEnd = datenum(2026, 3, 27, 23, 59, 59);
keep = isfinite(mw2) & mw2 > -8 & on2 >= B2022 & on2 <= catEnd;
on2 = on2(keep); lat2 = lat2(keep); lon2 = lon2(keep); mw2 = mw2(keep);
fprintf('MLDDRT2026:   %d events, %s to %s (ML used as Mw, truncated at the catalogue end)\n', ...
    numel(on2), datestr(min(on2), 'yyyy-mm-dd'), datestr(max(on2), 'yyyy-mm-dd'));

%% ---- combine -------------------------------------------------------------
lat = [lat1(:); lat2(:)];
lon = [lon1(:); lon2(:)];
on  = [on1(:);  on2(:)];
mw  = [mw1(:);  mw2(:)];
mo  = 10.^(1.5*mw + 9.1);
assert(isequal(numel(lat), numel(lon), numel(on), numel(mo)), ...
    'catalogue arrays are not the same length');
fprintf('combined:     %d events, %d with a magnitude\n', ...
    numel(lat), sum(isfinite(mo)));


inWall = lat >= latBounds(1) & lat <= latBounds(2) & ...
    lon >= lonBounds(1) & lon <= lonBounds(2);
n = numel(starts);
M0 = zeros(n,1); slipCm = zeros(n,1);
eventCount = zeros(n,1); missingMagnitude = zeros(n,1);
labels = cell(n,1);
for k = 1:n
    sel = inWall & on >= starts(k) & on <= ends(k);
    eventCount(k) = sum(sel & isfinite(mo));
    missingMagnitude(k) = sum(sel & ~isfinite(mo));
    M0(k) = sum(mo(sel & isfinite(mo)));
    slipCm(k) = 100*M0(k)/(mu*area);
    labels{k} = sprintf('Seismic slip: %.3f cm', slipCm(k));
end
result = table((1:n)', datetime(starts(:),'ConvertFrom','datenum'), ...
    datetime(ends(:),'ConvertFrom','datenum'), eventCount, missingMagnitude, M0, slipCm, ...
    'VariableNames', {'Panel','StartTime','EndTime','EventsWithMagnitude', ...
    'EventsMissingMagnitude','Moment_Nm','Slip_cm'});
assert(all(isfinite(slipCm) & slipCm >= 0));
disp(result);
end
