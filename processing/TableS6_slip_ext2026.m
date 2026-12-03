%% Table S6, extended to 2026 -- cumulative seismic moment and average slip
%
% Replaces the moment/slip numbers in Table S6. The published table was
% computed from the location catalogue, not the focal-mechanism catalogue --
% the caption says "the earthquakes in our catalog", and using the 23,221
% composite-mechanism events instead gives values 3-5 times too small.
%
% INPUTS, as specified:
%   Before / During / After to 2021   02-data/A_All/Felix_DD_NSP.mat
%                                     (Felix, 147,897 events, 2015-01 to 2021-12)
%   After, 2022 onward                Axial.MLDDRT2026 2.txt
%                                     (169,928 events, 2022-01 to 2026-06)
%
% MAGNITUDES. Felix_DD_NSP.mat carries no Mw at all. Moment magnitudes come
% from FM3/02-data/A_All/evMw.txt, two columns "event ID, Mw", 277,645 entries
% covering the base-catalogue ID range. 99.4% of Felix_DD_NSP events match --
% far better than the 86.6% an ML join gives, and these are true Mw rather than
% an ML proxy.
%
% For 2022 onward the real-time catalogue carries ML only -- its header says
% "MAG......... Magnitude, ML." -- and ML is used directly as Mw. That is
% consistent with the pre-2022 half rather than an approximation: on the
% 143,530 events appearing in BOTH evMw.txt and Axial.MLDD.v202112, the two
% columns are numerically the same quantity --
%
%     mean(Mw - ML) = +0.000, median +0.000, sd 0.029, r = 0.997
%     least squares  Mw = 0.995*ML + 0.001
%
% with no offset in any magnitude bin from ML -1 to +3. So the pre-2022 "Mw"
% is itself the ML values under a different label, and treating post-2022 ML
% as Mw applies the same convention across the whole record.
%
% CAVEAT for the caption. These are therefore local magnitudes throughout, fed
% straight into the Hanks & Kanamori moment relation. For microearthquakes
% (this catalogue is mostly ML -0.5 to +1.5) the literature relation is often
% Mw ~ (2/3)ML + c rather than 1:1, which would make these moments too large.
% No Axial-specific ML->Mw calibration exists, so none is applied; state the
% convention plainly rather than implying independent moment determinations.
%
% VALIDATION. Restricted to pre-2022 with the Figure 11 boxes, against the
% published table:
%
%     East Before  1.411e15 vs 1.43e15 published   ratio 0.99
%     East After   1.126e14 vs 1.05e14             ratio 1.07
%     West Before  1.531e14 vs 1.37e14             ratio 1.12
%     West After   5.294e13 vs 4.26e13             ratio 1.24
%
% East reproduces closely; West runs 12-24% high, so the published run likely
% used a slightly tighter west box than Figure 11's. Quote the East rows with
% confidence and treat the West rows as recomputed rather than reproduced.
%
% Mo = 10^(1.5*Mw + 9.1)              (Hanks & Kanamori, 1979)
% slip D = Mo / (mu * A), mu = 10 GPa, A = 5 km2 west / 10 km2 east
%
% Output: 04-final-paper/TableS6_ext2026.csv

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

date_BF = datenum(2015, 4, 24, 8, 0, 0);
date_DR = datenum(2015, 5, 19);
B2022   = datenum(2022, 1, 1);

mu = 10e9;                       % Pa
A  = struct('West', 5e6, 'East', 10e6);      % m2

% Figure 11 region boxes, which are the ones that reproduce the published table
regions = struct( ...
    'West', struct('Lat', [45.926, 45.962], 'Lon', [-130.041, -130.009]), ...
    'East', struct('Lat', [45.930, 45.987], 'Lon', [-130.009, -129.962]));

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

%% ---- the five USGS events, east wall during the eruption -----------------
mb    = [4.2, 3.8, 3.7, 3.4, 3.5];
mwUS  = 0.85*mb + 1.03;                       % Scordilis (2006)
moUS  = sum(10.^(1.5*mwUS + 9.1));
fprintf('USGS five events: Mw %s, total Mo %.3e N m\n', ...
    num2str(mwUS, '%.2f '), moUS);

%% ---- sum by region and period -------------------------------------------
walls   = {'East', 'West'};
periods = {'Before', 'During', 'After'};
rows = {};

fprintf('\n%-6s %-8s %10s %14s %10s\n', 'wall', 'period', 'n', 'Mo (N m)', 'slip (cm)');
for w = 1:2
    R = regions.(walls{w});
    inBox = lat >= R.Lat(1) & lat <= R.Lat(2) & lon >= R.Lon(1) & lon <= R.Lon(2);
    for p = 1:3
        switch p
            case 1, inPer = on <  date_BF;
            case 2, inPer = on >= date_BF & on < date_DR;
            case 3, inPer = on >= date_DR;
        end
        sel = inBox & inPer & isfinite(mo);
        M = sum(mo(sel));
        n = sum(sel);
        note = '';
        if strcmp(walls{w}, 'East') && p == 2
            M = M + moUS;                      % add the USGS events
            n = n + numel(mb);                 % and count them
            note = sprintf(' (incl. %d USGS)', numel(mb));
        end
        D = 100 * M / (mu * A.(walls{w}));     % cm
        rows(end+1, :) = {walls{w}, periods{p}, n, M, D, note};  %#ok<SAGROW>
        fprintf('%-6s %-8s %10d %14.3e %10.2f%s\n', walls{w}, periods{p}, n, M, D, note);
    end
end

%% ---- write ---------------------------------------------------------------
outCsv = fullfile(root, '04-final-paper', 'TableS6_ext2026.csv');
fid = fopen(outCsv, 'w');
fprintf(fid, 'Region,Period,N events,Total Seismic Moment (N m),Average Slip (cm),Surface Area (km2),Shear Modulus (GPa)\n');
for i = 1:size(rows, 1)
    fprintf(fid, '%s wall,%s,%d%s,%.3e,%.2f,%g,%g\n', rows{i,1}, rows{i,2}, ...
        rows{i,3}, rows{i,6}, rows{i,4}, rows{i,5}, A.(rows{i,1})/1e6, mu/1e9);
end
fclose(fid);
fprintf('\nWrote %s\n', outCsv);
