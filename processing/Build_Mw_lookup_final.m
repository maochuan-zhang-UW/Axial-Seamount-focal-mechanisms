%% Build the final magnitude lookup from the two declared sources
%
%   in   02-data/evMw.txt          277,645 ids, Mw   (pre-2022; copied in from
%                                  FM3/02-data/A_All, byte identical to the
%                                  copies in FM and FM_ML)
%        Axial.MLDDRT2026.txt      169,929 ids, ML   (2022-01-01 to 2026-06-26)
%
%   out  02-data/Mw_lookup_final.mat   ID, Mw, src   ('evMw' or 'MLDD')
%
% These two files are the magnitudes the figures are to be plotted from. They
% do not overlap at all -- zero ids in common -- so the join is unambiguous:
% evMw.txt covers the pre-2022 catalogue and the MLDD real-time file everything
% after it.
%
% ML is used directly as a stand-in for Mw, not converted. On the events that
% carried both in the earlier merge, median(Mw - ML) = 0.018 with a scatter of
% 0.267, so it is unbiased at this magnitude range.
%
% This REPLACES 02-data/Mw_lookup_ext2026.mat as the source for plotting
% magnitudes. That file mixed three sources (318,899 ids: E_Po_ALL, the MLDD
% table and an older MLDD table) and is left in place, unused.
%
% Run:  Build_Mw_lookup_final

function Build_Mw_lookup_final()

root = [fm4root ''];

% ---- evMw.txt : id, Mw ----
fid = fopen(fullfile(root, '02-data', 'evMw.txt'), 'r');
C = textscan(fid, '%f %f');
fclose(fid);
evID = C{1};  evMw = C{2};
ok = isfinite(evID) & isfinite(evMw);
evID = evID(ok);  evMw = evMw(ok);
fprintf('evMw.txt : %d ids, Mw %.2f to %.2f\n', numel(evID), min(evMw), max(evMw));

% ---- Axial.MLDDRT2026.txt : column 13 = MAG (ML), column 14 = ID ----
% The file opens with about 85 lines of prose header, and textscan with
% ReturnOnError simply stops at the first of them and returns nothing -- it
% fails silently, giving an empty catalogue. Read line by line and keep the
% rows whose first token is a 4-digit year instead.
txt = readlines(fullfile(root, 'Axial.MLDDRT2026.txt'));
mlID = nan(numel(txt), 1);  mlMag = nan(numel(txt), 1);
nrow = 0;
for i = 1:numel(txt)
    t = strtrim(txt(i));
    p = split(t);
    if numel(p) < 14, continue; end
    if strlength(p(1)) ~= 4 || isnan(str2double(p(1))), continue; end
    v = str2double(p(13));  d = str2double(p(14));
    if isnan(d), continue; end
    nrow = nrow + 1;
    mlID(nrow) = d;  mlMag(nrow) = v;
end
mlID = mlID(1:nrow);  mlMag = mlMag(1:nrow);
assert(nrow > 1e5, 'only %d rows parsed from Axial.MLDDRT2026.txt', nrow);
ok = isfinite(mlID) & isfinite(mlMag);
fprintf('Axial.MLDDRT2026.txt : %d rows parsed, %d with a finite ML (%d dropped)\n', ...
    numel(mlID), sum(ok), sum(~ok));
mlID = mlID(ok);  mlMag = mlMag(ok);
fprintf('  ML %.2f to %.2f\n', min(mlMag), max(mlMag));

% ---- combine ----
both = intersect(evID, mlID);
fprintf('ids present in BOTH sources: %d\n', numel(both));
assert(isempty(both), 'the two sources overlap; the join rule is ambiguous');

ID  = [evID;  mlID];
Mw  = [evMw;  mlMag];
src = [repmat({'evMw'}, numel(evID), 1); repmat({'MLDD'}, numel(mlID), 1)];

[ID, ia] = unique(ID, 'stable');
Mw = Mw(ia);  src = src(ia);
fprintf('lookup: %d unique ids, Mw %.2f to %.2f, mean %.3f\n', ...
    numel(ID), min(Mw), max(Mw), mean(Mw));

out = fullfile(root, '02-data', 'Mw_lookup_final.mat');
save(out, 'ID', 'Mw', 'src');
fprintf('Saved %s\n', out);
end
