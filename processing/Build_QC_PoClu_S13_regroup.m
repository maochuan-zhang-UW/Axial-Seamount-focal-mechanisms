%% Step 2 of 2: apply the optimal regrouping to the per-event catalogue
%
%   in   Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat   Po_Clu1D / Po_Clu3D
%        02-data/S13_regroup_assignment.mat             from S13_regroup_assignment
%
%   out  Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat
%
% NOTHING EXISTING IS MODIFIED. The input catalogue keeps its 35,465 events and
% 6,893 clusters; the composite file keeps its 6,769 rows. This supersedes
% Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_split.mat, which used the older
% PCA-bisection assignment and retained 1,593 fewer events.
%
% WHAT IT CONTAINS
%
% Every event that can belong to any group satisfying section 3.4's criteria:
%
%     n >= 3,  sigma_x < 0.3 km (eq. 5),  sigma_log10SP < 0.2 (eq. 6, defined)
%
%     6,893 clusters  ->  6,961 clusters
%     1,097 violating groups regrouped into 1,165 admissible ones
%     events that belong to no admissible group are dropped; 288 clusters lose everything
%     sigma_x max 0.2999 km, sigma_log10SP max 0.2000, sizes 3-13, mean 4.80
%
% so FigureS13 can plot it with NO thresholds in the script. For comparison:
% the PCA bisection kept 31,848 and deleting the violating groups outright
% would have kept 28,901.
%
% Mechanism fields are untouched, so all parts of a regrouped cluster carry the
% SAME focal mechanism. Regrouping changes which earthquakes are grouped
% together, never what the composite solution says, and never crosses a parent
% cluster boundary.
%
% Po_Clu1D and Po_Clu3D get identical rows and identical Cluster values, so
% they stay the same length and row aligned.
%
% NEW FIELDS
%   Cluster         the reassigned id. The first part of a regrouped cluster
%                   keeps the parent id; later parts get fresh ids above 9056.
%   Cluster_parent  the id the event had before regrouping, always present.
%   fig10_restored  carried through unchanged.
%
% CAVEAT. 6,961 clusters against 6,769 composites, and the new ids have no
% composite row, so this file cannot be keyed against event1D/event3D. It is a
% FigureS13 product, not a replacement catalogue.
%
% Run:  S13_regroup_assignment   then   Build_QC_PoClu_S13_regroup

function Build_QC_PoClu_S13_regroup()

root = [fm4root ''];

inFile  = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat');
asgFile = fullfile(root, '02-data', 'S13_regroup_assignment.mat');
outFile = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat');
tmpFile = [outFile '.tmp'];

assert(~strcmp(inFile, outFile), 'refusing to overwrite the input');

A = load(asgFile);
keep = isfinite(A.newCluster);
newCl = A.newCluster(keep);
parCl = A.parentCluster(keep);
fprintf('assignment: %d of %d events kept, %d clusters\n', ...
    sum(keep), numel(keep), numel(unique(newCl)));

% MAGNITUDES. Two problems are fixed here.
%
%  1. Po_Clu3D shipped with no Mw / Mw2 / Mo at all, so the 3-D figures filled
%     them from a lookup while the 1-D figures used the stored value. The two
%     never agreed (median difference 0.13, up to 1.83), so the same earthquake
%     was drawn at a different size in the 1-D and 3-D panels.
%  2. The stored Po_Clu1D.Mw was the GROUP magnitude -- constant across every
%     cluster that had one, and present for only 50% of rows -- while the
%     lookup supplied individual magnitudes. One figure therefore mixed two
%     different quantities.
%
% Mw is now set for EVERY row of BOTH structs from 02-data/Mw_lookup_final.mat,
% which is built by Build_Mw_lookup_final.m from the two declared sources:
% 02-data/evMw.txt (Mw, pre-2022) and Axial.MLDDRT2026.txt (ML, 2022-2026).
% Mw_src records which file each value came from.
%
% Mw2 and Mo are left exactly as they were and are now inconsistent with Mw.
% Nothing plots from them: Figure 10 recomputes the moment as 10^(1.5*Mw+9.1)
% in the script, and Figures 6-8 scale by Mw. Do not use them without checking.
magFields = {'Mw','Mw2','Mo'};
mag = struct();

MwLook = load(fullfile(root, '02-data', 'Mw_lookup_final.mat'));
MwMap  = containers.Map(num2cell(double(MwLook.ID)), num2cell(double(MwLook.Mw)));
SrcMap = containers.Map(num2cell(double(MwLook.ID)), MwLook.src);

for k = 1:2
    name = sprintf('Po_Clu%dD', k*2 - 1);
    fprintf('Loading %s (%s)\n', inFile, name);
    S = load(inFile, name);
    P = S.(name);  clear S;
    assert(numel(P) == numel(A.newCluster), ...
        '%s has %d rows, the assignment has %d', name, numel(P), numel(A.newCluster));

    P = P(keep);
    tmp = num2cell(double(newCl));  [P.Cluster]        = tmp{:};
    tmp = num2cell(double(parCl));  [P.Cluster_parent] = tmp{:};
    clear tmp;

    if k == 1
        for q = 2:numel(magFields)          % Mw2 and Mo only; Mw comes from the lookup
            mag.(magFields{q}) = {P.(magFields{q})};
        end
    else
        for q = 2:numel(magFields)
            fq = magFields{q};
            assert(~isfield(P, fq) || all(cellfun(@isempty, {P.(fq)})), ...
                'Po_Clu3D already carries %s -- refusing to overwrite it', fq);
            [P.(fq)] = mag.(fq){:};
        end
        fprintf('  copied %s from Po_Clu1D\n', strjoin(magFields(2:end), ', '));
    end

    % Mw and Mw_src from the declared sources, identically for both structs
    evIDs = double([P.ID]');
    newMw = nan(numel(P), 1);
    newSr = repmat({''}, numel(P), 1);
    for i = 1:numel(P)
        if isKey(MwMap, evIDs(i))
            newMw(i) = MwMap(evIDs(i));
            newSr{i} = SrcMap(evIDs(i));
        end
    end
    tmp = num2cell(newMw);  [P.Mw]     = tmp{:};
    [P.Mw_src] = newSr{:};
    clear tmp;
    fprintf('  Mw from Mw_lookup_final: %d of %d set (%d evMw, %d MLDD, %d missing)\n', ...
        sum(isfinite(newMw)), numel(P), sum(strcmp(newSr,'evMw')), ...
        sum(strcmp(newSr,'MLDD')), sum(~isfinite(newMw)));
    P = P(:);
    fprintf('  %s: %d events, %d clusters\n', name, numel(P), numel(unique([P.Cluster])));

    eval([name ' = P;']);  clear P;                                 %#ok<EVLEQ>
    % One clean write per variable: -append only ever adds a variable this file
    % does not yet have, so nothing is orphaned and the file stays compact.
    if k == 1
        save(tmpFile, name, '-v7.3');
    else
        save(tmpFile, name, '-append');
    end
    clear(name);
end

movefile(tmpFile, outFile, 'f');
d = dir(outFile);
fprintf('\nDone.\n  %s  (%.1f MB)\n', outFile, d.bytes/1e6);
fprintf('  inputs untouched.\n');
end
