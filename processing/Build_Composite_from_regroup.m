%% Build a composite file that matches the regrouped per-event catalogue
%
%   in   Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat  Po_Clu1D/Po_Clu3D
%        Event1D_3D_Extend_SKAHSH_Loose_QC.mat                 event1D/event3D
%                                                              (reference only)
%   out  Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat         event1D/event3D
%
% NOTHING EXISTING IS MODIFIED. In particular
% Event1D_3D_Extend_SKAHSH_Loose_QC_pre_minsize3.mat is left alone -- it is the
% backup taken BEFORE the 2-event clusters were removed, so building on it
% would reinstate the five clusters that were deliberately dropped.
%
% WHY
%
% After the regrouping, the per-event file holds 6,961 clusters while the
% composite file holds 6,769, and 356 of the per-event ids are new. Anything
% that keys Po_Clu.Cluster against event.id therefore breaks. This writes one
% composite row per cluster of the regrouped catalogue, so the join works
% again in both directions.
%
% HOW EACH FIELD IS SET
%
%   id                     the regrouped Cluster
%   time, lat, lon, depth  the MEAN over the group's members, which is how the
%                          existing composite file is built (checked: it
%                          reproduces its own lat/lon to 5e-7, depth and Mw to
%                          machine precision, time to about a second)
%   everything else        copied from the members, which all carry the same
%                          value because a composite solution was assigned to
%                          each of its earthquakes. The script ASSERTS that
%                          constancy field by field rather than trusting it.
%
% The mechanism is therefore identical across every part of a split parent,
% which is what was asked for.
%
% WHAT THIS DOES NOT DO, and it matters
%
% The mechanisms are NOT re-inverted. A group of 4 carved out of a parent of 9
% carries the composite computed from all 9 earthquakes' polarities and S/P
% ratios, not from its own 4. polnum, polmisfit, mechqual, mechprob, stdr,
% namp, mavg, nmult, max_azimgap and max_takeoff all still describe the PARENT
% group, and are copied unchanged for exactly that reason: they are the inputs
% the carried mechanism really came from, and recomputing them would claim the
% solution rests on data it does not. Only the geometry and timing describe the
% new group. Three fields record the provenance:
%
%   id_parent   the cluster this row was derived from
%   nEvents     how many earthquakes are in the new group
%   regrouped   1 if the parent was split or lost members, 0 if untouched
%
% If a new group needs a mechanism of its own, SKHASH has to be re-run on the
% 356 new groups -- and on their 345 parents, which no longer exist as groups.
%
% Run:  Build_Composite_from_regroup

function Build_Composite_from_regroup()

root = [fm4root ''];

inPoClu = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat');
refComp = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC.mat');
outFile = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat');
assert(~strcmp(outFile, refComp), 'refusing to overwrite the reference composite');

R = load(refComp, 'event1D', 'event3D');
% event1D and event3D share an id set but are NOT row aligned, so each needs
% its own id index. Using the 1-D row number to reach into event3D compares
% unrelated clusters.
refIdx = struct('event1D', containers.Map('KeyType','double','ValueType','double'), ...
                'event3D', containers.Map('KeyType','double','ValueType','double'));
for nm = {'event1D','event3D'}
    A = R.(nm{1});
    for j = 1:numel(A), refIdx.(nm{1})(double(A(j).id(1))) = j; end
end
refIdList = cell2mat(keys(refIdx.event1D))';

% Member count of every ORIGINAL cluster, so a group can be told apart from a
% trimmed or split part of it. Read from the catalogue the regrouping started
% from, not from the regrouped file.
Q = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat'), 'Po_Clu1D');
qcl = [Q.Po_Clu1D.Cluster]';  clear Q;
[uq, ~, gq] = unique(qcl);
origCount = containers.Map(num2cell(double(uq)), num2cell(accumarray(gq, 1)));

for k = 1:2
    pname = sprintf('Po_Clu%dD', k*2 - 1);
    ename = sprintf('event%dD',  k*2 - 1);
    fields = fieldnames(R.(ename));          % keep the published field order
    % event3D has no Mw / Mw2 / Mo in the reference file. Po_Clu3D now carries
    % them (copied from the 1-D catalogue by Build_QC_PoClu_S13_regroup), so add
    % them here as well and the 1-D and 3-D composites match in size.
    for q = {'Mw','Mw2','Mo','Mw_src'}
        if ~ismember(q{1}, fields), fields{end+1} = q{1}; end   %#ok<AGROW>
    end

    fprintf('Loading %s (%s)\n', inPoClu, pname);
    S = load(inPoClu, pname);
    P = S.(pname);  clear S;
    n = numel(P);
    fprintf('  %d events\n', n);

    cl  = [P.Cluster]';
    par = [P.Cluster_parent]';
    lat = [P.lat]';  lon = [P.lon]';  dep = [P.depth]';  on = [P.on]';
    mw  = [P.Mw]';   srcs = {P.Mw_src};

    [uc, ~, gi] = unique(cl);
    nG = numel(uc);
    fprintf('  %d clusters\n', nG);

    % fields taken from the members, i.e. everything the composite has that is
    % not group geometry
    % Mw now varies within a group -- it is the earthquake's own magnitude, not
    % the group's -- so it is averaged like the geometry rather than asserted
    % constant. Mw_src can also vary across the 2021/2022 source boundary.
    carried = setdiff(fields, {'id','time','lat','lon','depth','Mw','Mw_src'}, 'stable');

    ev = repmat(emptyRow(fields), nG, 1);
    for g = 1:nG
        m = find(gi == g);
        ev(g).id    = uc(g);
        ev(g).time  = mean(on(m));
        ev(g).lat   = mean(lat(m));
        ev(g).lon   = mean(lon(m));
        ev(g).depth = mean(dep(m));
        ev(g).Mw     = mean(mw(m), 'omitnan');
        ev(g).Mw_src = srcs{m(1)};
        for f = 1:numel(carried)
            fn = carried{f};
            v0 = P(m(1)).(fn);
            for q = 2:numel(m)
                assert(isequaln(P(m(q)).(fn), v0), ...
                    'field %s is not constant within cluster %d', fn, uc(g));
            end
            ev(g).(fn) = v0;
        end
        ev(g).id_parent = par(m(1));
        ev(g).nEvents   = numel(m);
        % regrouped: this group is not the parent group. A part is always a
        % subset, so equal size means the same set.
        ev(g).regrouped = double(numel(m) ~= origCount(double(par(m(1)))));
    end

    nSplitPar = numel(unique(par(cl ~= par)));
    fprintf('  rows derived from a split or trimmed parent: %d\n', sum([ev.regrouped]));
    fprintf('  parents that were split: %d\n', nSplitPar);

    % ---- verify against the reference composite where a row exists ----
    nChk = 0; nBadMech = 0; maxdLat = 0; maxdT = 0;
    for g = 1:nG
        if ev(g).regrouped, continue; end          % group unchanged -> comparable
        if ~isKey(refIdx.(ename), double(ev(g).id)), continue; end
        j = refIdx.(ename)(double(ev(g).id));
        nChk = nChk + 1;
        if ~isequaln(ev(g).avmech, R.(ename)(j).avmech) || ...
           ~isequaln(ev(g).faultType, R.(ename)(j).faultType) || ...
           ~isequaln(ev(g).mechqual, R.(ename)(j).mechqual)
            nBadMech = nBadMech + 1;
        end
        maxdLat = max(maxdLat, abs(double(ev(g).lat) - double(R.(ename)(j).lat)));
        maxdT   = max(maxdT,   abs(double(ev(g).time) - double(R.(ename)(j).time)));
    end
    fprintf('  checked %d untouched rows against the reference composite:\n', nChk);
    fprintf('    mechanism mismatches %d, max |dlat| %.3g, max |dtime| %.3g d\n', ...
        nBadMech, maxdLat, maxdT);
    assert(nBadMech == 0, 'a reconstructed row disagrees with the reference composite');

    newIds = setdiff(uc, refIdList);
    fprintf('  clusters with no row in the reference composite: %d\n', numel(newIds));

    eval([ename ' = ev;']);  clear ev P;                            %#ok<EVLEQ>
    if k == 1
        save(outFile, ename);            % v7, as the reference file is
    else
        save(outFile, ename, '-append');
    end
    clear(ename);
end

d = dir(outFile);
fprintf('\nDone.\n  %s  (%.1f MB)\n', outFile, d.bytes/1e6);
fprintf('  inputs untouched.\n');
end


function r = emptyRow(fields)
for i = 1:numel(fields), r.(fields{i}) = []; end
r.id_parent = [];  r.nEvents = [];  r.regrouped = [];
end
