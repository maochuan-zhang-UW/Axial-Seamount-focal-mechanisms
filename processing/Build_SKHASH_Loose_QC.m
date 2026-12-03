%% Build the gap-screened ("QC") copies of the two loose SKHASH products
%
% Writes NEW files; the two originals are opened read-only and never modified.
%
%   in   Event1D_3D_Extend_SKAHSH_Loose.mat          event1D / event3D,  9,051 each
%        Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat   Po_Clu1D / Po_Clu3D, 45,810 each
%
%   out  Event1D_3D_Extend_SKAHSH_Loose_QC.mat
%        Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat
%
% CRITERION, the same one used by the Figure 4/6/7/8/10 and S14/S15/S17/S18
% _QC scripts:
%
%       max_azimgap <= 240 deg   AND   max_takeoff <= 60 deg
%       AND the group has at least 3 earthquakes
%
% The gap terms are evaluated on the 1-D values. event3D / Po_Clu3D carry these two fields for
% only ~half their rows (the carried-over published composites have neither),
% so screening the 3-D products on their own values would delete the 2015 core
% and would also leave the 1-D and 3-D copies describing different clusters.
% One reference, applied to all four structures, keeps them consistent.
%
% TWO THINGS THAT MATTER FOR CORRECTNESS
%
%  1. event1D and event3D are NOT row-aligned -- their rows agree up to about
%     index 3900 and are permuted after that. They are therefore each filtered
%     by membership of `id` in the surviving id set, never by a shared logical
%     mask. Po_Clu1D and Po_Clu3D ARE row-aligned (checked on ID, Cluster, on
%     and lat), but they are filtered by Cluster membership too, for the same
%     reason of not depending on an alignment assumption.
%
%  2. The per-event files are filtered on the SURVIVING COMPOSITE ID SET, not
%     by recomputing the cut from their own max_azimgap/max_takeoff. The two
%     routes are numerically identical (checked: the per-event fields
%     reproduce the composite fields exactly, keyed on Cluster == id), but
%     going through the id set guarantees the composite file and the per-event
%     file describe exactly the same clusters.
%
% THE MINIMUM GROUP SIZE, added 2026-08-31 at the user's request
%
% The clustering in section 3.4 of the paper forms groups of 3 to 12
% earthquakes, but the delivered loose catalogue contains 8 clusters holding
% only 2 events (and 59 holding 13). Whatever produced the 2-event groups, a
% composite mechanism built on two earthquakes is not what the method section
% describes, so they are dropped here. Five of the eight survive the gap
% screen; two of those five are quality A with a classified fault type and so
% were actually being drawn in Figures 6 and 7.
%
% Group size is counted from Po_Clu1D, because the composite structs carry no
% group-size field: polnum counts polarities, not earthquakes. That costs one
% extra load of the per-event file, which is why section 0 exists.
%
% The 13-event groups are LEFT ALONE -- they were not part of the request.
%
% Output is -v7.3, matching the inputs and required by the >2 GB size.
%
% Run:  Build_SKHASH_Loose_QC

function Build_SKHASH_Loose_QC()

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

MAX_AZGAP  = 240;
MAX_TKOGAP = 60;
MIN_GROUP  = 3;

inComp  = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose.mat');
inPoClu = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat');
outComp = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC.mat');
outPoClu= fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat');

assert(~strcmp(inComp, outComp) && ~strcmp(inPoClu, outPoClu), ...
    'refusing to overwrite an input');

%% ---------------- 0. group sizes from the per-event file ----------------
% Counted on Po_Clu1D. Po_Clu3D is row-aligned with it and carries the same
% Cluster column, so one count serves both.
fprintf('Loading %s (Po_Clu1D) for group sizes\n', inPoClu);
S = load(inPoClu, 'Po_Clu1D');
P = S.Po_Clu1D;  clear S;
clAll = nan(numel(P), 1);
for i = 1:numel(P)
    if ~isempty(P(i).Cluster)
        clAll(i) = double(P(i).Cluster(1));
    end
end
clear P;
[uCl, ~, gi] = unique(clAll(isfinite(clAll)));
nPerCl = accumarray(gi, 1);
bigIds = uCl(nPerCl >= MIN_GROUP);
fprintf('  %d clusters, sizes %d-%d; %d hold fewer than %d events\n', ...
    numel(uCl), min(nPerCl), max(nPerCl), sum(nPerCl < MIN_GROUP), MIN_GROUP);

%% ---------------- 1. composite file ----------------
fprintf('Loading %s\n', inComp);
S = load(inComp, 'event1D', 'event3D');
event1D = S.event1D;  event3D = S.event3D;  clear S;
fprintf('  event1D %d, event3D %d\n', numel(event1D), numel(event3D));

% The screen, evaluated on 1-D.
%
% Cast PER ELEMENT, not with [event1D.max_azimgap]. 3,899 of the 9,051 rows
% store these two fields as int16 and the rest as double; MATLAB concatenation
% resolves the mixed set to int16 and silently ROUNDS every double on the way
% in. A take-off of 60.4 then reads as 60 and passes the cut. That route gives
% 6,827 survivors instead of the correct 6,774.
azm = arrayfun(@(e) double(e.max_azimgap(1)), event1D);
tko = arrayfun(@(e) double(e.max_takeoff(1)), event1D);
assert(all(isfinite(azm)) && all(isfinite(tko)), ...
    '1-D reference has missing max_azimgap/max_takeoff');

ids1     = arrayfun(@(e) double(e.id(1)), event1D);
bigMask  = ismember(ids1, bigIds);
keepMask = (azm <= MAX_AZGAP) & (tko <= MAX_TKOGAP) & bigMask;
keepIds  = ids1(keepMask);

fprintf('  fail azimgap > %d : %d\n', MAX_AZGAP, sum(azm > MAX_AZGAP));
fprintf('  fail takeoff > %d : %d\n', MAX_TKOGAP, sum(tko > MAX_TKOGAP));
fprintf('  fail size    < %d : %d (%d of them also fail a gap)\n', ...
    MIN_GROUP, sum(~bigMask), ...
    sum(~bigMask & ((azm > MAX_AZGAP) | (tko > MAX_TKOGAP))));
fprintf('  fail any          : %d\n', sum(~keepMask));
fprintf('  KEEP              : %d of %d (%.1f%%)\n', ...
    numel(keepIds), numel(event1D), 100*numel(keepIds)/numel(event1D));

% filter each struct by id membership -- the two are not row-aligned
event1D = event1D(ismember(arrayfun(@(e) double(e.id(1)), event1D), keepIds));
event3D = event3D(ismember(arrayfun(@(e) double(e.id(1)), event3D), keepIds));
fprintf('  after screen: event1D %d, event3D %d\n', numel(event1D), numel(event3D));
assert(numel(event1D) == numel(keepIds) && numel(event3D) == numel(keepIds), ...
    'composite filtering did not produce the expected count');
assert(isequal(sort(arrayfun(@(e) double(e.id(1)), event3D)), sort(keepIds)), ...
    'event3D id set does not match the kept set');

% Saved in the DEFAULT (v7) format, matching the input: the original composite
% file is v7, and -v7.3 inflates this struct array from 37 MB to 165 MB and
% makes it unreadable by scipy.io.loadmat. The per-event file below must be
% -v7.3 because it exceeds 2 GB, as its input does.
fprintf('Saving %s\n', outComp);
save(outComp, 'event1D', 'event3D');
clear event1D event3D;

%% ---------------- 2. per-event file, one struct at a time ----------------
% Loading both at once would hold ~2.4 GB; doing them separately and using
% -append keeps peak memory to roughly one struct.
for k = 1:2
    name = sprintf('Po_Clu%dD', k*2 - 1);        % Po_Clu1D, Po_Clu3D

    fprintf('Loading %s (%s)\n', inPoClu, name);
    S = load(inPoClu, name);
    P = S.(name);  clear S;
    nBefore = numel(P);

    cl = nan(nBefore, 1);
    for i = 1:nBefore
        if ~isempty(P(i).Cluster)
            cl(i) = double(P(i).Cluster(1));
        end
    end
    nNoCluster = sum(~isfinite(cl));
    keep = ismember(cl, keepIds);
    P = P(keep);

    fprintf('  %s: %d -> %d events (%.1f%% kept, %d had no Cluster)\n', ...
        name, nBefore, numel(P), 100*numel(P)/nBefore, nNoCluster);

    eval([name ' = P;']);  clear P;                                  %#ok<EVLEQ>
    if k == 1
        fprintf('Saving %s\n', outPoClu);
        save(outPoClu, name, '-v7.3');
    else
        fprintf('Appending %s\n', name);
        save(outPoClu, name, '-append');
    end
    clear(name);
end

%% ---------------- 3. report ----------------
d1 = dir(outComp);  d2 = dir(outPoClu);
fprintf('\nDone.\n');
fprintf('  %s  (%.1f MB)\n', outComp,  d1.bytes/1e6);
fprintf('  %s  (%.1f MB)\n', outPoClu, d2.bytes/1e6);
fprintf('  originals untouched.\n');
end
