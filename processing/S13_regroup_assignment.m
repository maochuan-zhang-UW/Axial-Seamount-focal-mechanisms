%% Step 1 (optimal): regroup the violating clusters, keeping as many events as possible
%
% Supersedes S13_split_assignment.m, which is left in place. That script used a
% recursive PCA bisection and threw away 3,617 events as fragments; this one
% solves each violating cluster exactly and keeps every event that can belong
% to any admissible group.
%
% THE RULE, from section 3.4. A group is admissible when
%
%     n >= 3,   sigma_x < 0.3 km (eq. 5),   sigma_log10SP < 0.2 (eq. 6)
%
% and sigma_log10SP must be DEFINED, i.e. at least one station has two or more
% measurements in the group. FigureS13 excludes a group with an undefined
% sigma (NaN < 0.2 is false), so admitting one here would put a group in the
% catalogue that the figure would silently drop again.
%
% THE METHOD. 1,097 of the 6,893 clusters violate (5) or (6). None holds more
% than 11 events, so for each one:
%
%   * enumerate all 2^n subsets and mark the admissible ones. sigma_x and
%     sigma_log10SP come from per-subset sums (sum p, sum |p|^2, and per
%     station sum v, sum v^2, count), so every subset costs O(1) and the whole
%     enumeration is three matrix products;
%   * find the partition into disjoint admissible subsets that covers the most
%     events, by subset-sum dynamic programming over the 3^n submask pairs.
%     Total work over all 1,097 clusters is 6.4e6 steps.
%
% The result is optimal: no other way of regrouping that cluster, under these
% criteria, retains more of its earthquakes. Events left over are those that
% belong to no admissible group at all -- every cluster of 3 that violates a
% criterion loses all three, because its only subset of size >= 3 is itself.
%
% Regrouping is done WITHIN a parent cluster only. Members of different
% clusters carry different composite mechanisms and, by equation (4), different
% polarity patterns; merging across clusters would invent a group the polarity
% data does not support.
%
% Output: 02-data/S13_regroup_assignment.mat
%           newCluster    35465 x 1, reassigned id (NaN = no admissible group)
%           parentCluster 35465 x 1
%
% Run:  S13_regroup_assignment

function S13_regroup_assignment()

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

stations  = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
MIN_GROUP = 3;
MAX_LOC   = 0.3;
MAX_SPR   = 0.2;

inFile = fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC.mat');
fprintf('Loading %s (Po_Clu1D)\n', inFile);
S = load(inFile, 'Po_Clu1D');
Po = S.Po_Clu1D;  clear S;
nEv = numel(Po);
fprintf('  %d events\n', nEv);

[x, y] = latlon2xy_no_rotate([Po.lat], [Po.lon]);
XYZ = [x(:) y(:) [Po.depth]'];
cl  = [Po.Cluster]';

SP = nan(nEv, numel(stations));
for j = 1:numel(stations)
    v = {Po.(['SP_' stations{j}])};
    for i = 1:nEv
        if ~isempty(v{i}), SP(i,j) = v{i}(1); end
    end
end
clear Po v
LSP = nan(size(SP));
pos = SP > 0;
LSP(pos) = log10(SP(pos));

uc = unique(cl);
newCluster    = nan(nEv, 1);
parentCluster = cl;
nextId = max(uc) + 1;

nPass = 0; nBad = 0; nParts = 0; nLost = 0; nUnsalvageable = 0;
for k = 1:numel(uc)
    idx = find(cl == uc(k));
    [sx, ss] = spreads(idx, XYZ, LSP);
    if numel(idx) >= MIN_GROUP && sx < MAX_LOC && isfinite(ss) && ss < MAX_SPR
        newCluster(idx) = uc(k);
        nPass = nPass + 1;
        continue
    end
    nBad = nBad + 1;
    parts = bestPartition(idx, XYZ, LSP, MIN_GROUP, MAX_LOC, MAX_SPR);
    if isempty(parts), nUnsalvageable = nUnsalvageable + 1; end
    covered = 0;
    for p = 1:numel(parts)
        if p == 1, id = uc(k); else, id = nextId; nextId = nextId + 1; end
        newCluster(parts{p}) = id;
        covered = covered + numel(parts{p});
    end
    nParts = nParts + numel(parts);
    nLost  = nLost + numel(idx) - covered;
end

keep = isfinite(newCluster);
fprintf('\n  clusters admissible as they stand : %d\n', nPass);
fprintf('  clusters violating (5) or (6)     : %d  ->  %d admissible groups\n', nBad, nParts);
fprintf('    of those, nothing salvageable   : %d\n', nUnsalvageable);
fprintf('  events with no admissible group   : %d\n', nLost);
fprintf('  events kept                       : %d of %d\n', sum(keep), nEv);
fprintf('  clusters after regrouping         : %d\n', numel(unique(newCluster(keep))));

un = unique(newCluster(keep));
sxv = nan(numel(un),1); ssv = nan(numel(un),1); nv = nan(numel(un),1);
for k = 1:numel(un)
    idx = find(newCluster == un(k));
    [sxv(k), ssv(k)] = spreads(idx, XYZ, LSP);
    nv(k) = numel(idx);
end
fprintf('\n  VERIFY  sigma_x       max %.4f km (limit %.1f)\n', max(sxv), MAX_LOC);
fprintf('  VERIFY  sigma_log10SP max %.4f    (limit %.1f, %d undefined)\n', ...
    max(ssv), MAX_SPR, sum(~isfinite(ssv)));
fprintf('  VERIFY  group size    min %d, max %d, mean %.2f\n', min(nv), max(nv), mean(nv));
assert(all(sxv < MAX_LOC),  'a surviving group violates equation (5)');
assert(all(isfinite(ssv) & ssv < MAX_SPR), 'a surviving group violates equation (6)');
assert(all(nv >= MIN_GROUP), 'a surviving group is below the size floor');

outFile = fullfile(root, '02-data', 'S13_regroup_assignment.mat');
save(outFile, 'newCluster', 'parentCluster', 'MIN_GROUP', 'MAX_LOC', 'MAX_SPR');
fprintf('\nSaved %s\n', outFile);
end


function [sx, ss] = spreads(idx, XYZ, LSP)
P  = XYZ(idx,:);
dP = P - mean(P,1);
sx = sqrt(mean(sum(dP.^2, 2)));
num = 0; den = 0;
for j = 1:size(LSP,2)
    v = LSP(idx,j);  v = v(isfinite(v));
    if numel(v) >= 2
        num = num + sum((v - mean(v)).^2);
        den = den + numel(v);
    end
end
if den == 0, ss = NaN; else, ss = sqrt(num/den); end
end


function parts = bestPartition(idx, XYZ, LSP, MIN_GROUP, MAX_LOC, MAX_SPR)
%BESTPARTITION  Exact maximum-coverage partition into admissible subsets.
parts = {};
nb = numel(idx);
if nb < MIN_GROUP, return; end
nm = 2^nb;

% membership matrix, bit j <-> member j
mv = (0:nm-1)';
M  = false(nm, nb);
for j = 1:nb, M(:,j) = bitget(mv, j) == 1; end
Md = double(M);
cnt = sum(Md, 2);

% sigma_x^2 = (sum |p|^2)/n - |sum p / n|^2
P   = XYZ(idx,:);
S1  = Md * P;
Sq  = Md * sum(P.^2, 2);
sx2 = Sq ./ cnt - sum((S1 ./ cnt).^2, 2);
sx2(cnt == 0) = Inf;

% sigma_log10SP^2 = sum_j [sum v^2 - (sum v)^2/n_j] / sum_j n_j, over stations
% with n_j >= 2 in the subset
num = zeros(nm,1);  den = zeros(nm,1);
for j = 1:size(LSP,2)
    v = LSP(idx,j);
    present = isfinite(v);
    vz = v;  vz(~present) = 0;
    nj  = Md * double(present);
    sj  = Md * vz;
    sqj = Md * (vz.^2);
    use = nj >= 2;
    num(use) = num(use) + (sqj(use) - sj(use).^2 ./ nj(use));
    den(use) = den(use) + nj(use);
end
ss2 = num ./ den;                 % NaN where den == 0, i.e. undefined
ss2(den == 0) = Inf;              % undefined is NOT admissible: see the header

valid = cnt >= MIN_GROUP & sx2 < MAX_LOC^2 & ss2 < MAX_SPR^2;
if ~any(valid), return; end

% max-coverage DP over submasks
best   = zeros(nm,1);
choice = zeros(nm,1);
for mask = 1:nm-1
    i  = find(bitget(mask, 1:nb), 1);
    bi = bitshift(1, i-1);
    rest = bitxor(mask, bi);
    b = best(rest + 1);  ch = 0;          % option: member i joins no group
    sub = rest;
    while true
        Ssub = bitor(sub, bi);
        if valid(Ssub + 1)
            v = best(bitxor(mask, Ssub) + 1) + cnt(Ssub + 1);
            if v > b, b = v;  ch = Ssub; end
        end
        if sub == 0, break; end
        sub = bitand(sub - 1, rest);
    end
    best(mask + 1) = b;  choice(mask + 1) = ch;
end

mask = nm - 1;
while mask > 0
    ch = choice(mask + 1);
    if ch == 0
        i = find(bitget(mask, 1:nb), 1);
        mask = bitxor(mask, bitshift(1, i-1));
    else
        parts{end+1} = idx(bitget(ch, 1:nb) == 1);  %#ok<AGROW>
        mask = bitxor(mask, ch);
    end
end
end
