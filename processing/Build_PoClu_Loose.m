%% Build Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat
%
% The loose SKHASH run ships only composites (Event1D_3D_Extend_SKAHSH_Loose.mat,
% event1D and event3D, 9,051 each). Figures 6-8 need a PER-EVENT catalogue, so
% this takes the strict per-event file and swaps its mechanism fields for the
% loose solution of the same cluster.
%
%   in   Event1D_3D_Extend_SKAHSH_Po_Clu.mat   Po_Clu1D / Po_Clu3D, 45,810 events
%        Event1D_3D_Extend_SKAHSH_Loose.mat    event1D / event3D, 9,051 composites
%   out  Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat
%
% THE KEY. Po_Clu.Cluster is the composite id. Verified before use: the 9,051
% distinct Cluster values are exactly the 9,051 loose composite ids, and the
% 7,511 clusters that carry a mechanism in the strict per-event file are exactly
% the 7,511 strict composite ids. So the join is one-to-one and total -- every
% event gets a loose mechanism, where the strict file left 6,926 of them empty.
%
% WHAT IS COPIED, AND WHAT IS NOT. Only the mechanism travels from composite to
% event. Each event keeps its own hypocentre (lat/lon/depth/on), its own ID and
% Cluster, its own picks and polarities (Po_*, SP_*, NSP_*, DDt_*, W_*, PoALL),
% Region and source_flag, and -- for Po_Clu1D -- its own Mw/Mw2/Mo. The
% composite's mean position goes into the fm_* fields, which is what they are
% for. Po_Clu3D carries no magnitude fields in either version; that is a
% property of the input, not of this script.

clear; clc;
set(0, 'DefaultFigureVisible', 'off');

DL   = fm4root();
inPC = fullfile(DL, 'Event1D_3D_Extend_SKAHSH_Po_Clu.mat');
inLo = fullfile(DL, 'Event1D_3D_Extend_SKAHSH_Loose.mat');
out  = fullfile(DL, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose.mat');

% Mechanism fields carried from the composite onto each of its member events.
FM_FIELDS = { ...
    'avmech', 'avfnorm', 'avslip', 'avfnorm_uncert', 'avslip_uncert', ...
    'b_axis', 't_axis', 'p_axis', 'b_l', 't_l', 'p_l', ...
    'mechqual', 'mechprob', 'polmisfit', 'polnum', 'namp', 'mavg', ...
    'stdr', 'nmult', 'max_azimgap', 'max_takeoff', 'check', ...
    'faultType', 'color', 'color2'};

% Composite position -> the event's fm_* fields
POS_MAP = {'fm_lat', 'lat'; 'fm_lon', 'lon'; 'fm_depth', 'depth'; 'fm_time', 'time'};

if isfile(out)
    fprintf('removing previous %s\n', out);
    delete(out);
end

for pass = 1:2
    if pass == 1
        pcVar = 'Po_Clu1D';  loVar = 'event1D';
    else
        pcVar = 'Po_Clu3D';  loVar = 'event3D';
    end
    fprintf('\n===== %s =====\n', pcVar);

    t = tic;
    S  = load(inPC, pcVar);   ev = S.(pcVar);    clear S;
    L  = load(inLo, loVar);   comp = L.(loVar);  clear L;
    fprintf('loaded %d events and %d loose composites (%.0f s)\n', ...
        numel(ev), numel(comp), toc(t));

    % ---- join on cluster id ---------------------------------------------
    clu = [ev.Cluster];
    cid = [comp.id];
    if numel(clu) ~= numel(ev)
        error(['Cluster has empty entries: [ev.Cluster] gave %d values for ' ...
               '%d events, so every assignment below would be misaligned'], ...
              numel(clu), numel(ev));
    end
    [tf, loc] = ismember(clu, cid);
    fprintf('  %d of %d events matched a loose composite (%.1f%%)\n', ...
        sum(tf), numel(ev), 100*mean(tf));
    if ~all(tf)
        error('%d events have a Cluster with no loose composite', sum(~tf));
    end

    nBefore = sum(~cellfun(@isempty, {ev.mechqual}));

    % ---- copy the mechanism ---------------------------------------------
    for k = 1:numel(FM_FIELDS)
        f = FM_FIELDS{k};
        if ~isfield(comp, f)
            warning('loose composites have no field %s, skipped', f);
            continue
        end
        vals = {comp(loc).(f)};
        [ev.(f)] = vals{:};
    end
    for k = 1:size(POS_MAP, 1)
        vals = {comp(loc).(POS_MAP{k,2})};
        [ev.(POS_MAP{k,1})] = vals{:};
    end

    nAfter = sum(~cellfun(@isempty, {ev.mechqual}));
    fprintf('  events with a mechanism: %d -> %d\n', nBefore, nAfter);
    qs = [ev.mechqual];
    fprintf('  quality  A %d  B %d  C %d  D %d\n', ...
        sum(qs=='A'), sum(qs=='B'), sum(qs=='C'), sum(qs=='D'));
    fts = [ev.faultType];
    fprintf('  faultType N %d  R %d  S %d  U %d\n', ...
        sum(fts=='N'), sum(fts=='R'), sum(fts=='S'), sum(fts=='U'));

    % ---- save -------------------------------------------------------------
    t = tic;
    tmp.(pcVar) = ev;  %#ok<STRNU>
    if pass == 1
        save(out, '-struct', 'tmp', '-v7.3');
    else
        save(out, '-struct', 'tmp', '-v7.3', '-append');
    end
    clear tmp ev comp;
    fprintf('  written (%.0f s)\n', toc(t));
end

d = dir(out);
fprintf('\nSaved %s  (%.2f GB)\n', out, d.bytes/1e9);
