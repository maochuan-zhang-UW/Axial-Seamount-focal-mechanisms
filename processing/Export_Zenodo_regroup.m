%% Export_Zenodo_regroup -- open-format tables of the final catalogue for Zenodo
%
% Writes CSV versions of the final (regrouped, SKHASH Loose QC) catalogue to
% data/catalog/ :
%
%   composite_Focal_Mechanisms_1D.csv / _3D.csv   one row per earthquake group
%   earthquakes_Focal_Mechanisms_1D.csv / _3D.csv            one row per earthquake, with its
%                                           group, polarities, S/P ratios and
%                                           the composite mechanism it carries
%
% Inputs (FM4 root):
%   Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat         event1D / event3D
%   Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat  Po_Clu1D / Po_Clu3D
%
% Only scalar and short fixed-length fields are written. Times are UTC ISO 8601.
% Column definitions are in submission/Zenodo/README.md.

clearvars;
root = [fm4root ''];
outDir = fullfile(root, 'catalog');
if ~isfolder(outDir), mkdir(outDir); end
addpath(genpath(fullfile(root, '01-scripts')));

stations = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};

%% Composite mechanisms (one row per group)
E = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat'), 'event1D', 'event3D');
for model = {'1D', '3D'}
    ev = E.(['event' model{1}]);
    fprintf('event%s: %d groups, fields: %s\n', model{1}, numel(ev), strjoin(fieldnames(ev)', ' '));
    % Plot colours and the stale Mw2/Mo columns (never updated after the 2026-09-01
    % magnitude fix; inconsistent with Mw) are not exported.
    ev = rmfield(ev, intersect(fieldnames(ev), {'color','color2','Mw2','Mo','check'}));
    T = struct2flat(ev);
    T.time = string(datestr(T.time, 'yyyy-mm-ddTHH:MM:SS.FFF'));   % datenum -> UTC ISO 8601
    writetable(T, fullfile(outDir, sprintf('composite_Focal_Mechanisms_%s.csv', model{1})));
end

%% Earthquakes (one row per event)
for model = {'1D', '3D'}
    S = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat'), ['Po_Clu' model{1}]);
    pc = S.(['Po_Clu' model{1}]);  clear S;
    n = numel(pc);
    g = @(f) arrayfun(@(e) firstnum(e.(f)), pc(:));
    s = @(f) arrayfun(@(e) string(char(e.(f))), pc(:));
    T = table();
    T.event_id      = g('ID');
    T.time_utc      = string(datestr(g('on'), 'yyyy-mm-ddTHH:MM:SS.FFF'));
    T.lat           = g('lat');   T.lon = g('lon');   T.depth_km = g('depth');
    T.Mw            = g('Mw');    T.Mw_source = s('Mw_src');
    T.region        = s('Region');
    T.group_id      = g('Cluster');  T.parent_group_id = g('Cluster_parent');
    for k = 1:numel(stations)
        T.(['pol_' stations{k}]) = g(['Po_' stations{k}]);
        T.(['SP_' stations{k}]) = g(['SP_' stations{k}]);   % S/P amplitude ratio (linear); 0 = not measured
    end
    T.n_polarities  = g('PoALL');  T.n_SP = g('SP_All');
    av = cell2mat(arrayfun(@(e) pad3(e.avmech), pc(:), 'UniformOutput', false));
    T.strike = av(:,1);  T.dip = av(:,2);  T.rake = av(:,3);
    T.quality       = s('mechqual');  T.fault_type = s('faultType');
    T.mech_prob     = g('mechprob');  T.nodal_plane_unc = g('avfnorm_uncert');
    T.polarity_misfit = g('polmisfit');  T.max_azimuthal_gap = g('max_azimgap');
    T.max_takeoff_gap = g('max_takeoff');
    writetable(T, fullfile(outDir, sprintf('earthquakes_Focal_Mechanisms_%s.csv', model{1})));
    fprintf('earthquakes_Focal_Mechanisms_%s.csv: %d rows\n', model{1}, n);
end

%% helpers
function v = firstnum(x)
if isempty(x) || ~isnumeric(x) && ~islogical(x), v = NaN; else, v = double(x(1)); end
end
function v = pad3(x)
x = double(x(:)'); v = nan(1,3); v(1:min(3,numel(x))) = x(1:min(3,numel(x)));
end
function T = struct2flat(st)
% scalar numeric -> column, char -> string column, short numeric vectors -> _1.._n
fn = fieldnames(st);  T = table();
for i = 1:numel(fn)
    f = fn{i};  vals = {st.(f)};
    if all(cellfun(@(v) ischar(v) || isstring(v), vals))
        T.(f) = string(vals(:));
    elseif all(cellfun(@(v) (isnumeric(v) || islogical(v)) && numel(v) <= 1, vals))
        T.(f) = cellfun(@(v) firstnum(v), vals(:));
    elseif all(cellfun(@(v) isnumeric(v) && numel(v) <= 6, vals))
        m = max(cellfun(@numel, vals));
        for j = 1:m
            T.(sprintf('%s_%d', f, j)) = cellfun(@(v) getj(v, j), vals(:));
        end
    else
        fprintf('  skipped field %s (non-scalar/long)\n', f);
    end
end
end
function v = getj(x, j)
x = double(x(:)); if numel(x) >= j, v = x(j); else, v = NaN; end
end
