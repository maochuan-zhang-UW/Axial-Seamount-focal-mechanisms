%% Step 1 of the Figure 9 rebuild -- write the stress-inversion input files
% REGROUP VARIANT, 2026-09-01. Reads the regrouped final catalogue
% (Event1D_3D_Extend_SKAHSH_*_Loose_QC_regroup.mat, 6,961 groups,
% every group satisfying eq. 5 and 6). The 240/60 ray-coverage screen
% is ALREADY BAKED INTO THAT FILE, so the inline screen below is neutralised
% (thresholds set to Inf) rather than deleted, which keeps the diagnostic
% print and the code shape identical to the sibling script.
% NOTE: a split group inherits its parent's solution, so the 6,961 rows carry
% only 6,605 DISTINCT mechanisms; 356 are duplicates.
% The script this was derived from is left untouched.
%
%
% Figure09_StressInversion_Final.m reads 18 files
%
%     <Group>_<Period>_Output_P.mat        6 groups x 3 periods
%
% from stressinverse_1.1.3/Output/Output_for6_final/. Neither that directory
% nor that package exists on this machine, so the inversions have to be run
% again. This script writes their inputs.
%
% The StressInverse input format is three columns, strike/dip/rake, with a
% MATLAB-style comment line. Po_Clu.avmech is already [strike dip rake], so
% each file is a direct write of avmech -- read_mechanisms.m derives the
% auxiliary plane itself.
%
% QC VARIANT of Export_StressInput_ext2026.m; that script is untouched.
%
% ONE CATALOGUE is exported here:
%
%   regroup   Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat, Po_Clu1D
%   (renamed from qc2026 so it writes a NEW input directory and does not
%    clobber the existing qc2026 stress inputs)
%            34,693 events in 6,774 gap-screened clusters, 1-D solutions
%
% i.e. the final product of Build_SKHASH_Loose_QC.m, replacing the merged
% F_Cl_Merge_withFM_Mw.mat that the ext2026 export used. The 1-D column is the
% right one: the paper's stress inversion is on the 1-D mechanisms.
%
% The base2021 baseline is NOT re-exported -- it is the published catalogue and
% is unaffected by the screen, so the existing base2021 inputs and outputs
% still stand and can still be used for comparison.
%
% Everything else -- group definitions, the Figure 5 pre-filter, the A/B cut,
% the two drop-U variants, the file naming -- is byte-identical to the ext2026
% export.
%
% GROUP DEFINITIONS. Taken verbatim from Figure05_seismicity.m -- Figure 9 uses
% the same six subregions as Figure 5. This is not a guess: these definitions
% reproduce all 18 published group counts in
% 04-final-paper/MyPng/Figure9StressInversion_Final.png exactly.
%
% Three details matter and are easy to miss:
%   * Figure 5 pre-filters the catalogue with lat <= 45.969 & lon >= -130.03
%     before any region test.
%   * the East box starts at lon -130.0015, not -130.00
%   * Shallow East / Deep Northeast / Deep Southeast are predicates on depth and
%     longitude, not plain lat/lon/depth boxes
% Using variants/Figure10_SSnumber_for_6.m instead reproduces only West and ID.
%
% Output: stress_inversion/input/regroup[_withU]/<Group>_<Period>.dat
%
% Filenames keep Figure 9's own naming, including the space in
% "East_Deep North", so the downstream output files drop straight into the
% published plotting script.

clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));

periods     = {'Before', 'During', 'After'};
date_BF     = datenum(2015, 4, 24, 8, 0, 0);
date_DR     = datenum(2015, 5, 19);

% Group names exactly as Figure09_StressInversion_Final.m spells them
groupNames = {'West_North', 'West_South', ...
              'East_Shallow', 'East_Deep North', 'East_Deep South', ...
              'ID_'};

% Subdivision parameters, from Figure05_seismicity.m
lat_split      = 45.9443;   % West: split by latitude
depth_split    = 0.8;       % East: depth threshold (km)
east_lon_split = -129.992;  % East: split the deep events by longitude

% Region boxes, indexed by groupBox below
boxLat = {[45.930 45.950], [45.930 45.970], [45.921 45.929]};
boxLon = {[-130.029 -130.008], [-130.0015 -129.975], [-130.004 -129.975]};

groupBox = [1 1 2 2 2 3];   % West, West, East, East, East, ID
groupTest = { ...
    @(e) [e.lat] >= lat_split, ...
    @(e) [e.lat] <  lat_split, ...
    @(e) [e.depth] <  depth_split & [e.lon] <  -129.985 & [e.lat] < 45.955 & [e.lat] > 45.94, ...
    @(e) [e.depth] >= depth_split & [e.lon] <  east_lon_split & [e.lat] > 45.95, ...
    @(e) [e.depth] >= depth_split & [e.lon] >= east_lon_split, ...
    @(e) true(1, numel(e))};

catalogues = { ...
    'regroup', fullfile(root, 'Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat')};

outRoot = fullfile(root, 'stress_inversion', 'input');

% Two selection variants. The published inversion drops focal mechanisms whose
% fault type could not be classified (faultType 'U'); the _withU variant keeps
% them, so the effect of that choice can be seen directly.
variants = struct( ...
    'suffix', {'', '_withU'}, ...
    'dropU',  {true, false});

%% Export
for c = 1:size(catalogues, 1)
    tag  = catalogues{c, 1};
    file = catalogues{c, 2};

    fprintf('\n===== %s =====\n%s\n', tag, file);
    % The QC file stores Po_Clu1D / Po_Clu3D, not Po_Clu. double_numeric_fields
    % because part of the file holds numeric fields as int16 -- see
    % 01-scripts/double_numeric_fields.m.
    S = load(file, 'Po_Clu1D');
    event = double_numeric_fields(S.Po_Clu1D, false);
    clear S;
    fprintf('  %d events, %s to %s\n', numel(event), ...
        datestr(min([event.on]), 'yyyy-mm-dd'), ...
        datestr(max([event.on]), 'yyyy-mm-dd'));

    % Events with no mechanism at all must go before any [event.field] mask
    event(cellfun(@isempty, {event.mechqual})) = [];
    % avmech is what gets written; drop anything that lacks it
    event(cellfun(@(m) numel(m) < 3, {event.avmech})) = [];

    % A/B quality always; the fault-type filter depends on the variant
    event(~ismember([event.mechqual], ['A' 'B'])) = [];

    % Figure 5's pre-filter, applied before any region test
    event = event([event.lat] <= 45.969 & [event.lon] >= -130.03);
    eventAll = event;

  for v = 1:numel(variants)
    event = eventAll;
    if variants(v).dropU
        event(~ismember([event.faultType], ['N' 'R' 'S'])) = [];
    end
    fprintf('\n  variant "%s": %d mechanisms (drop U = %d)\n', ...
        variants(v).suffix, numel(event), variants(v).dropU);

    outDir = fullfile(outRoot, [tag variants(v).suffix]);
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    fprintf('  %-17s %8s %8s %8s\n', 'group', periods{:});

    for g = 1:length(groupNames)
        b = groupBox(g);
        inBox = [event.lat] >= boxLat{b}(1) & [event.lat] <= boxLat{b}(2) & ...
                [event.lon] >= boxLon{b}(1) & [event.lon] <= boxLon{b}(2);
        evBox = event(inBox);
        evGrp = evBox(groupTest{g}(evBox));

        on = [evGrp.on];
        n  = zeros(1, 3);

        for p = 1:length(periods)
            switch p
                case 1
                    inPeriod = on <  date_BF;
                case 2
                    inPeriod = on >= date_BF & on < date_DR;
                case 3
                    inPeriod = on >= date_DR;
            end

            sel  = find(inPeriod);
            n(p) = numel(sel);

            % [strike dip rake], one row per event
            mech = zeros(numel(sel), 3);
            for k = 1:numel(sel)
                mech(k, :) = reshape(evGrp(sel(k)).avmech, 1, 3);
            end

            project = sprintf('%s_%s', groupNames{g}, periods{p});
            datFile = fullfile(outDir, [project '.dat']);

            fid = fopen(datFile, 'w');
            fprintf(fid, '%% strike dip rake\n');
            fprintf(fid, '%10.5f %10.5f %10.5f\n', mech');
            fclose(fid);
        end

        fprintf('  %-17s %8d %8d %8d\n', groupNames{g}, n(1), n(2), n(3));
    end
  end
end

fprintf('\nWrote %d files under %s\n', ...
    2 * numel(variants) * numel(groupNames) * numel(periods), outRoot);
