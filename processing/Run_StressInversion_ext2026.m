%% Step 2 of the Figure 9 rebuild -- run the 36 stress inversions
%
% Reads the .dat files written by Export_StressInput_ext2026.m and writes one
% <Group>_<Period>_Output_P.mat per subset, in the variable set that
% Figure09_StressInversion_Final.m expects. See 01-scripts/StressInverse_P.m
% for why the stock StressInverse.m cannot be used unmodified.
%
% Two catalogues, six groups, three periods:
%
%   base2021   the published catalogue, the baseline for comparison
%   ext2026    the merged 2015-2026 catalogue
%
% Input:  stress_inversion/input/<catalogue>/<project>.dat
% Output: stress_inversion/output/<catalogue>/<project>_Output_P.mat
%
% A run summary is written alongside as summary_<catalogue>.csv.

clearvars -except tags; close all;

root = [fm4root ''];
addpath(fullfile(root, '01-scripts'));

periods    = {'Before', 'During', 'After'};
groupNames = {'West_North', 'West_South', ...
              'East_Shallow', 'East_Deep North', 'East_Deep South', ...
              'ID_'};
% Set `tags` before running to do a subset, e.g. tags = {'ext2026_withU'};
if ~exist('tags', 'var')
    tags = {'regroup'};   % the inputs archived on Zenodo (stress_inversion/input/regroup)
end

inRoot  = fullfile(root, 'stress_inversion', 'input');
outRoot = fullfile(root, 'stress_inversion', 'output');

for c = 1:numel(tags)
    tag    = tags{c};
    inDir  = fullfile(inRoot,  tag);
    outDir = fullfile(outRoot, tag);
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    fprintf('\n===== %s =====\n', tag);

    rows = {};
    for g = 1:numel(groupNames)
        for p = 1:numel(periods)
            project = sprintf('%s_%s', groupNames{g}, periods{p});
            datFile = fullfile(inDir,  [project '.dat']);
            outBase = fullfile(outDir, [project '_Output_P']);

            fprintf('  %-26s ', project);
            t0 = tic;
            try
                StressInverse_P(datFile, outBase, false);
            catch ME
                fprintf('FAILED: %s\n', ME.message);
                rows(end+1, :) = {project, NaN, NaN, NaN, NaN, NaN, 'failed'}; %#ok<SAGROW>
                continue
            end

            if exist([outBase '.mat'], 'file')
                D = load([outBase '.mat'], 'shape_ratio', 'friction', ...
                    'n_mechanisms', 'sigma_1', 'max_shape_ratio_error');
                fprintf(['n = %5d  R = %.3f  friction = %.2f  ' ...
                    'sigma1 %3.0f/%2.0f  (%.1f s)\n'], ...
                    D.n_mechanisms, D.shape_ratio, D.friction, ...
                    D.sigma_1.azimuth, D.sigma_1.plunge, toc(t0));
                rows(end+1, :) = {project, D.n_mechanisms, D.shape_ratio, ...
                    D.friction, D.sigma_1.azimuth, D.sigma_1.plunge, 'ok'}; %#ok<SAGROW>
            else
                fprintf('skipped (too few mechanisms)\n');
                rows(end+1, :) = {project, NaN, NaN, NaN, NaN, NaN, 'skipped'}; %#ok<SAGROW>
            end
        end
    end

    T = cell2table(rows, 'VariableNames', ...
        {'project', 'n', 'shape_ratio', 'friction', ...
         'sigma1_azimuth', 'sigma1_plunge', 'status'});
    writetable(T, fullfile(outDir, ['summary_' tag '.csv']));
    fprintf('  wrote %s\n', fullfile(outDir, ['summary_' tag '.csv']));
end

fprintf('\nDone.\n');
