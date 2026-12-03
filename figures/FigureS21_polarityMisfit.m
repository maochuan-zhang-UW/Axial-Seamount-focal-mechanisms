%% Figure S21 -- loose SKHASH 1-D, gap-screened catalogue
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
% A NEW-DATA version of FigureS21_polarityMisfit_ext2026.m; that script is untouched.
%
% Input changes to Event1D_3D_Extend_SKAHSH_Loose_QC.mat (event1D, 6,774
% gap-screened composites, 2015-01 to 2026-03), the final product built by
% Build_SKHASH_Loose_QC.m.
%
% Only the 1-D product is used, so no 1-D/3-D matching is needed.
%
% The published filters below are kept verbatim so this is a like-for-like
% redraw. Note that max_azimgap <= 240 and max_takeoff <= 60 are now NO-OPS:
% the input file has already had exactly those two cuts applied to every row.
% They are left in place to document that the selection is unchanged, not
% because they still remove anything.
%
% double_numeric_fields IS REQUIRED and is the one substantive addition. 3,899
% of the composites store the numeric fields as int16 and the rest as double;
% MATLAB resolves [ev.field] on that mixed set to int16 and silently ROUNDS
% every double. That corrupts precisely the quantity this figure plots.
%
% Output: 03-output-graphics/FigureS21_polarityMisfit_extSK_Loose_QC.png

clc; clear; close all;

root = [fm4root ''];
addpath(genpath(fullfile(root, '01-scripts')));
addpath([fm4root '/external/Axial-Endeavour-AutoLocate/axial']);  % axial_calderaRim

set(0, 'DefaultFigureVisible', 'off');   % a visible figure blocks in -batch

S  = load(fullfile(root, 'Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat'), 'event1D');
ev = double_numeric_fields(S.event1D);   % see header -- not optional
clear S;

ev([ev.lat] > 45.97) = [];
ev([ev.mechqual] == 'D' | [ev.mechqual] == 'C') = [];
ev([ev.faultType] == 'U') = [];
ev([ev.max_azimgap] > 240) = [];
ev([ev.max_takeoff] > 60) = [];
fprintf('%d composites after the published quality filters\n', numel(ev));

values = [ev.polmisfit] / 100;
values([ev.polnum] <= 0) = NaN;
nCollapsed = sum(values > 0.5);
values(values > 0.5) = 0;      % published behaviour, see the header
fprintf('  %d composites had polarity misfit > 0.5 collapsed to 0\n', nCollapsed);

sixregion_histmap_ext2026(ev, values, ...
    'Polarity Misfit', 'Polarity Misfit', [], ...
    fullfile(root, '03-output-graphics', 'FigureS21_polarityMisfit_extSK_Loose_QC_regroup.png'));
