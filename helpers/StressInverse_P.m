function StressInverse_P(inputFile, outputBase, verbose)
%STRESSINVERSE_P  Run the Vavrycuk stress inversion and save the plotting variables.
%
%   StressInverse_P(INPUTFILE, OUTPUTBASE) runs the joint iterative inversion
%   for stress and fault orientations (Vavrycuk 2014, GJI 199, 69-77) on a
%   strike/dip/rake .dat file and writes OUTPUTBASE.mat.
%
%   Why this exists. Figure09_StressInversion_Final.m reads
%
%       tau_optimum, strike, dip, rake,
%       principal_strike, principal_dip, principal_rake, shape_ratio
%
%   out of each <Group>_<Period>_Output_P.mat. The stock driver
%   Stressinverse/Programs_MATLAB/StressInverse.m computes all eight but saves
%   a different set --
%
%       save(output_file_mat,'sigma_1','sigma_2','sigma_3','shape_ratio', ...
%            'mechanisms','friction','principal_mechanisms');
%
%   -- so only shape_ratio overlaps. The published "_Output_P" files must have
%   come from a fork with an extended save line; the "_P" is presumably
%   "plot variables". This function is that fork, reduced to a callable form:
%
%     * takes the input and output paths as arguments instead of reading them
%       from Data/input_parameters.m, so it can be looped over many subsets
%     * still sources the numeric parameters from that file, so the repo stays
%       the single source of truth for them
%     * saves the eight variables Figure 9 needs, plus the error statistics
%     * does no plotting -- the stock driver's plotting section is dropped
%
%   Numeric parameters as of this writing (Stressinverse/Data/input_parameters.m):
%       N_noise_realizations = 100, N_iterations = 6, N_realizations = 10,
%       mean_deviation = 5, friction 0.40:0.05:1.00
%
%   Requires Stressinverse/Programs_MATLAB on the path.

if nargin < 3
    verbose = true;
end

SI_ROOT = fullfile(fm4root(), 'external', 'Stressinverse');
addpath(fullfile(SI_ROOT, 'Programs_MATLAB'));

%--------------------------------------------------------------------------
% numeric parameters, sourced from the package then overridden for paths
%--------------------------------------------------------------------------
run(fullfile(SI_ROOT, 'Data', 'input_parameters'));

input_file  = inputFile;      %#ok<NASGU>  overrides the West Bohemia default
output_file = outputBase;     %#ok<NASGU>

%--------------------------------------------------------------------------
% reading input data
%--------------------------------------------------------------------------
[strike_orig_1, dip_orig_1, rake_orig_1, strike_orig_2, dip_orig_2, rake_orig_2] = ...
    read_mechanisms(inputFile);

nMech = numel(strike_orig_1);
if verbose
    fprintf('  %-34s n = %5d ... ', ...
        [filesep, 'input'], nMech);
end
if nMech < 20
    warning('StressInverse_P:tooFew', ...
        'only %d mechanisms in %s; skipping', nMech, inputFile);
    return
end

%--------------------------------------------------------------------------
% inversion for stress
%--------------------------------------------------------------------------
[tau_optimum, shape_ratio, strike, dip, rake, instability, friction] = ...
    stress_inversion(strike_orig_1, dip_orig_1, rake_orig_1, ...
                     strike_orig_2, dip_orig_2, rake_orig_2, ...
                     friction_min, friction_max, friction_step, ...
                     N_iterations, N_realizations);

%--------------------------------------------------------------------------
% optimum principal stress axes
%--------------------------------------------------------------------------
[vector, diag_tensor] = eig(tau_optimum);

value = [diag_tensor(1,1); diag_tensor(2,2); diag_tensor(3,3)];
[~, j] = sort(value);

sigma_vector_1_optimum = vector(:, j(1));
sigma_vector_2_optimum = vector(:, j(2));
sigma_vector_3_optimum = vector(:, j(3));

[direction_sigma_1, direction_sigma_2, direction_sigma_3] = azimuth_plunge(tau_optimum);

[slip_deviation_1, slip_deviation_2] = slip_deviation(tau_optimum, strike, dip, rake);

%--------------------------------------------------------------------------
% principal focal mechanisms
%--------------------------------------------------------------------------
[principal_strike, principal_dip, principal_rake] = ...
    principal_mechanisms(sigma_vector_1_optimum, sigma_vector_3_optimum, friction);

%--------------------------------------------------------------------------
% noise realizations, for the confidence limits
%--------------------------------------------------------------------------
n_error_ = zeros(1, N_noise_realizations);
u_error_ = zeros(1, N_noise_realizations);
sigma_vector_1_statistics = zeros(3, N_noise_realizations);
sigma_vector_2_statistics = zeros(3, N_noise_realizations);
sigma_vector_3_statistics = zeros(3, N_noise_realizations);
shape_ratio_statistics    = zeros(1, N_noise_realizations);

for i = 1:N_noise_realizations
    [strike1, dip1, rake1, strike2, dip2, rake2, n_error, u_error] = ...
        noisy_mechanisms(mean_deviation, strike_orig_1, dip_orig_1, rake_orig_1);

    n_error_(i) = mean(n_error);
    u_error_(i) = mean(u_error);

    [sigma_vector_1, sigma_vector_2, sigma_vector_3, shape_ratio_noisy] = ...
        statistics_stress_inversion(strike1, dip1, rake1, strike2, dip2, rake2, ...
                                    friction, N_iterations, N_realizations);

    sigma_vector_1_statistics(:, i) = sigma_vector_1;
    sigma_vector_2_statistics(:, i) = sigma_vector_2;
    sigma_vector_3_statistics(:, i) = sigma_vector_3;
    shape_ratio_statistics(i)       = shape_ratio_noisy;
end

sigma_1_error_statistics = zeros(1, N_noise_realizations);
sigma_2_error_statistics = zeros(1, N_noise_realizations);
sigma_3_error_statistics = zeros(1, N_noise_realizations);
shape_ratio_error_statistics = zeros(1, N_noise_realizations);

for i = 1:N_noise_realizations
    sigma_1_error_statistics(i) = real(acos(abs(sigma_vector_1_statistics(:,i)' * sigma_vector_1_optimum)) * 180/pi);
    sigma_2_error_statistics(i) = real(acos(abs(sigma_vector_2_statistics(:,i)' * sigma_vector_2_optimum)) * 180/pi);
    sigma_3_error_statistics(i) = real(acos(abs(sigma_vector_3_statistics(:,i)' * sigma_vector_3_optimum)) * 180/pi);
    shape_ratio_error_statistics(i) = 100 * abs((shape_ratio - shape_ratio_statistics(i)) / shape_ratio);
end

max_sigma_1_error     = max(sigma_1_error_statistics);
max_sigma_2_error     = max(sigma_2_error_statistics);
max_sigma_3_error     = max(sigma_3_error_statistics);
max_shape_ratio_error = max(abs(shape_ratio_error_statistics));

mean_n_error = mean(n_error_);
mean_u_error = mean(u_error_);

%--------------------------------------------------------------------------
% saving
%--------------------------------------------------------------------------
sigma_1.azimuth = direction_sigma_1(1); sigma_1.plunge = direction_sigma_1(2);
sigma_2.azimuth = direction_sigma_2(1); sigma_2.plunge = direction_sigma_2(2);
sigma_3.azimuth = direction_sigma_3(1); sigma_3.plunge = direction_sigma_3(2);

mechanisms.strike = strike; mechanisms.dip = dip; mechanisms.rake = rake;
% NB: do not name this variable `principal_mechanisms`. MATLAB resolves
% identifiers at parse time, so assigning that name anywhere in the function
% would shadow the principal_mechanisms() function called above.
principal_mechs.strike = principal_strike;
principal_mechs.dip    = principal_dip;
principal_mechs.rake   = principal_rake;

n_mechanisms = nMech; %#ok<NASGU>

save([outputBase '.mat'], ...
    'tau_optimum', 'strike', 'dip', 'rake', ...
    'principal_strike', 'principal_dip', 'principal_rake', 'shape_ratio', ...
    'sigma_1', 'sigma_2', 'sigma_3', 'friction', 'instability', ...
    'mechanisms', 'principal_mechs', 'n_mechanisms', ...
    'slip_deviation_1', 'slip_deviation_2', ...
    'max_sigma_1_error', 'max_sigma_2_error', 'max_sigma_3_error', ...
    'max_shape_ratio_error', 'mean_n_error', 'mean_u_error');

if verbose
    fprintf('R = %.3f, friction = %.2f, sigma1 %3.0f/%2.0f, max err %4.1f deg\n', ...
        shape_ratio, friction, direction_sigma_1(1), direction_sigma_1(2), ...
        max_sigma_1_error);
end
end
