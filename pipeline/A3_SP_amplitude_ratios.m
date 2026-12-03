% A3_SP_amplitude_ratios  (authors' working name: A_SP_Cal_RT2026.m)
% A_SP_Cal_RT2026.m
% Adds NSP and SP ratio fields to Felix from A_wavelarge5_filtered_RT2026.mat,
% removes unused 01A-15A pick fields, and saves the result.
%
% NSP_STATION = [noise_amp, S_amp, P_amp]
%   noise_amp : RMS of (max-min) across Z/N/E in noise window [-0.7,-0.1]s re P
%   P_amp     : max-min of Z channel in P window [-0.05, 0.25]s re P
%   S_amp     : RMS of (max-min) across N/E in S window [-0.1, 0.6]s re S pick
% SP_STATION  = S_amp / P_amp

clear; clc; tic;

%% Paths
addpath([fm4root '/external/Axial-AutoLocate/axial/']);
addpath([fm4root '/external/Axial-AutoLocate/general/']);
addpath([fm4root '/external/FM/01-scripts/matlab_ww/']);
parameter_script_realtimeVer1_MC_focal;   % defines p.dir.data, p.filt

inFile  = [fm4root '/external/FM4_7OBS/02-data/A_All/A_wavelarge5_filtered_RT2026.mat'];
outFile = [fm4root '/external/FM4_7OBS/02-data/A_All/A_wavelarge5_filtered_SP_RT2026.mat'];

%% Load
fprintf('Loading %s ...\n', inFile);
load(inFile);             % loads Felix_Wa_filtered
Felix = Felix_Wa_filtered;
clear Felix_Wa_filtered;
fprintf('  %d events loaded.\n', length(Felix));

%% Configuration
fields        = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
stations_full = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
channelsZ     = {'EHZ','EHZ','HHZ','EHZ','HHZ','EHZ','EHZ'};
channelsN     = {'EHN','EHN','HHN','EHN','HHN','EHN','EHN'};
channelsE     = {'EHE','EHE','HHE','EHE','HHE','EHE','EHE'};

sttime = -3; edtime = 7;             % extraction window (s) around P pick
noise_win_def = [-0.7, -0.1];        % noise window (s) re P pick
P_win_def     = [-0.05, 0.25];       % P amplitude window (s) re P pick
S_win_def     = [-0.1, 0.6];         % S amplitude window (s) re S pick

%% Initialize output fields
for i = 1:length(Felix)
    for kz = 1:7
        Felix(i).(['NSP_' fields{kz}]) = [0, 0, 0];
        Felix(i).(['SP_'  fields{kz}]) = 0;
    end
end

%% Compute S/P amplitudes
fprintf('Computing S/P amplitudes...\n');
nEvents     = length(Felix);
currentFile = '';
trace1_cache = [];

for i = 1:nEvents
    if mod(i, 2000) == 0
        fprintf('  Event %d / %d  (%.1f min)\n', i, nEvents, toc/60);
    end

    d        = Felix(i).on;
    fileData = fullfile(p.dir.data, datestr(d,'yyyy'), datestr(d,'mm'), ...
        [datestr(d,'yyyy-mm-dd-HH') '-00-00.mat']);

    if ~strcmp(fileData, currentFile)
        if exist(fileData, 'file')
            tmp          = load(fileData);
            trace1_cache = tmp.trace;
            clear tmp;
        else
            trace1_cache = [];
        end
        currentFile = fileData;
    end
    if isempty(trace1_cache), continue; end

    for kz = 1:7
        P_t = Felix(i).(['DDt_'  fields{kz}]);
        S_t = Felix(i).(['DDSt_' fields{kz}]);
        if P_t == 0 || S_t == 0, continue; end

        S_pick = S_t - P_t;   % S arrival relative to P (seconds)
        if S_pick <= 0
            Felix(i).(['NSP_' fields{kz}]) = [1, 1, 1];
            continue;
        end

        % Extract [-3,7]s window around P pick for all three components
        timeWindow = d + (P_t + [sttime, edtime]) / 86400;
        traceZ = subset_trace(trace1_cache, timeWindow, {stations_full{kz}}, {channelsZ{kz}}, [], 0);
        traceN = subset_trace(trace1_cache, timeWindow, {stations_full{kz}}, {channelsN{kz}}, [], 0);
        traceE = subset_trace(trace1_cache, timeWindow, {stations_full{kz}}, {channelsE{kz}}, [], 0);

        if isempty(traceZ) || isempty(traceN) || isempty(traceE) || ...
                length(traceZ.data) < 700 || length(traceN.data) < 700 || length(traceE.data) < 700
            Felix(i).(['NSP_' fields{kz}]) = [1, 1, 1];
            continue;
        end

        % Bandpass filter [3-20 Hz], demean
        dataZ = trace_filter(traceZ.data, p.filt(1), traceZ.sampleRate);
        dataZ = dataZ - mean(dataZ);
        dataN = trace_filter(traceN.data, p.filt(1), traceN.sampleRate);
        dataN = dataN - mean(dataN);
        dataE = trace_filter(traceE.data, p.filt(1), traceE.sampleRate);
        dataE = dataE - mean(dataE);

        % Time vector matched to actual trace length
        n_tr  = length(dataZ);
        t_ev  = linspace(sttime, edtime, n_tr)';

        % Amplitude windows — adjust if S-P < 0.35 s to avoid overlap
        noise_win = noise_win_def;
        P_win     = P_win_def;
        S_win     = S_win_def;
        if S_pick < 0.35
            shift = (0.35 - S_pick) / 2;
            P_win = P_win - shift;
            S_win = S_win + shift;
        end

        noise_idx = t_ev >= noise_win(1) & t_ev <= noise_win(2);
        P_idx     = t_ev >= P_win(1)     & t_ev <= P_win(2);
        S_idx     = t_ev >= (S_pick + S_win(1)) & t_ev <= (S_pick + S_win(2));

        if sum(noise_idx) < 2 || sum(P_idx) < 2 || sum(S_idx) < 2
            Felix(i).(['NSP_' fields{kz}]) = [1, 1, 1];
            continue;
        end

        % Amplitudes (max - min per window/channel)
        noise_amp = sqrt(( (max(dataZ(noise_idx)) - min(dataZ(noise_idx)))^2 + ...
                           (max(dataN(noise_idx)) - min(dataN(noise_idx)))^2 + ...
                           (max(dataE(noise_idx)) - min(dataE(noise_idx)))^2 ) / 3);
        P_amp     = max(dataZ(P_idx)) - min(dataZ(P_idx));
        S_amp     = sqrt(( (max(dataN(S_idx)) - min(dataN(S_idx)))^2 + ...
                           (max(dataE(S_idx)) - min(dataE(S_idx)))^2 ) / 2);

        Felix(i).(['NSP_' fields{kz}]) = [noise_amp, S_amp, P_amp];
        if P_amp > 0
            Felix(i).(['SP_' fields{kz}]) = S_amp / P_amp;
        end
    end
end

%% Remove unused 01A-15A fields
fprintf('Removing unused station fields...\n');
extra = {'01A','02A','03A','04A','05A','06A','07A','08A','09A','10A','11A','12A','13A','14A','15A'};
for k = 1:length(extra)
    fn_p = ['DDt_'  extra{k}];
    fn_s = ['DDSt_' extra{k}];
    if isfield(Felix, fn_p), Felix = rmfield(Felix, fn_p); end
    if isfield(Felix, fn_s), Felix = rmfield(Felix, fn_s); end
end

%% Save
fprintf('Saving to %s ...\n', outFile);
Felix_Wa_filtered = Felix;
save(outFile, 'Felix_Wa_filtered', '-v7.3');
fprintf('Done.  Total time: %.1f min\n', toc/60);
