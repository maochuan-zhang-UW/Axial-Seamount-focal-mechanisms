% A2_cut_waveforms_SP_amplitudes  (authors' working name: A_build_RT2026.m)
% A_build_RT2026.m
% Single-pass script: parses picks + catalog, cuts P waveforms, computes
% S/P amplitudes, and saves everything in one output file.
%
% Inputs:
%   hypoDD_nll_RT2026.pha      - P/S picks (origin time + travel times)
%   Axial.MLDDRT2026.txt       - DD-relocated lat/lon/depth (NOT origin time)
%   Axial-AutoLocate/YYYY/MM/  - hourly waveform .mat files
%
% Output:
%   A_wavelarge5_filtered_SP_RT2026.mat  (variable: Felix_Wa_filtered)
%
% Per-event fields added:
%   W_STATION    : 64-sample Z waveform @ 100 Hz, window [-0.32,+0.32]s re P pick
%   NSP_STATION  : [noise_amp, S_amp, P_amp] — bandpass [3-20 Hz]
%                  noise_amp : RMS(max-min) of Z/N/E in [-0.7,-0.1]s re P
%                  P_amp     : max-min of Z in [-0.05,+0.25]s re P
%                  S_amp     : RMS(max-min) of N/E in [-0.1,+0.6]s re S pick
%   SP_STATION   : S_amp / P_amp

clear; clc; tic;

%% --- Paths and parameters ---
addpath([fm4root '/external/Axial-AutoLocate/axial/']);
addpath([fm4root '/external/Axial-AutoLocate/general/']);
addpath([fm4root '/external/FM/01-scripts/matlab_ww/']);
parameter_script_realtimeVer1_MC_focal;   % defines p.dir.data, p.filt

phaseFile   = [fm4root '/external/FM4_7OBS/02-data/A_All/hypoDD_nll_RT2026.pha'];
catalogFile = [fm4root '/external/FM4_7OBS/02-data/A_All/Axial.MLDDRT2026.txt'];
outFile     = [fm4root '/external/FM4_7OBS/02-data/A_All/A_wavelarge5_filtered_SP_RT2026.mat'];

stations_obs  = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
stations_full = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
channelsZ     = {'EHZ','EHZ','HHZ','EHZ','HHZ','EHZ','EHZ'};
channelsN     = {'EHN','EHN','HHN','EHN','HHN','EHN','EHN'};
channelsE     = {'EHE','EHE','HHE','EHE','HHE','EHE','EHE'};

% Waveform cut parameters
tlim      = [-3 7];        % extraction window (s) re P pick
sr_new    = 100;           % target sample rate (Hz)
win       = [-0.32 0.32];  % P waveform cut window (s)
n_win     = round((win(2) - win(1)) * sr_new);        % 64 samples
p_idx_new = round(-tlim(1) * sr_new) + 1;             % P index in resampled data (= 301)
idx_start = p_idx_new + round(win(1) * sr_new);       % 269
idx_end   = idx_start + n_win - 1;                    % 332

% S/P amplitude window parameters
noise_win_def = [-0.7, -0.1];
P_win_def     = [-0.05, 0.25];
S_win_def     = [-0.1,  0.6];

%% --- Step 1: Parse phase file ---
fprintf('Parsing phase file...\n');
stations_all = [stations_obs, ...
    {'01A','02A','03A','04A','05A','06A','07A','08A','09A','10A','11A','12A','13A','14A','15A'}];

fid = fopen(phaseFile, 'r');
if fid == -1, error('Cannot open: %s', phaseFile); end

Felix      = struct();
eventCount = 0;
line       = fgetl(fid);

while ischar(line)
    if startsWith(line, '#')
        eventCount = eventCount + 1;

        data = sscanf(line, '# %d %d %d %d %d %f %f %f %f %f %f %f %f %d');
        sc   = data(6);
        Felix(eventCount).ID    = data(14);
        Felix(eventCount).on    = datenum(data(1),data(2),data(3),data(4),data(5),floor(sc)) ...
                                  + (sc - floor(sc)) / 86400;
        Felix(eventCount).lat   = data(7);
        Felix(eventCount).lon   = data(8);
        Felix(eventCount).depth = data(9);

        for k = 1:length(stations_all)
            Felix(eventCount).(['DDt_'  stations_all{k}]) = 0;
            Felix(eventCount).(['DDSt_' stations_all{k}]) = 0;
        end

        nextLine = fgetl(fid);
        while ischar(nextLine) && ~startsWith(nextLine, '#')
            if length(nextLine) > 9
                phase       = nextLine(end);
                arrivalTime = str2num(nextLine(10:22)); %#ok<ST2NM>
                station     = nextLine(5:7);
                % Early lines: 'OOOOAXAS2' -> pos 5:7 = 'AXA'; fall back to 7:9.
                if ~ismember(station, stations_all) && length(nextLine) >= 9
                    station = nextLine(7:9);
                end
                if phase == 'P'
                    Felix(eventCount).(['DDt_'  station]) = arrivalTime;
                elseif phase == 'S'
                    Felix(eventCount).(['DDSt_' station]) = arrivalTime;
                end
            end
            nextLine = fgetl(fid);
        end

        Pcount = 0; Scount = 0;
        for k = 1:length(stations_all)
            if Felix(eventCount).(['DDt_'  stations_all{k}]) ~= 0, Pcount = Pcount + 1; end
            if Felix(eventCount).(['DDSt_' stations_all{k}]) ~= 0, Scount = Scount + 1; end
        end
        Felix(eventCount).Pnum = Pcount;
        Felix(eventCount).Snum = Scount;

        line = nextLine;
    else
        line = fgetl(fid);
    end
end
fclose(fid);
fprintf('  Parsed %d events.\n', eventCount);

%% --- Step 2: Merge DD catalog locations (lat/lon/depth only, NOT origin time) ---
fprintf('Parsing catalog...\n');
fid     = fopen(catalogFile, 'r');
nHeader = 0;
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    t = strtrim(line);
    if ~isempty(t) && t(1) >= '1' && t(1) <= '9', break; end
    nHeader = nHeader + 1;
end
fclose(fid);

fid = fopen(catalogFile, 'r');
C   = textscan(fid, '%d %d %d %d %d %f %f %f %f %f %f %f %f %d %*[^\n]', ...
    'HeaderLines', nHeader);
fclose(fid);

catLat = C{7};  catLon = C{8};  catDepth = C{9};  catID = double(C{14});
fprintf('  Read %d catalog entries.\n', length(catID));

FelixIDs        = double([Felix.ID]);
[found, catIdx] = ismember(FelixIDs, catID);
foundIdx = find(found);
for k = 1:length(foundIdx)
    i = foundIdx(k);  j = catIdx(i);
    Felix(i).lat   = catLat(j);
    Felix(i).lon   = catLon(j);
    Felix(i).depth = catDepth(j);
end
fprintf('  Matched %d / %d events to catalog.\n', sum(found), eventCount);

%% --- Step 3: Filter by pick count ---
Felix([Felix.Pnum] < 5) = [];
Felix([Felix.Snum] < 5) = [];
fprintf('  Events after Pnum>=5 & Snum>=5: %d\n', length(Felix));

%% --- Step 4: Remove unused 01A-15A fields ---
extra = {'01A','02A','03A','04A','05A','06A','07A','08A','09A','10A','11A','12A','13A','14A','15A'};
for k = 1:length(extra)
    if isfield(Felix, ['DDt_'  extra{k}]), Felix = rmfield(Felix, ['DDt_'  extra{k}]); end
    if isfield(Felix, ['DDSt_' extra{k}]), Felix = rmfield(Felix, ['DDSt_' extra{k}]); end
end

%% --- Step 5: Single-pass waveform extraction — W_*, NSP_*, SP_* ---
fprintf('Extracting waveforms and computing S/P amplitudes...\n');
nEvents      = length(Felix);
currentFile  = '';
trace1_cache = [];

for i = 1:nEvents
    if mod(i, 2000) == 0
        fprintf('  Event %d / %d  (%.0f%%)  %.1f min elapsed\n', ...
            i, nEvents, 100*i/nEvents, toc/60);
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
        P_t = Felix(i).(['DDt_'  stations_obs{kz}]);
        S_t = Felix(i).(['DDSt_' stations_obs{kz}]);
        if P_t == 0, continue; end

        timeWindow = d + (P_t + tlim) / 86400;

        % --- Z channel (needed for W_* and P amplitude) ---
        traceZ = subset_trace(trace1_cache, timeWindow, ...
            {stations_full{kz}}, {channelsZ{kz}}, [], 0);
        if isempty(traceZ) || length(traceZ.data) < round(abs(tlim(1)) * 200)
            continue;
        end

        dataZ = detrend(double(traceZ.data));
        dataZ = trace_filter(dataZ, p.filt(1), traceZ.sampleRate);
        dataZ = dataZ - mean(dataZ);

        % W_* : resample Z to 100 Hz and cut ±0.32 s around P pick
        data100 = resample(dataZ, sr_new, round(traceZ.sampleRate));
        if length(data100) >= idx_end
            Felix(i).(['W_' stations_obs{kz}]) = data100(idx_start:idx_end);
        end

        % --- S/P amplitudes (need N and E; skip if no S pick) ---
        if S_t == 0, continue; end
        S_pick = S_t - P_t;
        if S_pick <= 0
            Felix(i).(['NSP_' stations_obs{kz}]) = [1, 1, 1];
            Felix(i).(['SP_'  stations_obs{kz}]) = 0;
            continue;
        end

        traceN = subset_trace(trace1_cache, timeWindow, ...
            {stations_full{kz}}, {channelsN{kz}}, [], 0);
        traceE = subset_trace(trace1_cache, timeWindow, ...
            {stations_full{kz}}, {channelsE{kz}}, [], 0);

        if isempty(traceN) || isempty(traceE) || ...
                length(traceN.data) < 700 || length(traceE.data) < 700
            Felix(i).(['NSP_' stations_obs{kz}]) = [1, 1, 1];
            Felix(i).(['SP_'  stations_obs{kz}]) = 0;
            continue;
        end

        dataN = trace_filter(traceN.data, p.filt(1), traceN.sampleRate);
        dataN = dataN - mean(dataN);
        dataE = trace_filter(traceE.data, p.filt(1), traceE.sampleRate);
        dataE = dataE - mean(dataE);

        n_tr  = length(dataZ);
        t_ev  = linspace(tlim(1), tlim(2), n_tr)';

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
            Felix(i).(['NSP_' stations_obs{kz}]) = [1, 1, 1];
            Felix(i).(['SP_'  stations_obs{kz}]) = 0;
            continue;
        end

        noise_amp = sqrt(( (max(dataZ(noise_idx)) - min(dataZ(noise_idx)))^2 + ...
                           (max(dataN(noise_idx)) - min(dataN(noise_idx)))^2 + ...
                           (max(dataE(noise_idx)) - min(dataE(noise_idx)))^2 ) / 3);
        P_amp     = max(dataZ(P_idx)) - min(dataZ(P_idx));
        S_amp     = sqrt(( (max(dataN(S_idx)) - min(dataN(S_idx)))^2 + ...
                           (max(dataE(S_idx)) - min(dataE(S_idx)))^2 ) / 2);

        Felix(i).(['NSP_' stations_obs{kz}]) = [noise_amp, S_amp, P_amp];
        if P_amp > 0
            Felix(i).(['SP_' stations_obs{kz}]) = S_amp / P_amp;
        else
            Felix(i).(['SP_' stations_obs{kz}]) = 0;
        end
    end
end

%% --- Step 6: Save ---
fprintf('Saving to %s ...\n', outFile);
Felix_Wa_filtered = Felix;
save(outFile, 'Felix_Wa_filtered', '-v7.3');
fprintf('Done.  Total time: %.1f min\n', toc/60);
