% A1_read_catalog_cut_waveforms  (authors' working name: A_readRT2026_Waves.m)
% A_readRT2026_Waves.m
% Builds Felix waveform struct from the 2026 RT catalog and phase file.
%
% Inputs:
%   02-data/A_All/hypoDD_nll_RT2026.pha      - P/S picks
%   02-data/A_All/Axial.MLDDRT2026.txt       - DD-relocated hypocenter catalog
%   data/external/Axial-AutoLocate/YYYY/MM/...mat - hourly waveform files
%
% Output:
%   02-data/A_All/A_wavelarge5_filtered_RT2026.mat (variable: Felix_Wa_filtered)
%   Waveforms: 100 Hz, 64 samples, centered on P pick (window: -0.32 to +0.32 s)
%   Filter applied before resampling: [3-20 Hz] Butterworth bandpass

clear; clc; tic;

%% Paths
addpath([fm4root '/external/Axial-AutoLocate/axial/']);
addpath([fm4root '/external/Axial-AutoLocate/general/']);
addpath([fm4root '/external/FM/01-scripts/matlab_ww/']);
parameter_script_realtimeVer1_MC_focal;   % defines p.dir.data, p.filt

phaseFile   = [fm4root '/external/FM4_7OBS/02-data/A_All/hypoDD_nll_RT2026.pha'];
catalogFile = [fm4root '/external/FM4_7OBS/02-data/A_All/Axial.MLDDRT2026.txt'];
outFile     = [fm4root '/external/FM4_7OBS/02-data/A_All/A_wavelarge5_filtered_RT2026.mat'];

%% --- Step 1: Parse phase file -> Felix struct with P/S picks ---
fprintf('Parsing phase file...\n');
stations_all = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1', ...
    '01A','02A','03A','04A','05A','06A','07A','08A','09A','10A','11A','12A','13A','14A','15A'};

fid = fopen(phaseFile, 'r');
if fid == -1, error('Cannot open phase file: %s', phaseFile); end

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
                % Early phase lines use 'OOOOAXAS2' (9-char prefix); pos 5:7 = 'AXA'.
                % Fall back to pos 7:9 to get the real 3-char station code.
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
fprintf('  Parsed %d events from phase file.\n', eventCount);

%% --- Step 2: Parse catalog for precise DD-relocated hypocenter positions ---
fprintf('Parsing catalog...\n');
% Skip header lines (anything not starting with a year digit)
fid = fopen(catalogFile, 'r');
nHeader = 0;
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    t = strtrim(line);
    if ~isempty(t) && t(1) >= '1' && t(1) <= '9'
        break;
    end
    nHeader = nHeader + 1;
end
fclose(fid);

% Format: YYYY MM DD HH MM SS.SSS lat lon depth ex ey ez mag ID VER BASE METH
fid = fopen(catalogFile, 'r');
C   = textscan(fid, '%d %d %d %d %d %f %f %f %f %f %f %f %f %d %*[^\n]', ...
    'HeaderLines', nHeader);
fclose(fid);

catOn    = datenum(double(C{1}), double(C{2}), double(C{3}), ...
                   double(C{4}), double(C{5}), C{6});
catLat   = C{7};
catLon   = C{8};
catDepth = C{9};
catID    = double(C{14});
fprintf('  Read %d catalog entries.\n', length(catID));

%% --- Step 3: Replace .pha header locations with DD catalog locations ---
fprintf('Merging catalog locations...\n');
FelixIDs        = double([Felix.ID]);
[found, catIdx] = ismember(FelixIDs, catID);
foundIdxF       = find(found);
for k = 1:length(foundIdxF)
    i = foundIdxF(k);
    j = catIdx(i);
    % Do NOT update Felix.on — DDt/DDSt picks are relative to the .pha origin
    % time, and both must stay consistent. Only spatial location comes from catalog.
    Felix(i).lat   = catLat(j);
    Felix(i).lon   = catLon(j);
    Felix(i).depth = catDepth(j);
end
fprintf('  Matched %d / %d events to catalog.\n', sum(found), eventCount);

%% --- Step 4: Filter by pick count ---
Felix([Felix.Pnum] < 5) = [];
Felix([Felix.Snum] < 5) = [];
fprintf('  Events after Pnum>=5 & Snum>=5 filter: %d\n', length(Felix));

%% --- Step 5: Cut waveforms (100 Hz, ±0.32s around P pick = 64 samples) ---
fprintf('Cutting waveforms...\n');
stations_obs  = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
stations_full = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
channels      = {'EHZ',  'EHZ',  'HHZ',  'EHZ',  'HHZ',  'EHZ',  'EHZ'};

tlim      = [-3 7];           % wide extraction window (s) around P pick
sr_orig   = 200;              % OBS sampling rate (Hz)
sr_new    = 100;              % target rate (Hz)
win       = [-0.32 0.32];     % final cut window (s)
n_win     = round((win(2) - win(1)) * sr_new);   % 64 samples
p_idx_new = round(-tlim(1) * sr_new) + 1;        % P pick index in resampled data (= 301)
idx_start = p_idx_new + round(win(1) * sr_new);  % 301 - 32 = 269
idx_end   = idx_start + n_win - 1;               % 269 + 63 = 331

nEvents      = length(Felix);
currentFile  = '';
trace1_cache = [];

for i = 1:nEvents
    if mod(i, 2000) == 0
        fprintf('  Event %d / %d  (%.0f%%)  elapsed %.1f min\n', ...
            i, nEvents, 100*i/nEvents, toc/60);
    end

    d        = Felix(i).on;
    fileData = fullfile(p.dir.data, datestr(d,'yyyy'), datestr(d,'mm'), ...
        [datestr(d,'yyyy-mm-dd-HH') '-00-00.mat']);

    % Cache hourly file to avoid repeated disk reads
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
        P_pick = Felix(i).(['DDt_' stations_obs{kz}]);
        if P_pick == 0, continue; end

        traceEvent = subset_trace(trace1_cache, ...
            d + (P_pick + tlim) / 86400, ...
            {stations_full{kz}}, {channels{kz}}, [], 0);

        if isempty(traceEvent) || isempty(traceEvent.data) ...
                || length(traceEvent.data) < round(abs(tlim(1)) * sr_orig)
            continue;
        end

        % 1. Bandpass filter at native 200 Hz
        datafilt = trace_filter(traceEvent.data, p.filt(1), traceEvent.sampleRate);
        datafilt  = datafilt - mean(datafilt);

        % 2. Resample 200 -> 100 Hz (resample applies anti-alias filter internally)
        data100 = resample(datafilt, 1, 2);

        % 3. Cut ±0.32 s window (64 samples)
        if length(data100) < idx_end, continue; end
        Felix(i).(['W_' stations_obs{kz}]) = data100(idx_start:idx_end);
    end
end

%% --- Step 6: Save ---
fprintf('Saving to %s ...\n', outFile);
Felix_Wa_filtered = Felix;
save(outFile, 'Felix_Wa_filtered', '-v7.3');
fprintf('Done.  Total time: %.1f min\n', toc/60);
