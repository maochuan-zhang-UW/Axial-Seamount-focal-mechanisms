clear; clc; close all;

load([fm4root '/02-data/Event_1024600_AXEC2.mat']);  % <- your saved file

fs = saveData.fs;

t = saveData.tWindow(1):1/fs:saveData.tWindow(2);
t = t(1:length(saveData.waveforms{1}));  % match waveform length

channelsOrdername = {'AXEC2 HHZ','AXEC2 HHN','AXEC2 HHE'};   % enforce order
channelsOrder = {'HHZ','HHN','HHE'};   % enforce order
yOffsets = [0 2 4];                    % vertical positions

% Window definitions relative to picks
noiseRel = [-0.7 -0.1];   % relative to P pick
PwinRel  = [-0.05 0.25];
SwinRel  = [-0.1 0.6];

figure; set(gcf,'Position',[ 520   300   769   398])

hold on;

for i = 1:3
    chName = channelsOrder{i};
    chIdx = find(strcmpi(saveData.channels, chName));
    if isempty(chIdx), continue; end
    
    % Normalize waveform
    wf = saveData.waveforms{chIdx};
    wf = bandpass(wf, [3 20], fs);
    wf = wf ./ max(abs(wf));
                                
    % Plot waveform (thick black)
    plot(t, wf + yOffsets(i), 'k', 'LineWidth', 2);
    
    % -------------------
    % Noise window (all channels)
    for ip = 1:length(saveData.pick1.PStation)
        if strcmpi(saveData.pick1.PStation{ip}, saveData.station)
            Ptime = saveData.pick1.PTime1(ip);
            xFill = Ptime + noiseRel;
            yFill = [yOffsets(i)-0.3 yOffsets(i)-0.3 yOffsets(i)+0.3 yOffsets(i)+0.3];
            fill([xFill(1) xFill(2) xFill(2) xFill(1)], yFill, [0 0 1], 'FaceAlpha', 0, 'EdgeColor', [0 0 1], 'LineStyle', '--', 'LineWidth', 1.5); % Blue dashed box for Noise
            
            % Label Noise window
            text(mean(xFill), yOffsets(i)+0.45, 'Noise', 'Color', 'k', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
    end
    
    % -------------------
    % P-wave window only for HHZ
    if strcmp(chName,'HHZ')
        for ip = 1:length(saveData.pick1.PStation)
            if strcmpi(saveData.pick1.PStation{ip}, saveData.station)
                Ptime = saveData.pick1.PTime1(ip);
                xline(Ptime, 'k--', 'P', 'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'right', 'LineWidth', 2);
                
                xFill = Ptime + PwinRel;
                yFill = [yOffsets(i)-0.3 yOffsets(i)-0.3 yOffsets(i)+0.3 yOffsets(i)+0.3];
                fill([xFill(1) xFill(2) xFill(2) xFill(1)], yFill, [1 0 0], 'FaceAlpha', 0, 'EdgeColor', [1 0 0], 'LineStyle', '--', 'LineWidth', 1.5); % Red dashed box for P-wave
                
                % Label P-wave window
                text(mean(xFill)+0.05, yOffsets(i)+0.90, 'P-wave', 'Color', 'k', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
            end
        end
    end
    
    % -------------------
    % S-wave window only for HHN and HHE
    if strcmp(chName,'HHN') || strcmp(chName,'HHE')
        for is = 1:length(saveData.pick1.SStation)
            if strcmpi(saveData.pick1.SStation{is}, saveData.station)
                Stime = saveData.pick1.STime1(is);
                xline(Stime, 'g--', 'S', 'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'right', 'LineWidth', 2);
                
                xFill = Stime + SwinRel;
                yFill = [yOffsets(i)-0.3 yOffsets(i)-0.3 yOffsets(i)+0.3 yOffsets(i)+0.3];
                fill([xFill(1) xFill(2) xFill(2) xFill(1)], yFill, [0 1 0], 'FaceAlpha', 0, 'EdgeColor', [0 1 0], 'LineStyle', '--', 'LineWidth', 1.5); % Green dashed box for S-wave
                
                % Label S-wave window
                text(mean(xFill)+0.1, yOffsets(i)+0.70, 'S-wave', 'Color', 'k', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
            end
        end
    end
end

xlim([0 3]);
yticks(yOffsets);
yticklabels(channelsOrdername);
xlabel('Time (s)');
set(gca, 'fontsize', 12)
box on;    % turn on full box frame