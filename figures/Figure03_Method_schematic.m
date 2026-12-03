%% Script to reproduce the plot from saved data
clear; close all;

% Load the saved data
load([fm4root '/02-data/plot_data_CC1_Figure02.mat']); % Adjust the filename based on fields{kz}
figure; 
set(gcf, 'position', [500, 300, 1020,600]);

% Subplot (2,2,[1,3]) - waveform spanning positions 1 and 3
ax_c = subplot(2,2,[2,4]);

% Ensure kz is defined (e.g., set a default value if not defined)
if ~exist('kz', 'var')
    kz = 1; % Default value; adjust as needed
end

% Verify that fields{kz} exists and is a string
if ~iscell(fields) || kz > length(fields) || ~ischar(fields{kz})
    error('fields{kz} is not a valid string. Check the definition of fields and kz.');
end

for ip = 1:length(SVD_plot(:,1))
    % Find the columns where SVD_result(indices, 1) is the same as resultsMatrix(:, 3)
    matching_columns = find(ismember(resultsMatrix(:, 3), SVD_plot(ip, 1)));
    plot_column = resultsMatrix(matching_columns, :);
    % Remove those with lagtime larger than 0.04 or CC below threshold
    index = abs(plot_column(:,10)) <= CC_threshold | abs(plot_column(:,11)) >= TL_threshold;
    plot_column(index, :) = [];
    ccpair = length(plot_column(:,1));
    
    % Find the index1 in Felix structure that have the same ID of SVD_plot(ip, 1)
    index1 = find([Felix.ID] == SVD_plot(ip, 1));
    a = normalize(Felix(index1).(['W_', fields{kz}]), "range", [-1 1]);
    % Plot the reference waveform
    plot(x, a, 'k', 'LineWidth', 2); % 'k' for black color
    hold on;
    plot(x((abs(window(1))-0.1)/dt : abs(window(1))/dt+0.4/dt), ...
         a((abs(window(1))-0.1)/dt : abs(window(1))/dt+0.4/dt), 'k', 'LineWidth', 3);
    hold on;
  
    text(x(1), 0.7, [num2str(Felix(index1).ID) ' | Sta: AX' fields{kz}]);
    hold on;
    n = 1;
    [B, I] = sort(abs(plot_column(:,10)), 'descend');
    plot_column = plot_column(I, :);
    for j = 1:min(25, length(plot_column(:,1)))
        % Find the following waveforms
        index2 = find([Felix.ID] == plot_column(j, 4));
        if isempty(index2)
            continue;
        end
        b = normalize(Felix(index2).(['W_', fields{kz}]), "range", [-1 1]);
        if isempty(b)
            continue;
        end
        % Find the lagtime
        lagtime = -plot_column(j, 11);
        % Determine the color
        if plot_column(j, 10) > 0
            colorI = 'k';
        else
            colorI = 'g';
            b = -b;
        end
        % Plot the waveform with vertical offset and time shift
        x2 = x + lagtime;
        plot(x2, b - n, 'k');
        hold on;
        plot(x2((abs(window(1))-0.1)/dt : abs(window(1))/dt+0.2/dt), ...
             b((abs(window(1))-0.1)/dt : abs(window(1))/dt+0.2/dt) - n, 'b', 'LineWidth', 3);
        hold on;
        plot(x2((abs(window(1))-0.1)/dt : abs(window(1))/dt+0.4/dt), ...
             b((abs(window(1))-0.1)/dt : abs(window(1))/dt+0.4/dt) - n, 'r', 'LineWidth', 1);
        hold on;
        
        % Compute the lagtime adjustment once for clarity
        lagtime_adjusted = lagtime + (Felix(index2).(['DDSt_', fields{kz}]) - Felix(index2).(['DDt_', fields{kz}]));
        
        % Plot vertical lines at the time of maximum cross-correlation
        plot([lagtime, lagtime], [-n - 0.5, -n + 0.5], colorI, 'LineWidth', 2);
        plot([lagtime_adjusted, lagtime_adjusted], [-n - 0.5, -n + 0.5], 'g', 'LineWidth', 2);
        
        % Add a text label with the ID and cross-correlation values
        text(x(1), 0 - n * 1-0.25, [num2str(plot_column(j, 4)) ' | ' num2str(plot_column(j, 10), 2)], 'color', colorI);
        
        clear b;
        n = n + 1;
    end
    
    xlabel('Time (s)');
    ylim([-n , 2.3]);
    xlim([-0.25, 0.8]);
    hold on;
    text(-0.24,1.7, '(c)', 'FontSize', 12, 'FontWeight', 'bold');
    h_gca = gca;
    h_gca.YTickLabel = [];
    hold off;
end
set(gca, 'fontsize', 12);
%% Reproduce CC plot from saved data
load([fm4root '/02-data/plot_data_cc_fig02.mat']);

% Subplot (2,2,2): Waveforms
ax_a = subplot(2,2,1);
pos_a = get(ax_a, 'Position'); % [left, bottom, width, height]
pos_a(1) = pos_a(1) + 0.05; % Move right (reduce gap to subplot c)
set(ax_a, 'Position', pos_a);
h1 = plot(x, normalize(waveform1), 'k-', 'LineWidth', 4); hold on;
h2 = plot(x - shift2, normalize(waveform2), '-.b', 'LineWidth', 2); hold on;
h3 = plot(x - shift3, normalize(waveform3), '-.r', 'LineWidth', 2); hold on;
h4 = plot([0, 0], [1, -1], 'k-', 'LineWidth', 4); hold on;
h5 = plot([0.02, 0.02], [1, -1], 'r-.', 'LineWidth', 2); hold on;
h7 = plot([0.01, 0.01], [1, -1], 'b-.', 'LineWidth', 2); hold on;
h6 = plot([0.0, 0.02], [-0.8, -0.8], 'k', 'LineWidth', 2); hold on;

h = legend([h1, h2, h3], {'Eq 1 (+ ve polarity)', 'Eq 2 (- ve polarity)', 'Eq 3 (+ ve polarity)'}, 'Location', 'best');
h.FontSize = 12;
xlabel('Time (s)', 'fontsize', 12);
ylabel('Amplitude', 'fontsize', 12);
xlim([-0.2, 0.2]);
text(-0.195, 3.5, '(a)', 'FontSize', 12, 'FontWeight', 'bold');
text(-0.03, -1.5, 'Pick Timelag', 'fontsize', 12);
grid on;
set(gca, 'fontsize', 12);

% Subplot (2,2,4): Cross-correlation
ax_b = subplot(2,2,3);
pos_b = get(ax_b, 'Position');
pos_b(1) = pos_b(1) + 0.05; % Move right (reduce gap to subplot c)
pos_b(4) = pos_b(4) + 0.05; % Slightly increase height

set(ax_b, 'Position', pos_b);
yyaxis left
n1 = plot(lag1*dt, R1, 'LineStyle', '-', 'Color', 'b', 'LineWidth', 3); hold on;
xlim([-0.2, 0.2]);
ylim([-1, 0]);
xlabel('Time (s)', 'fontsize', 12);
ylabel('Negative CCC','Color','k', 'fontsize', 12);
grid on;
set(gca, 'Ydir', 'reverse');
set(gca, 'fontsize', 12);
ax = gca;
ax.YColor = 'k';
n2 = plot(lag1*dt, -R1, 'LineStyle', ':', 'Color', 'r', 'LineWidth', 3); hold on;
n3 = plot([lag1(ind_t2)*dt-0.06, lag1(ind_t)*dt+0.01], [-max(R1), -max(R1)], 'k-', 'LineWidth', 2); hold on;
text(lag1(ind_t)*dt-0.16, -max(R1), 'Secondary Peak: 0.64', 'fontsize', 12);
n4 = plot([lag1(ind_t2)*dt-0.06, lag1(ind_t2)*dt+0.01], [min(R1), min(R1)], 'k-', 'LineWidth', 2); hold on;
text(lag1(ind_t2)*dt-0.08, min(R1)-0.07, 'Peak: -0.88', 'fontsize', 12);
text(lag1(ind_t2)*dt-0.15, -(abs(min(R1))+abs(-max(R1)))/2, 'Polarity Weight: 0.24', 'fontsize', 12);
n5 = plot([-0.05, -0.05], [min(R1), -max(R1)], 'k-', 'LineWidth', 2); hold on;
n6 = plot([-0.2, 0.2], [-0.7, -0.7], 'LineStyle', '-.', 'Color', [0 1 0], 'LineWidth', 1.5); hold on;
text(0.11, -0.66, 'CC threshold', 'fontsize', 12);
text(-0.195, -0.93, '(b)', 'FontSize', 12, 'FontWeight', 'bold');

n = legend([n1, n2], {'Negative CCC', 'Positive CCC'}, 'FontSize', 12);

yyaxis right
ylabel('Positive CCC','Color','k');
ax = gca;
ax.YColor = 'k';