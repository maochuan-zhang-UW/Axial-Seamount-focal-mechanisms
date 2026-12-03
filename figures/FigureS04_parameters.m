clc;clear;close all;
% Define the data for West Wall (First Figure)
a_west1 = [0.01, 0.10, 1.00, 10.00, 30.00]; % x-axis values
group_numbers_west1 = [4030, 4158, 4125, 4081, 4011]; % West Wall group numbers
sp_ratio_means_west1 = [0.08, 0.10, 0.13, 0.13, 0.13]; % West Wall S/P SD means
mean_loc_rms_west1 = [0.15, 0.08, 0.05, 0.05, 0.04]; % Loc SD Mean values
mean_loc_rms_west1_avg = mean(mean_loc_rms_west1); % Average for title

% Define the data for East Wall (Second Figure)
a_east1 = [0.01, 0.10, 1.00, 10.00, 30.00]; % x-axis values
group_numbers_east1 = [1868, 3226, 3128, 2997, 2813]; % East Wall group numbers
sp_ratio_means_east1 = [0.09, 0.13, 0.15, 0.16, 0.15]; % East Wall S/P SD means
mean_loc_rms_east1 = [0.15, 0.16, 0.13, 0.12, 0.10]; % Loc SD Mean values
mean_loc_rms_east1_avg = mean(mean_loc_rms_east1); % Average for title

% Define the data for Additional West Wall (Third Figure)
a_west2 = [0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]; % x-axis values
group_numbers_west2 = [4158, 4165, 4136, 4139, 4150, 4134, 4131, 4131, 4132, 4125]; % Additional West Wall group numbers
sp_ratio_means_west2 = [0.10, 0.11, 0.11, 0.11, 0.12, 0.12, 0.12, 0.12, 0.13, 0.13]; % Additional West Wall S/P SD means
mean_loc_rms_west2 = [0.07, 0.06, 0.06, 0.06, 0.06, 0.05, 0.05, 0.05, 0.05, 0.05]; % Loc SD Mean values
mean_loc_rms_west2_avg = mean(mean_loc_rms_west2); % Average for title

% Define the data for Additional East Wall (New Figure)
a_east2 = [0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]; % x-axis values
group_numbers_east2 = [3226, 3204, 3206, 3191, 3196, 3155, 3150, 3155, 3133, 3128]; % Additional East Wall group numbers
sp_ratio_means_east2 = [0.13, 0.14, 0.14, 0.15, 0.15, 0.15, 0.15, 0.15, 0.15, 0.15]; % Additional East Wall S/P SD means
mean_loc_rms_east2 = [0.16, 0.14, 0.14, 0.13, 0.13, 0.13, 0.13, 0.13, 0.13, 0.13]; % Loc SD Mean values
mean_loc_rms_east2_avg = mean(mean_loc_rms_east2); % Average for title

% Create a new figure with four subplots
figure;set(gcf,"Position",[ 100   342   881   658])

% Subplot 1: West Wall (First Figure)
subplot(2, 2, 1); % 2 rows, 2 columns, 1st plot
yyaxis left;

plot(a_west1, group_numbers_west1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'b', 'DisplayName', 'Group Number');
ylim([4000 4180]);
ylabel('Earthquakes Grouped');
set(gca, 'YColor', 'k'); % Set left y-axis color to blue

yyaxis right;
plot(a_west1, sp_ratio_means_west1, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'r', 'DisplayName', 'S/P SD Mean');
hold on;
plot(a_west1, mean_loc_rms_west1, '-^', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'g', 'DisplayName', 'Loc SD Mean');
%ylabel('S/P SD & Loc SD');
%ylabel('Mean $\sigma \log_{10} SP$ and Mean $\sigma \x$, km', 'Interpreter', 'latex')
%ylabel({'Mean $\sigma \log_{10} SP$'; 'Mean $\sigma_x$ km'}, 'Interpreter', 'latex')
%ylabel('Mean $\sigma \log_{10} SP$ and Mean $\sigma_x$ km', 'Interpreter', 'latex')
ylabel('$\sigma \log_{10} SP$, $\sigma_x$', 'Interpreter', 'latex')
set(gca, 'YColor', 'k'); % Set right y-axis color to black for visibility

xlabel('Parameter a');
title(sprintf('West wall (First Set)'));
 text(0.03, 0.95, '(a)', 'Units', 'normalized', 'FontSize', 14 ); % Inside top-left
grid on;
set(gca, 'XScale', 'log'); % Logarithmic x-axis
legend('show', 'Location', 'best');
box on;
xlim([0.005 100]);
hold off;

% Subplot 2: East Wall (Second Figure)
subplot(2, 2, 2); % 2 rows, 2 columns, 2nd plot
yyaxis left;

plot(a_east1, group_numbers_east1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'b', 'DisplayName', 'Group Number');
ylim([1700 3400]);
ylabel('Earthquakes Grouped');
set(gca, 'YColor', 'k'); % Set left y-axis color to blue

yyaxis right;
plot(a_east1, sp_ratio_means_east1, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'r', 'DisplayName', 'S/P SD Mean');
hold on;
plot(a_east1, mean_loc_rms_east1, '-^', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'g', 'DisplayName', 'Loc SD Mean');
%ylabel('S/P SD & Loc SD');
%ylabel('Mean $\sigma \log_{10} SP$ and Mean $\sigma_x$ km', 'Interpreter', 'latex','FontName', 'Arial')

ylim([0.08 0.17]);
ylabel('$\sigma \log_{10} SP$, $\sigma_x$', 'Interpreter', 'latex')
set(gca, 'YColor', 'k'); % Set right y-axis color to black for visibility

xlabel('Parameter a');
title(sprintf('East wall (First Set)'));
text(0.03, 0.95, '(b)', 'Units', 'normalized', 'FontSize', 14 ); % Inside top-left
grid on;
set(gca, 'XScale', 'log'); % Logarithmic x-axis
%legend('show', 'Location', 'best');
box on;
xlim([0.005 100]);
hold off;

% Subplot 3: Additional West Wall (Third Figure)
subplot(2, 2, 3); % 2 rows, 2 columns, 3rd plot
yyaxis left;
plot(a_west2, group_numbers_west2, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'b', 'DisplayName', 'Group Number');
ylim([4120 4170]);
ylabel('Earthquakes Grouped');
set(gca, 'YColor', 'k'); % Set left y-axis color to blue

yyaxis right;
plot(a_west2, sp_ratio_means_west2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'r', 'DisplayName', 'S/P SD Mean');
hold on;
plot(a_west2, mean_loc_rms_west2, '-^', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'g', 'DisplayName', 'Loc SD Mean');
%ylim([4120 4170]);
%ylabel('S/P SD & Loc SD');
ylabel('$\sigma \log_{10} SP$, $\sigma_x$', 'Interpreter', 'latex')
%ylabel('Mean $\sigma_{\log_{10} SP}$ and Mean $\sigma_x$ km', 'Interpreter','latex')
%ylabel({'Mean $\sigma_{\log_{10} SP}$'; 'Mean $\sigma_x$ km'}, 'Interpreter','latex')
% ylabel('$\mathrm{Mean}\ \sigma_{\log_{10} SP}\ \mathrm{and}\ \mathrm{Mean}\ \sigma_x\ \mathrm{(km)}$', ...
%        'Interpreter','latex')

set(gca, 'YColor', 'k'); % Set right y-axis color to black for visibility
xlim([0 1.03]);
ylim([0.048 0.132]);

xlabel('Parameter a');
title(sprintf('West wall (Second Set)'));
text(0.03, 0.95, '(c)', 'Units', 'normalized', 'FontSize', 14 ); % Inside top-left
grid on;
% Not using logarithmic scale here as specified
%legend('show', 'Location', 'best');
box on;
hold off;

% Subplot 4: Additional East Wall (New Figure)
subplot(2, 2, 4); % 2 rows, 2 columns, 4th plot
yyaxis left;


plot(a_east2, group_numbers_east2, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'b', 'DisplayName', 'Group Number');
ylabel('Earthquakes Grouped');
set(gca, 'YColor', 'k'); % Set left y-axis color to blue

yyaxis right;
plot(a_east2, sp_ratio_means_east2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'r', 'DisplayName', 'S/P SD Mean');
hold on;
plot(a_east2, mean_loc_rms_east2, '-^', 'LineWidth', 2, 'MarkerSize', 6, 'Color', 'g', 'DisplayName', 'Loc SD Mean');
%ylabel('S/P SD & Loc SD');

%ylabel('Mean $\sigma \log_{10} SP$ and Mean $\sigma_x$ km', 'Interpreter', 'latex')
ylabel('$\sigma \log_{10} SP$, $\sigma_x$', 'Interpreter', 'latex')
set(gca, 'YColor', 'k'); % Set right y-axis color to black for visibility

xlabel('Parameter a');
title(sprintf('East wall (Second Set)'));
grid on;
text(0.03, 0.95, '(d)', 'Units', 'normalized', 'FontSize', 14 ); % Inside top-left
% Not using logarithmic scale here as specified
%legend('show', 'Location', 'best');
xlim([0 1.03]);
ylim([0.128 0.162]);
% 
box on;
hold off;

% Adjust the overall figure layout
%sgtitle('Testing Parameter a with Group Number, S/P SD, and Loc SD');