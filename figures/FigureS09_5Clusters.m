clc; clear; close all;
figure; set(gcf,'Position',[1000, 510, 601, 904]);

axial_calderaRim;
plot(calderaRim(:,1), calderaRim(:,2), 'k', 'LineWidth', 3);
hold on; grid on;

% Define RGB color palette for 5 datasets
colors = [
    0, 0.4470, 0.7410;   % Deep Blue - East Shallow
    0.8500, 0.3250, 0.0980; % Bright Red - East South1
    0.4660, 0.6740, 0.1880; % Green - East Middle
    0.3010, 0.7450, 0.9330; % Sky Blue - East South2
    0.4940, 0.1840, 0.5560  % Purple - West
];

for i = 11:15
    file = [[fm4root '/01-scripts/HASH_Manual1/02-data/Copy_of_B_E_'] num2str(i) '_polish.mat'];
    load(file);
    if i == 13
        Po_Clu([Po_Clu.lat] > 45.955) = [];
    end
    scatter3([Po_Clu.lon], [Po_Clu.lat], -[Po_Clu.depth], 10, colors(i-10,:), 'filled');
end

% Plot station markers
sta = axial_stationsNewOrder;
sta = sta(1:7);
for i = 1:length(sta)
    plot(sta(i).lon, sta(i).lat, 's', 'MarkerEdgeColor', 'k', ...
         'MarkerFaceColor', 'k', 'MarkerSize', 10);
end

% Labels with degree symbols (°)
xlabel('Longitude (°)');
ylabel('Latitude (°)');
zlabel('Depth (km)');

% Legend (no title)
legend({'Caldera Rim', 'East Shallow', 'East South1', 'East Middle', 'East South2', 'West'}, ...
       'Location', 'best');

set(gca, 'FontSize', 20);
hold off;
