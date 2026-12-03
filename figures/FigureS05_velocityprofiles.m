%302 302 92 0.000000 0.000000 -0.500000 0.050000 0.050000 0.050000 VELOCITY FLOAT
%TRANSFORM  SIMPLE LatOrig 45.900000  LongOrig -130.100000  RotCW 0.000000
%% test original
clear;close all

load([fm4root '/02-data/A_All/Station_velo.mat']);
 figure;set(gcf,'Position',[ 1000         676        343         501]);
load([fm4root '/external/FM/02-data/Alldata/Bailard3DV/JdF_Axial_Wilcock/3D_Baillard.mat']);
% 
% % Define the discretization and coordinates for the x, y, and z axes
dx = 0.05;  % Discretization in km
x = 0:dx:15;  % X-axis coordinates
y = 0:dx:15;  % Y-axis coordinates
z = -0.5:dx:4;  % Z-axis coordinates
z = -z;  % Inverting the z-axis
 readData = readData(1:length(x), 1:length(y), 1:length(z));
readData = readData(:, :, 1:length(z));
% Initialize an array to store the handles of the plotted lines
lineHandles = [];
% Initialize a cell array to store the labels for the legend
lineLabels = {};
% Define colors and line styles
colors = {'b', 'r', 'g', 'c'};  % blue, red, green, cyan
lineStyles = {'-', '--', ':', '-.'};  % solid, dashed, dotted, dash-dotted

% Initialize an array to store the handles of the plotted lines
lineHandles = [];
% Initialize a cell array to store the labels for the legend
lineLabels = {};

for i = 1:length(sta)
    % Determine color and line style based on the current line number
    colorIndex = ceil(i / length(lineStyles));  % Cycle through colors
    lineStyleIndex = mod(i-1, length(lineStyles)) + 1;  % Cycle through line styles
    
    k = ceil(sta(i).x / dx);
    j = ceil(sta(i).y / dx);
    
    % Plot each line with a unique combination of color and line style
    h = plot(squeeze(readData(k, j, 11:end)), -z(11:end), ...
             'Color', colors{colorIndex}, ...
             'LineStyle', lineStyles{lineStyleIndex}, ...
             'LineWidth', 0.5);
    
    sta(i).vel = squeeze(readData(k, j, 11:end));
    sta(i).z = z(11:end)';
    data_to_save = [-sta(i).z, sta(i).vel];
    data_to_save(end+1,1) = 40;
    data_to_save(end,2) = 8.2;
    filename = sprintf([fm4root '/external/FM/02-data/Alldata/Bailard3DV/vel/velmod_%s.dat'], sta(i).name);
    
    % Save the data to a .dat file
    dlmwrite(filename, data_to_save, 'delimiter', '\t', 'precision', 6);
    
    hold on;
    
    % Store the handle and label for each station line
    lineHandles(end + 1) = h;
    lineLabels{end + 1} = sta(i).name;
end

% Load and plot velmod2
load([fm4root '/external/FM/01-scripts/HASH_Manual/velmod2.dat']);
h2 = plot(velmod2(1:end, 2), velmod2(1:end, 1), 'k-', 'LineWidth', 2.5);  % Thick black line for Wang et al (2024)
% Store the handle and label for velmod2
lineHandles(end + 1) = h2;
lineLabels{end + 1} = 'Wang et al. (2024)';

% Finalize the plot
grid on;
xlabel('P-wave velocity (km/s)');
ylabel('Depth (km)');
ylim([ 0 2.5]);
set(gca, 'YDir', 'reverse');

lineLabels{8}='R7';
lineLabels{9}='R6';
lineLabels{10}='R5';
lineLabels{11}='R4';
lineLabels{12}='R3';
lineLabels{13}='R2';
lineLabels{14}='R1';

% Add the legend to the plot
legend(lineHandles, lineLabels, 'Location', 'best');
set(gca, 'FontSize', 10);

% Save the plot
pdf_file = [[fm4root '/03-output-graphics/Figure03.pdf']];
if exist(pdf_file, 'file') == 2
    delete(pdf_file);
end
exportgraphics(gcf, pdf_file, 'Append', true);
print([fm4root '/03-output-graphics/FigureS05_velocity_profiles.png'], '-dpng', '-r300');

