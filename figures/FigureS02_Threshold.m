% Define the thresholds
clear; close all;
% Define parameters
%fields = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
fields = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
fieldsnames = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};
path = [fm4root '/external/FM/02-data/'];
west = 1;
east = 0;
Sta1 = 1;
Sta2 = 7;
dt = 1/200; %Hz
window=[-0.25 1];%based on P picks
x=window(1):dt:window(2)-dt;
plot_num=1:10;
% Define suffix and dt_window based on whether it's east or west
if east
    suffix = '_E';
    dt_window = [0.5,0.3,0.5,0.2,0.2,0.3,0.3];
else
    suffix = '_W';
    dt_window = [0.5,0.2,0.2,0.2,0.5,0.5,0.5];
end
%Load data
loadFile = strcat(path,'Pre_data_Felix/A_Felix',suffix ,".mat");
load(loadFile);
load_pick_File = strcat(path,'/V_wave_manual_picked',suffix ,'.mat');
load(load_pick_File);
tic;
figure; set(gcf,"Position",[849 340 1000 898])
t = tiledlayout(3,3,'TileSpacing','compact','Padding','compact'); 

for kz = Sta1:Sta2
    nexttile;   % replaces subplot
    % Load data
    load_con_File = strcat(path,'/Pre_data_Felix/Con_',fields{kz},suffix,".mat");
    load(load_con_File);
    % Thresholds
    for ith = 1:20
        thresholds(ith) = 10^-ith;
    end
    counts = zeros(size(thresholds));
    SVD_result = Con;
    % Count events above thresholds
    for i = 1:numel(thresholds)
        counts(i) = sum(abs(SVD_result(:,7)) > thresholds(i));
    end
    % X axis is log10(thresholds)
    xvals = log10(thresholds);
    arr = counts;
    % Find elbow point
    p = polyfit([xvals(1) xvals(end)], [arr(1) arr(end)], 1);
    A = p(1); B = -1; C = p(2);
    distances = abs(A*xvals + B*arr + C) / sqrt(A^2 + B^2);
    [~, idx] = max(distances);
    % Plot
    plot(xvals, arr, 'o-', 'MarkerFaceColor', 'b'); hold on
    plot(xvals(idx), arr(idx), 'ro', 'MarkerFaceColor', 'r');
    xline(xvals(idx), 'r--', 'LineWidth', 1.5);  % vertical dashed line
    hold off
    % Title
    title([fieldsnames{kz}], 'FontSize', 14);
    set(gca, 'FontSize', 14);
    grid on
    
    % Add x-axis label for subplots 5, 6, 7
    if kz >= 5 && kz <= 7
        xlabel('log_{10}(SVD threshold)', 'FontSize', 14, 'Interpreter', 'tex');
    end
    
    % Add y-axis label for subplots 1, 4, 7 (leftmost column)
    if mod(kz-1, 3) == 0
        ylabel('Earthquake count', 'FontSize', 14, 'Interpreter', 'tex');
    end
end

sgtitle('');