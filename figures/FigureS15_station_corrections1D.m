clear;
dirneed = dir([fm4root '/01-scripts/HASH_Manual1/02-data/']);
path = [fm4root '/01-scripts/HASH_Manual1/02-data/'];
fields = {'AS1','AS2','CC1','EC1','EC2','EC3','ID1'};
fieldsnames = {'AXAS1','AXAS2','AXCC1','AXEC1','AXEC2','AXEC3','AXID1'};

figure; set(gcf, "Position", [1000 815 794 453]);
hold on;
legends = {};
startname = 89;

% Define color scheme (same as before)
regionColors = { ...
    [0.4660, 0.6740, 0.1880]; ...  % East Middle (green)
    [0, 0.4470, 0.7410]; ...       % East Shallow (blue)
    [0.8500, 0.3250, 0.0980]; ...  % East South 1 (red)
    [0.3010, 0.7450, 0.9330]; ...  % East South 2 (light blue)
    [0.4940, 0.1840, 0.5560]};     % West (purple)
linenames = {'East Middle','East Shallow','East South 1','East South 2','West'};

% Define allowed y-values
allowedY = -1:0.2:1;

% Load and process data
for i = 1:5
    load([path, dirneed(startname+i).name]);
    for j = 1:length(fields)
        eval(strcat('values(i,j)=matrix',fields{j},';'));
    end
end

% Quantize (snap) each value to nearest allowedY
values_snapped = zeros(size(values));
for i = 1:size(values,1)
    for j = 1:size(values,2)
        [~, idx] = min(abs(allowedY - values(i,j)));
        values_snapped(i,j) = allowedY(idx);
    end
end

% Plot each region line with same colors
for i = 1:5
    plot(1:length(values_snapped(1,:)), values_snapped(i,:), '-o', ...
        'Color', regionColors{i}, 'MarkerFaceColor', regionColors{i}, ...
        'LineWidth', 1.5);
    legends{end+1} = linenames{i};
end

% Add average line (also snapped)
avg_values = mean(values_snapped, 1);
plot(1:length(avg_values), avg_values, 'k', 'LineWidth', 3);
legends{end+1} = 'Average';

% Axes and style
set(gca, 'xtick', 1:length(fieldsnames), 'xticklabel', fieldsnames);
xtickangle(45);
xlabel('Stations');
ylabel('log_{10} Values');
ylim([-1 1]);
yticks(-1:0.2:1);
set(gca, 'FontSize', 12);
grid on;
box on;
legend(legends, 'Location', 'best');
