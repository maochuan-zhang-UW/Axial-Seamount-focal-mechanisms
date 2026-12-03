function exportForPrint(fig, outFile, printWidthCm, dpi)
%EXPORTFORPRINT  Export a finished figure so its text prints at >= 8 pt.
%
%   exportForPrint(fig, outFile)             % 17 cm print width, 300 dpi
%   exportForPrint(fig, outFile, widthCm, dpi)
%
% Word (and the journal) scale a figure to the page width, so text authored on
% a 30-47 cm canvas prints at 4-6 pt. This leaves the layout, markers and
% lines exactly as the figure script drew them and only enlarges the TEXT by
% k = (exported width) / (print width), so that after Word shrinks the image
% to printWidthCm every font lands at its target printed size:
%
%     tick labels, legends, colorbars, annotations   8 pt
%     axis labels and titles                         9 pt
%     text that was >= 12 pt (panel labels (a), (b)) 10 pt
%     text or legends with Tag 'small'               7 pt  (e.g. Mw keys)
%     legends with Tag 'tiny'                        6 pt
%
% It also (1) thins and un-rotates x tick labels that MATLAB rotated because
% the larger text no longer fits, and (2) shrinks all panels about the canvas
% centre if an axis label now runs off the canvas.
%
% k is measured from a trial export (exportgraphics crops to the content), so
% it is the width Word actually sees. Text grows relative to the panels; check
% the result for collisions.

if nargin < 3 || isempty(printWidthCm), printWidthCm = 17; end
if nargin < 4 || isempty(dpi),          dpi = 300;         end

% --- measure the real exported width -------------------------------------
tmp = [tempname '.png'];
exportgraphics(fig, tmp, 'Resolution', 100, 'BackgroundColor', 'white');
info = imfinfo(tmp);  delete(tmp);
wCm = info.Width / 100 * 2.54;
k   = wCm / printWidthCm;
fprintf('  exportForPrint: exported width %.1f cm -> text x%.2f for %g cm print\n', ...
    wCm, k, printWidthCm);

% --- record every text object's size BEFORE changing any axes -------------
% (axis labels are text objects whose size can follow the axes font size, so
% changing the axes first would lose the originals)
axs  = findall(fig, 'Type', 'axes');
txts = findall(fig, 'Type', 'text');
old  = arrayfun(@(t) t.FontSize, txts);
lbls = gobjects(0);
for a = axs(:)'
    lbls = [lbls, a.XLabel, a.YLabel, a.Title]; %#ok<AGROW>
    if isprop(a, 'YAxis') && numel(a.YAxis) > 1          % yyaxis right label
        lbls = [lbls, a.YAxis(2).Label]; %#ok<AGROW>
    end
end

% --- apply ------------------------------------------------------------------
for a = axs(:)'
    a.FontSize = 8 * k;
end
for i = 1:numel(txts)
    if any(txts(i) == lbls), continue; end
    if strcmp(txts(i).Tag, 'small')
        txts(i).FontSize = 7 * k;
    elseif old(i) >= 12
        txts(i).FontSize = 10 * k;
    else
        txts(i).FontSize = 8 * k;
    end
end
for h = lbls(:)'
    if isgraphics(h), h.FontSize = 9 * k; end
end
for h = findall(fig, 'Type', 'legend')'
    if strcmp(h.Tag, 'tiny'),      h.FontSize = 6 * k;
    elseif strcmp(h.Tag, 'small'), h.FontSize = 7 * k;
    else,                          h.FontSize = 8 * k; end
end
for h = findall(fig, 'Type', 'colorbar')'
    h.FontSize = 8 * k;
    if isgraphics(h.Label), h.Label.FontSize = 9 * k; end
end

drawnow;

% --- x tick labels that MATLAB rotated to fit: every other tick, level -----
for a = axs(:)'
    if abs(a.XTickLabelRotation) > 0 && numel(a.XTick) > 2
        a.XTick = a.XTick(1:2:end);
        a.XTickLabelRotation = 0;
    end
end
drawnow;

% --- keep every axis label on the canvas ------------------------------------
% Union of each axes' Position grown by its TightInset (tick and axis labels),
% in normalized figure units. If it spills past the canvas, map every axes
% (and any manually placed legend/colorbar) linearly into a 1% margin.
set(axs, 'Units', 'normalized');
U = [inf inf -inf -inf];
for a = axs(:)'
    p = a.Position;  ti = a.TightInset;
    U = [min(U(1), p(1)-ti(1)), min(U(2), p(2)-ti(2)), ...
         max(U(3), p(1)+p(3)+ti(3)), max(U(4), p(2)+p(4)+ti(4))];
end
m = 0.01;
if U(1) < m || U(2) < m || U(3) > 1-m || U(4) > 1-m
    sx = (1 - 2*m) / (U(3) - U(1));  sy = (1 - 2*m) / (U(4) - U(2));
    s  = min([sx sy 1]);
    map = @(p) [m + (p(1)-U(1))*s, m + (p(2)-U(2))*s, p(3)*s, p(4)*s];
    others = [findall(fig, 'Type', 'legend'); findall(fig, 'Type', 'colorbar')];
    for h = others(:)'
        if strcmp(h.Location, 'none') || strcmp(h.Location, 'manual')
            h.Units = 'normalized';  h.Position = map(h.Position);
        end
    end
    for a = axs(:)', a.Position = map(a.Position); end
    fprintf('  exportForPrint: labels ran off the canvas -> panels scaled by %.3f\n', s);
    drawnow;
end

% The canvas is k times the print width, so dpi/k gives `dpi` pixels per
% inch once the image is scaled to printWidthCm.
exportgraphics(fig, outFile, 'Resolution', round(dpi / k), 'BackgroundColor', 'white');
info = imfinfo(outFile);
fprintf('  saved %s (%d px = %.1f cm at %d dpi)\n', outFile, info.Width, ...
    info.Width / dpi * 2.54, dpi);   % should read ~printWidthCm
end
