function plot_BO_convergence(target)
% Nature-style BO convergence: best objective vs iteration (A4 landscape).
% Aesthetics:
% - Clean, minimal (Nature-like)
% - Single accent colour (low saturation) + black axes
% - Subtle grid (very light)
% - Times New Roman
% - Axis labels 24 bold, ticks 22 normal
% - Axes border 0.5, line width 1.2 (curve), marker small and sparse
% - Exports: PDF (vector) + PNG (600 dpi)
%
% Prerequisite:
%   Save your bayesopt results after running BO:
%     save(fullfile(outDir, sprintf('bo_results_%s.mat', TARGET)), 'results');
%
% Usage:
%   plot_BO_convergence_Nature("SUM1")

if nargin < 1 || strlength(string(target)) == 0
    target = "SUM1";
end
target = upper(string(target));

outDir = "fig_out_single";

% --- Load bayesopt results ---
resFile = fullfile(outDir, sprintf("bo_results_%s.mat", target));
results = [];
if isfile(resFile)
    tmp = load(resFile);
    if isfield(tmp, "results")
        results = tmp.results;
    end
end
if isempty(results)
    try
        results = evalin("base", "results");
    catch
        results = [];
    end
end
if isempty(results)
    error([ ...
        "Cannot find bayesopt 'results'.\n" ...
        "Add this after bayesopt:\n" ...
        "  save(fullfile(outDir, sprintf('bo_results_%s.mat', TARGET)), 'results');\n" ...
        "Then re-run BO (or save the existing results object)."]);
end

% --- Extract best-so-far trace ---
if isprop(results, "ObjectiveMinimumTrace")
    bestTrace = results.ObjectiveMinimumTrace(:);
elseif isprop(results, "MinObjectiveTrace")
    bestTrace = results.MinObjectiveTrace(:);
else
    error("Cannot locate best-objective trace in results object.");
end
it = (1:numel(bestTrace))';

% If you want to plot the maximised score (because BO minimises -score), uncomment:
% bestTrace = -bestTrace;

% --- Style ---
fontName = "Times New Roman";
fsTick   = 22;
fsLabel  = 24;

lwAx     = 0.5;
lwCurve  = 1.2;
lwBest   = 1.4;

% Nature-like muted blue (single accent)
cCurve = hex2rgb("#4C72B0");  % muted blue
cBest  = hex2rgb("#1F3B75");  % darker blue for best marker

% Sparse markers (every k points)
kMark = max(1, round(numel(it)/12));
mkSz  = 5;

% --- Figure (A4 landscape) ---
fig = figure("Color","w","Units","centimeters","Position",[1 1 29.7 21.0]);
ax  = axes(fig);
hold(ax,"on");

% Subtle grid (very light grey)
ax.XGrid = "on"; ax.YGrid = "on";
ax.GridColor = [0 0 0];
ax.GridAlpha = 0.08;
ax.MinorGridAlpha = 0.05;
ax.XMinorGrid = "off";
ax.YMinorGrid = "off";

% Plot curve
plot(ax, it, bestTrace, "-", "Color", cCurve, "LineWidth", lwCurve);

% Add sparse markers to aid reading without clutter
idx = 1:kMark:numel(it);
plot(ax, it(idx), bestTrace(idx), "o", ...
    "MarkerSize", mkSz, ...
    "MarkerFaceColor", cCurve, ...
    "MarkerEdgeColor", [1 1 1], ...
    "LineWidth", 0.6);

% Highlight final best point
plot(ax, it(end), bestTrace(end), "o", ...
    "MarkerSize", mkSz+1, ...
    "MarkerFaceColor", cBest, ...
    "MarkerEdgeColor", [1 1 1], ...
    "LineWidth", 0.8);

% Limits with gentle padding
yl = [min(bestTrace), max(bestTrace)];
if yl(1) == yl(2)
    yl = yl + [-1 1];
end
pad = 0.06*(yl(2)-yl(1));
ylim(ax, [yl(1)-pad, yl(2)+pad]);
xlim(ax, [1, max(it)]);

% Axes formatting
set(ax, "FontName", fontName, "FontSize", fsTick, "FontWeight","normal", ...
    "LineWidth", lwAx, "XColor",[0 0 0], "YColor",[0 0 0], ...
    "TickDir","out", "Box","off"); % Nature-style: no box

% Keep axis lines clean (draw axis baselines)
ax.Layer = "top";
ax.TickLength = [0.015 0.015];

xlabel(ax, "Iteration", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");
ylabel(ax, "Best objective", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

% Optional small annotation (top-left)
% text(ax, 0.02, 0.98, "(b)", "Units","normalized", "VerticalAlignment","top", ...
%     "FontName",fontName, "FontSize",24, "FontWeight","bold", "Color","k");

% --- Export ---
pdfOut = fullfile(outDir, sprintf("bo_convergence_%s_nature.pdf", target));
pngOut = fullfile(outDir, sprintf("bo_convergence_%s_nature.png", target));

set(fig, "PaperUnits","centimeters");
set(fig, "PaperSize",[29.7 21.0]);
set(fig, "PaperPosition",[0 0 29.7 21.0]);

exportgraphics(fig, pdfOut, "ContentType","vector");
exportgraphics(fig, pngOut, "Resolution",600);

fprintf("Saved:\n  %s\n  %s\n", pdfOut, pngOut);

end

% ================= helper: hex to rgb =================
function rgb = hex2rgb(hex)
hex = char(hex);
if hex(1) == '#', hex = hex(2:end); end
rgb = [hex2dec(hex(1:2)), hex2dec(hex(3:4)), hex2dec(hex(5:6))] / 255;
end
