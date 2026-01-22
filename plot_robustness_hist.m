function plot_robustness_hist(target)
% Matches your previous figure specs:
% - Font: Times New Roman
% - Axis labels: 24 pt, bold
% - Tick labels: 22 pt, normal
% - Axes border linewidth: 0.5
% - Nature-like low-saturation colour
% - Export: PDF (vector) + PNG (600 dpi)
%
% Prerequisite:
%   Your main script saved:
%     fig_out_single/plot_payload_<TARGET>.mat
%   with payload.Score_mc
%
% Usage:
%   plot_robustness_hist_Nature("SUM1")

if nargin < 1 || strlength(string(target)) == 0
    target = "SUM1";
end
target = upper(string(target));

outDir  = "fig_out_single";
matFile = fullfile(outDir, sprintf("plot_payload_%s.mat", target));
if ~isfile(matFile)
    error("Cannot find payload file: %s. Run the main BO script first.", matFile);
end

S = load(matFile);
payload = S.payload;

if ~isfield(payload, "Score_mc")
    error("payload.Score_mc not found in %s", matFile);
end
score = payload.Score_mc(:);
score = score(isfinite(score));
if isempty(score)
    error("Score_mc is empty after removing non-finite values.");
end

% ---------- Style ----------
fontName = "Times New Roman";
fsTick   = 22;
fsLabel  = 24;

lwAx     = 0.5;

% Nature-like muted colour
cFill = hex2rgb("#4C72B0");   % muted blue
cEdge = [0 0 0];

% ---------- Figure ----------
fig = figure("Color","w","Units","centimeters","Position",[1 1 29.7 21.0]);
ax  = axes(fig);
hold(ax,"on");

% Histogram as probability density (matches your earlier plot style)
h = histogram(ax, score, ...
    "Normalization","pdf", ...
    "NumBins", max(12, round(sqrt(numel(score)))), ...
    "FaceColor", cFill, ...
    "FaceAlpha", 0.55, ...
    "EdgeColor", cEdge, ...
    "LineWidth", 0.6);

% Optional: overlay a KDE for a clean Nature-style trend line
try
    [f, xi] = ksdensity(score);
    plot(ax, xi, f, "-", "Color", cEdge, "LineWidth", 1.0);
catch
    % if Statistics Toolbox missing, skip KDE
end

% Limits and ticks (no negative ticks on x for robustness score unless you need it)
xMin = min(score); xMax = max(score);
if xMin == xMax
    xMin = xMin - 1; xMax = xMax + 1;
end
xPad = 0.06*(xMax - xMin);
xlim(ax, [xMin - xPad, xMax + xPad]);

yMax = max(h.Values);
ylim(ax, [0, yMax*1.12]);  % histogram density is non-negative

% Subtle grid (very light)
ax.XGrid = "on"; ax.YGrid = "on";
ax.GridColor = [0 0 0];
ax.GridAlpha = 0.08;
ax.XMinorGrid = "off";
ax.YMinorGrid = "off";

% Axes formatting (Nature-like: no box)
set(ax, "FontName", fontName, "FontSize", fsTick, "FontWeight","normal", ...
    "LineWidth", lwAx, "XColor",[0 0 0], "YColor",[0 0 0], ...
    "TickDir","out", "Box","off");

xlabel(ax, "Robustness score", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");
ylabel(ax, "Probability density", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

% Optional panel label
% text(ax, 0.02, 0.98, "(c)", "Units","normalized", "VerticalAlignment","top", ...
%     "FontName",fontName, "FontSize",24, "FontWeight","bold", "Color","k");

% ---------- Export ----------
pdfOut = fullfile(outDir, sprintf("robustness_hist_%s_nature.pdf", target));
pngOut = fullfile(outDir, sprintf("robustness_hist_%s_nature.png", target));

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
