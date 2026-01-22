function plot_pareto_invFE_invCON(target)
% Scatter plot: x = CON^{-1}, y = FE^{-1}, with Pareto frontier curve.
% Updates (as requested):
% 1) x-axis limited to [0, 0.5]
% 2) y-axis limited to [0, 0.15]
% 3) All scatter points in light khaki
% 4) Axis labels use superscripts: CON^{-1} and FE^{-1}, no units
%
% Style consistent with your figure set:
% - Times New Roman
% - Axis labels: 24 pt, bold
% - Tick labels: 22 pt, normal
% - Axes border linewidth: 0.5
% - Line width: 1
% - Nature-like low-saturation palette
% - Export: PDF (vector) + PNG (600 dpi)
%
% Usage:
%   plot_pareto_invFE_invCON_Nature_v2("SUM1")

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

if ~isfield(payload,"yFE") || ~isfield(payload,"yCO")
    error("payload.yFE or payload.yCO missing. Ensure plot_payload_<TARGET>.mat was saved by your main script.");
end

FE  = payload.yFE(:);
CON = payload.yCO(:);

% If CON stored as fraction (0-1), set true (but your axis limits suggest % basis)
CON_IS_FRACTION = false;  % <-- change to true if needed
if CON_IS_FRACTION
    CON = 100*CON;
end

% Clean and filter (inverse requires positive)
ok = isfinite(FE) & isfinite(CON) & FE > 0 & CON > 0;
FE  = FE(ok);
CON = CON(ok);

x = 1./CON;   % CON^{-1}
y = 1./FE;    % FE^{-1}

% Axis window (requested)
xWin = [0, 0.5];
yWin = [0, 0.15];

% Keep only points within the plotting window to avoid Pareto artefacts
inWin = x >= xWin(1) & x <= xWin(2) & y >= yWin(1) & y <= yWin(2);
xw = x(inWin);
yw = y(inWin);

if isempty(xw)
    warning("No points fall within x=[0,0.5], y=[0,0.15]. Plot will be empty.");
end

% Pareto frontier (minimise x and y) within window
[idxFront, xFront, yFront] = paretoFront2D(xw, yw);

% Sort frontier for plotting (increasing x)
[~, ord] = sort(xFront, "ascend");
xFront = xFront(ord);
yFront = yFront(ord);

% ---------------- Style ----------------
fontName = "Times New Roman";
fsTick   = 22;
fsLabel  = 24;

lwAx   = 0.5;
lwLine = 1.0;

% Colours
cKhaki = hex2rgb("#D8C79B");   % light khaki (points)
cEdge  = [0 0 0];
cPareto= hex2rgb("#4B3F8F");   % deep muted purple (frontier)

alphaPts = 0.45;

msPts   = 30;   % scatter uses area
msFront = 80;

% ---------------- Figure ----------------
fig = figure("Color","w","Units","centimeters","Position",[1 1 29.7 21.0]);
ax  = axes(fig);
hold(ax,"on");

% All samples in window
scatter(ax, xw, yw, msPts, ...
    "MarkerFaceColor", cKhaki, "MarkerEdgeColor", cEdge, ...
    "MarkerFaceAlpha", alphaPts, "LineWidth", 0.25);

% Pareto-optimal samples (highlight)
scatter(ax, xFront, yFront, msFront, ...
    "MarkerFaceColor", cPareto, "MarkerEdgeColor", cEdge, ...
    "MarkerFaceAlpha", 0.90, "LineWidth", 0.6);

% Pareto frontier curve
plot(ax, xFront, yFront, "-", "Color", cPareto, "LineWidth", lwLine);

% Axes formatting
set(ax, "FontName", fontName, "FontSize", fsTick, "FontWeight","normal", ...
    "LineWidth", lwAx, "XColor","k", "YColor","k", ...
    "TickDir","out", "Box","off");

% Axis limits (requested)
xlim(ax, xWin);
ylim(ax, yWin);

% Labels (superscripts)
xlabel(ax, "CON^{-1}", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");
ylabel(ax, "FE^{-1}",  "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

% Legend (minimal)
h1 = scatter(nan,nan,msPts,"MarkerFaceColor",cKhaki,"MarkerEdgeColor",cEdge,"MarkerFaceAlpha",alphaPts,"LineWidth",0.25);
h2 = plot(nan,nan,"-","Color",cPareto,"LineWidth",lwLine);
h3 = scatter(nan,nan,msFront,"MarkerFaceColor",cPareto,"MarkerEdgeColor",cEdge,"MarkerFaceAlpha",0.90,"LineWidth",0.6);

lg = legend(ax, [h1 h3 h2], {"Samples", "Pareto-optimal", "Pareto frontier"}, ...
    "FontName",fontName, "FontSize",16, "Box","off", "Location","northeast");
lg.ItemTokenSize = [18 8];

% ---------------- Export ----------------
pdfOut = fullfile(outDir, sprintf("pareto_CONinv_FEinv_%s_nature_v2.pdf", target));
pngOut = fullfile(outDir, sprintf("pareto_CONinv_FEinv_%s_nature_v2.png", target));

set(fig, "PaperUnits","centimeters");
set(fig, "PaperSize",[29.7 21.0]);
set(fig, "PaperPosition",[0 0 29.7 21.0]);

exportgraphics(fig, pdfOut, "ContentType","vector");
exportgraphics(fig, pngOut, "Resolution",600);

fprintf("Saved:\n  %s\n  %s\n", pdfOut, pngOut);

end

% ================= Pareto frontier for 2D minimisation =================
function [idxFront, xF, yF] = paretoFront2D(x, y)
% Returns indices of non-dominated points for minimisation in (x,y).
% Efficient O(n log n) sweep after sorting by x.

n = numel(x);
idx = (1:n)';

[~, ord] = sortrows([x(:), y(:)], [1 2]);
xS = x(ord); yS = y(ord); idxS = idx(ord);

yBest = inf;
keep = false(n,1);
for k = 1:n
    if yS(k) < yBest
        keep(k) = true;
        yBest = yS(k);
    end
end

idxFront = idxS(keep);
xF = x(idxFront);
yF = y(idxFront);
end

% ================= helper: hex to rgb =================
function rgb = hex2rgb(hex)
hex = char(hex);
if hex(1) == '#', hex = hex(2:end); end
rgb = [hex2dec(hex(1:2)), hex2dec(hex(3:4)), hex2dec(hex(5:6))] / 255;
end
