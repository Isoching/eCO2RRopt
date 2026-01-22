function plot_PD_Fa_FE_CON(target)
% PD plot over Fa: FE (left y) + Conversion (right y), with 95% CI.
% Updated: deepen axis and curve colours for stronger contrast.
%
% Style:
% - Times New Roman
% - Axis labels: 24 pt, bold
% - Tick labels: 22 pt, normal
% - Axes border linewidth: 0.5 (black)
% - Line width: 1
% - Higher-contrast, Nature-like colours
% - All raw points (transparent) + binned mean points (solid)
% - Export: PDF (vector) + PNG (600 dpi)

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

need = ["faGrid","FE_mu","FE_lo","FE_hi","CO_mu","CO_lo","CO_hi","fa_raw","fe_raw","co_raw"];
for k = 1:numel(need)
    if ~isfield(payload, need(k))
        error("payload.%s missing in %s", need(k), matFile);
    end
end

faGrid = payload.faGrid(:);

FE_mu = payload.FE_mu(:); FE_lo = payload.FE_lo(:); FE_hi = payload.FE_hi(:);
CO_mu = payload.CO_mu(:); CO_lo = payload.CO_lo(:); CO_hi = payload.CO_hi(:);

fa_raw = payload.fa_raw(:);
fe_raw = payload.fe_raw(:);
co_raw = payload.co_raw(:);

% If CON is stored as fraction (0-1), set true.
CON_IS_FRACTION = false; % <-- change to true if needed
if CON_IS_FRACTION
    CO_mu = 100*CO_mu; CO_lo = 100*CO_lo; CO_hi = 100*CO_hi;
    co_raw = 100*co_raw;
end

% Raw validity masks
okFE = isfinite(fa_raw) & isfinite(fe_raw);
okCO = isfinite(fa_raw) & isfinite(co_raw);

% ---------------- Binning (overlay) ----------------
nBins = 10;
[xFEb, yFEb] = binnedMean(fa_raw(okFE), fe_raw(okFE), nBins);
[xCOb, yCOb] = binnedMean(fa_raw(okCO), co_raw(okCO), nBins);

% ---------------- Style ----------------
fontName = "Times New Roman";
fsTick   = 22;
fsLabel  = 24;

lwAx   = 0.5;
lwLine = 1.0;

% Higher-contrast colours (darker than before)
cFE  = hex2rgb("#1F4E8C");   % deep blue
cCON = hex2rgb("#C85A17");   % deep orange

% Slightly stronger CI shading
alphaCI = 0.18;

edgeK = [0 0 0];

% Raw points (small + transparent)
msRaw = 22;          % scatter uses area
alphaRawFE = 0.16;
alphaRawCO = 0.14;
lwRaw = 0.25;

% Binned points (larger + clearer)
msBin = 90;
alphaBinFE = 0.75;
alphaBinCO = 0.70;
lwBin = 0.6;

% Optional optimum Fa as vertical dotted line
showOpt = isfield(payload,"xbest") && numel(payload.xbest) >= 6 && isfinite(payload.xbest(6));
if showOpt
    Fa_opt = payload.xbest(6);
end

% ---------------- Figure ----------------
fig = figure("Color","w","Units","centimeters","Position",[1 1 29.7 21.0]);
ax = axes(fig);
hold(ax,"on");

% Make x-axis and tick marks black for clarity
set(ax, "FontName", fontName, "FontSize", fsTick, "FontWeight","normal", ...
    "LineWidth", lwAx, "XColor","k", "YColor","k", ...
    "TickDir","out", "Box","off");

xL = [min(faGrid), max(faGrid)];
xlim(ax, xL);

% ---- Left y-axis: FE ----
yyaxis(ax, "left");
ax.YColor = cFE;

fill(ax, [faGrid; flipud(faGrid)], [FE_lo; flipud(FE_hi)], cFE, ...
    "FaceAlpha", alphaCI, "EdgeColor","none");
pFE = plot(ax, faGrid, FE_mu, "-", "Color", cFE, "LineWidth", lwLine);

% All raw points (transparent)
sFEraw = scatter(ax, fa_raw(okFE), fe_raw(okFE), msRaw, ...
    "MarkerFaceColor", cFE, "MarkerEdgeColor", edgeK, ...
    "MarkerFaceAlpha", alphaRawFE, "LineWidth", lwRaw);

% Binned mean points (solid)
sFEbin = scatter(ax, xFEb, yFEb, msBin, ...
    "MarkerFaceColor", cFE, "MarkerEdgeColor", edgeK, ...
    "MarkerFaceAlpha", alphaBinFE, "LineWidth", lwBin);

ylabel(ax, "FE (%)", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

y1 = [min([FE_lo; fe_raw(okFE); yFEb]), max([FE_hi; fe_raw(okFE); yFEb])];
pad1 = 0.08*(y1(2)-y1(1) + eps);
ylim(ax, [y1(1)-pad1, y1(2)+pad1]);

% ---- Right y-axis: Conversion ----
yyaxis(ax, "right");
ax.YColor = cCON;

fill(ax, [faGrid; flipud(faGrid)], [CO_lo; flipud(CO_hi)], cCON, ...
    "FaceAlpha", alphaCI, "EdgeColor","none");
pCO = plot(ax, faGrid, CO_mu, "-", "Color", cCON, "LineWidth", lwLine);

sCOraw = scatter(ax, fa_raw(okCO), co_raw(okCO), msRaw, ...
    "MarkerFaceColor", cCON, "MarkerEdgeColor", edgeK, ...
    "MarkerFaceAlpha", alphaRawCO, "LineWidth", lwRaw);

sCObin = scatter(ax, xCOb, yCOb, msBin, ...
    "MarkerFaceColor", cCON, "MarkerEdgeColor", edgeK, ...
    "MarkerFaceAlpha", alphaBinCO, "LineWidth", lwBin);

ylabel(ax, "Conversion (%)", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

y2 = [min([CO_lo; co_raw(okCO); yCOb]), max([CO_hi; co_raw(okCO); yCOb])];
pad2 = 0.08*(y2(2)-y2(1) + eps);
ylim(ax, [y2(1)-pad2, y2(2)+pad2]);

% ---- X label (keep black, high contrast) ----
xlabel(ax, "Fa", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

% Ensure axis baseline and ticks are darker (black), not tinted
ax.XColor = "k";
ax.LineWidth = lwAx;

% Optional optimum vertical line
if showOpt
    yyaxis(ax,"left");
    yl = ylim(ax);
    plot(ax, [Fa_opt Fa_opt], yl, ":", "Color", [0 0 0], "LineWidth", 1.0);
end

% Legend (clean)
yyaxis(ax,"left");
lg = legend(ax, [pFE, sFEraw, sFEbin, pCO, sCOraw, sCObin], ...
    {"FE (mean)", "FE (raw)", "FE (binned mean)", ...
     "Conversion (mean)", "Conversion (raw)", "Conversion (binned mean)"}, ...
    "FontName", fontName, "FontSize", 16, "Box","off", "Location","northwest");
lg.ItemTokenSize = [18 8];

% ---------------- Export ----------------
pdfOut = fullfile(outDir, sprintf("pd_Fa_FE_CON_%s_nature_v5.pdf", target));
pngOut = fullfile(outDir, sprintf("pd_Fa_FE_CON_%s_nature_v5.png", target));

set(fig, "PaperUnits","centimeters");
set(fig, "PaperSize",[29.7 21.0]);
set(fig, "PaperPosition",[0 0 29.7 21.0]);

exportgraphics(fig, pdfOut, "ContentType","vector");
exportgraphics(fig, pngOut, "Resolution",600);

fprintf("Saved:\n  %s\n  %s\n", pdfOut, pngOut);

end

% ================= helper: binned mean =================
function [xb, yb] = binnedMean(x, y, nBins)
x = x(:); y = y(:);
ok = isfinite(x) & isfinite(y);
x = x(ok); y = y(ok);
if isempty(x)
    xb = []; yb = [];
    return;
end

edges = linspace(min(x), max(x), nBins+1);
xb = nan(nBins,1);
yb = nan(nBins,1);

for i = 1:nBins
    if i < nBins
        in = x >= edges(i) & x < edges(i+1);
    else
        in = x >= edges(i) & x <= edges(i+1);
    end
    if any(in)
        xb(i) = mean(x(in));
        yb(i) = mean(y(in));
    end
end

keep = isfinite(xb) & isfinite(yb);
xb = xb(keep);
yb = yb(keep);
end

% ================= helper: hex to rgb =================
function rgb = hex2rgb(hex)
hex = char(hex);
if hex(1) == '#', hex = hex(2:end); end
rgb = [hex2dec(hex(1:2)), hex2dec(hex(3:4)), hex2dec(hex(5:6))] / 255;
end
