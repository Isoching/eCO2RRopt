%parity plot

function parity_plot(target)
% Plot 1x3 parity plots (FE, CON, |J|) on A4 landscape.
% Final settings:
% - Font: Times New Roman (all)
% - Axis labels: 24 pt, bold
% - Tick labels: 22 pt, normal
% - Axes border linewidth: 0.5
% - 1:1 reference line linewidth: 1 (ONLY this line is kept)
% - Remove fitted regression line (to avoid overlap)
% - Add panel labels (a), (b), (c) at top-left
% - Unified tick spacing across panels (from FE)
% - No ticks below 0 (axes clipped at >= 0)
% - Axis titles:
%     x: Multiphysics model output
%     y: GPR surrogate model prediction
%
% Usage:
%   plot2("SUM1")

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

% ---------- Data ----------
y_FE  = payload.yFE(:);   yp_FE = payload.yp_FE(:);

% Conversion: if stored as fraction (0-1), set true to convert to %
CON_IS_FRACTION = false;  % <-- change to true if needed
if CON_IS_FRACTION
    y_CO  = 100 * payload.yCO(:);
    yp_CO = 100 * payload.yp_CO(:);
    met_CO = struct("R2",payload.R2_CO,"RMSE",100*payload.RMSE_CO,"MAE",100*payload.MAE_CO);
else
    y_CO  = payload.yCO(:);
    yp_CO = payload.yp_CO(:);
    met_CO = struct("R2",payload.R2_CO,"RMSE",payload.RMSE_CO,"MAE",payload.MAE_CO);
end

y_JA  = payload.yJA(:);   yp_JA = payload.yp_JA(:);

met_FE = struct("R2",payload.R2_FE,"RMSE",payload.RMSE_FE,"MAE",payload.MAE_FE);
met_JA = struct("R2",payload.R2_JA,"RMSE",payload.RMSE_JA,"MAE",payload.MAE_JA);

% ---------- Style ----------
fontName = "Times New Roman";

fsTick   = 20;     % tick labels (normal)
fsLabel  = 24;     % axis labels (bold)
fsTitle  = 22;     % panel title (normal)
fsAnno   = 20;     % metrics box (normal)
fsPanel  = 24;     % (a)(b)(c) (bold)

lwAx     = 0.5;    % border/axes linewidth
lwLine   = 1.0;    % 1:1 line width
ms       = 26;     % marker size

xLabText = "Multiphysics model output";
yLabText = "GPR surrogate model prediction";

% Low-saturation palette (strong contrast)
cFE = hex2rgb("#1B9E77");
cCO = hex2rgb("#D95F02");
cJA = hex2rgb("#7570B3");

% ---------- Determine global tick spacing from FE panel ----------
[yFE_ok, ypFE_ok] = localClean(y_FE, yp_FE);
limsFE = localLims(yFE_ok, ypFE_ok);
limsFE(1) = max(0, limsFE(1)); % no negative ticks
ticksFE = niceTicks(limsFE(1), limsFE(2), 5);

if numel(ticksFE) >= 2
    stepGlobal = ticksFE(2) - ticksFE(1);
else
    stepGlobal = max((limsFE(2)-limsFE(1))/4, 1e-6);
end

% ---------- Figure (A4 landscape) ----------
fig = figure("Color","w","Units","centimeters","Position",[1 1 29.7 21.0]);
set(fig, "DefaultAxesFontName", fontName);
set(fig, "DefaultTextFontName", fontName);

t = tiledlayout(fig, 1, 3, "TileSpacing","loose", "Padding","loose");

% Panel 1: FE
nexttile;
parityPanel(y_FE, yp_FE, "FE (%)", cFE, met_FE, stepGlobal, xLabText, yLabText, ...
    "(a)", fontName, fsTick, fsLabel, fsTitle, fsAnno, fsPanel, lwAx, lwLine, ms);

% Panel 2: CON
nexttile;
parityPanel(y_CO, yp_CO, "Conversion (%)", cCO, met_CO, stepGlobal, xLabText, yLabText, ...
    "(b)", fontName, fsTick, fsLabel, fsTitle, fsAnno, fsPanel, lwAx, lwLine, ms);

% Panel 3: |J|
nexttile;
parityPanel(y_JA, yp_JA, "|J| (mA cm^{-2})", cJA, met_JA, stepGlobal, xLabText, yLabText, ...
    "(c)", fontName, fsTick, fsLabel, fsTitle, fsAnno, fsPanel, lwAx, lwLine, ms);

% Export
pdfOut = fullfile(outDir, sprintf("parity_triptych_%s.pdf", target));
pngOut = fullfile(outDir, sprintf("parity_triptych_%s.png", target));

set(fig, "PaperUnits","centimeters");
set(fig, "PaperSize",[29.7 21.0]);
set(fig, "PaperPosition",[0 0 29.7 21.0]);

exportgraphics(fig, pdfOut, "ContentType","vector");
exportgraphics(fig, pngOut, "Resolution",600);

fprintf("Saved:\n  %s\n  %s\n", pdfOut, pngOut);

end

% ================= helper: single parity panel =================
function parityPanel(y, yp, yname, c, met, stepGlobal, xLabText, yLabText, panelTag, ...
    fontName, fsTick, fsLabel, fsTitle, fsAnno, fsPanel, lwAx, lwLine, ms)

ok = isfinite(y) & isfinite(yp);
y  = y(ok); yp = yp(ok);

lims = localLims(y, yp);

% No negative ticks/limits
lims(1) = max(0, lims(1));
lims(2) = max(0, lims(2));

% Build ticks using global step (from FE) and clip to >= 0
[ticks, lims2] = ticksFromStep(lims(1), lims(2), stepGlobal, 6);

scatter(y, yp, ms, "MarkerFaceColor", c, "MarkerEdgeColor",[0 0 0], ...
    "MarkerFaceAlpha",0.85, "LineWidth",0.4);
hold on;

% ONLY keep the 1:1 line
plot(lims2, lims2, "-", "Color",[0 0 0], "LineWidth", lwLine);

axis square;
xlim(lims2); ylim(lims2);
set(gca, "XTick", ticks, "YTick", ticks);

box on; grid off;
set(gca, "LineWidth", lwAx, ...
    "FontSize", fsTick, "FontName", fontName, "FontWeight","normal", ...
    "XColor",[0 0 0], "YColor",[0 0 0], "TickDir","out");

xlabel(xLabText, "FontSize", fsLabel, "FontWeight","bold", "Color","k", "FontName",fontName);
ylabel(yLabText, "FontSize", fsLabel, "FontWeight","bold", "Color","k", "FontName",fontName);
title(yname, "FontSize", fsTitle, "FontWeight","normal", "Color","k", "FontName",fontName);

% Panel label (a)/(b)/(c) at top-left inside axes
text(0.02, 0.98, panelTag, "Units","normalized", "VerticalAlignment","top", ...
    "FontSize", fsPanel, "FontWeight","bold", "Color","k", "FontName",fontName);

% Metrics annotation (top-left, below panel tag)
txt = sprintf("R^2 = %.3f\nRMSE = %.3g\nMAE = %.3g", met.R2, met.RMSE, met.MAE);
text(0.02, 0.80, txt, "Units","normalized", "VerticalAlignment","top", ...
    "FontSize", fsAnno, "FontWeight","normal", "Color","k", "FontName",fontName);

hold off;

end

% ================= helper: clean =================
function [y, yp] = localClean(y, yp)
ok = isfinite(y) & isfinite(yp);
y = y(ok); yp = yp(ok);
end

% ================= helper: auto limits =================
function lims = localLims(y, yp)
mn = min([y; yp]); mx = max([y; yp]);
if mn == mx
    mn = mn - 1; mx = mx + 1;
end
pad = 0.04*(mx - mn);
lims = [mn-pad, mx+pad];
end

% ================= helper: generate nice ticks =================
function ticks = niceTicks(xmin, xmax, nt)
if xmin == xmax
    ticks = xmin;
    return;
end

rngv = xmax - xmin;
rawStep = rngv / max(1, (nt-1));

pow10 = 10^floor(log10(rawStep));
cands = [1, 2, 2.5, 5, 10] * pow10;
[~, idx] = min(abs(cands - rawStep));
step = cands(idx);

t0 = floor(xmin/step)*step;
t1 = ceil(xmax/step)*step;
ticks = t0:step:t1;

if numel(ticks) > nt + 3
    stride = ceil(numel(ticks)/(nt+1));
    ticks = ticks(1:stride:end);
    if ticks(end) < t1, ticks(end+1) = t1; end %#ok<AGROW>
end
end

% ================= helper: ticks from a fixed step (no negatives) =================
function [ticks, lims2] = ticksFromStep(xmin, xmax, step, maxTicks)
if step <= 0 || ~isfinite(step)
    step = max((xmax-xmin)/4, 1e-6);
end

xmin = max(0, xmin);
xmax = max(0, xmax);

t0 = floor(xmin/step)*step;
t1 = ceil(xmax/step)*step;
t0 = max(0, t0);

ticks = t0:step:t1;
ticks = ticks(ticks >= 0);

% Thin labels if too many
if nargin >= 4 && numel(ticks) > maxTicks
    stride = ceil(numel(ticks)/maxTicks);
    ticks = ticks(1:stride:end);
    if ticks(end) < t1
        ticks(end+1) = t1;
    end
end

if isempty(ticks)
    lims2 = [0, max(0, xmax)];
    ticks = lims2(1):step:lims2(2);
else
    lims2 = [min(ticks), max(ticks)];
end
end

% ================= helper: hex to rgb =================
function rgb = hex2rgb(hex)
hex = char(hex);
if hex(1) == '#', hex = hex(2:end); end
rgb = [hex2dec(hex(1:2)), hex2dec(hex(3:4)), hex2dec(hex(5:6))] / 255;
end
