function plot_pareto_CONinv_FEinv_extend_GPR(target)
% Replace candidate scatter with density map (hexbin-like) for publication figures.
%
% Plot space:
%   x = CON^{-1}, limited to [0, 0.5]
%   y = FE^{-1},  limited to [0, 0.15]
%
% Visual style:
% - Times New Roman
% - Axis labels: 24 bold
% - Tick labels: 22 normal
% - Axes linewidth: 0.5
% - Line width: 1
% - Low-saturation palette
% - Export PDF vector + PNG 600 dpi

if nargin < 1 || strlength(string(target)) == 0
    target = "SUM1";
end
target = upper(string(target));

outDir  = "fig_out_single";

% ---------- Load payload for original samples ----------
matFile = fullfile(outDir, sprintf("plot_payload_%s.mat", target));
if ~isfile(matFile)
    error("Cannot find payload file: %s. Run the main BO script first.", matFile);
end
S = load(matFile);
payload = S.payload;

FE0  = payload.yFE(:);
CON0 = payload.yCO(:);

% If CON stored as fraction (0-1), set true
CON_IS_FRACTION = false;  % <-- change if needed
if CON_IS_FRACTION
    CON0 = 100*CON0;
end

ok0 = isfinite(FE0) & isfinite(CON0) & FE0 > 0 & CON0 > 0;
FE0  = FE0(ok0);
CON0 = CON0(ok0);

x0 = 1./CON0;
y0 = 1./FE0;

% ---------- Load GPR models for surrogate sampling ----------
mdlFile = fullfile(outDir, sprintf("gpr_models_%s.mat", target));
if ~isfile(mdlFile)
    error(["Cannot find %s.\n" ...
           "Please save GPR models in main script:\n" ...
           "save(fullfile(outDir, sprintf('gpr_models_%%s.mat', TARGET)), 'mFE','mCO','lb','ub');"], mdlFile);
end
M = load(mdlFile);
mFE = M.mFE;
mCO = M.mCO;
lb  = M.lb(:)';   % 1x6
ub  = M.ub(:)';

% ---------- Target plotting window ----------
xWin = [0, 0.5];
yWin = [0, 0.15];

% Desired region to help extend frontier (approximate)
xAim = [0.10, 0.20];
yAim = [0.02, 0.03]; 

% ---------- Surrogate sampling (increase until enough points in desired region) ----------
rng(13);
Nsamp0 = 5000;
maxRounds = 5;

Xadd_all = [];
FE_add_all = [];
CO_add_all = [];

for r = 1:maxRounds
    Nsamp = Nsamp0 * 2^(r-1);

    % Uniform random sampling in bounds
    U = rand(Nsamp, numel(lb));
    Xs = lb + U .* (ub - lb);

    FEp = predict(mFE, Xs);
    COp = predict(mCO, Xs);

    if CON_IS_FRACTION
        COp = 100*COp;
    end

    ok = isfinite(FEp) & isfinite(COp) & FEp > 0 & COp > 0;
    FEp = FEp(ok);
    COp = COp(ok);
    Xs  = Xs(ok,:);

    xS = 1./COp;
    yS = 1./FEp;

    inWin = xS >= xWin(1) & xS <= xWin(2) & yS >= yWin(1) & yS <= yWin(2);
    xS = xS(inWin); yS = yS(inWin);
    FEp = FEp(inWin); COp = COp(inWin);
    Xs  = Xs(inWin,:);

    % keep all for plotting
    Xadd_all = [Xadd_all; Xs]; %#ok<AGROW>
    FE_add_all = [FE_add_all; FEp]; %#ok<AGROW>
    CO_add_all = [CO_add_all; COp]; %#ok<AGROW>

    % If you want an adaptive stop, you can re-enable your inAim test here.
    % For stability, keep fixed rounds.
    if r == maxRounds
        break;
    end
end

% Convert surrogate-added to inv space
xA = 1./CO_add_all;
yA = 1./FE_add_all;

% Keep only window points for Pareto computation
inWin0 = x0 >= xWin(1) & x0 <= xWin(2) & y0 >= yWin(1) & y0 <= yWin(2);
x0w = x0(inWin0); y0w = y0(inWin0);

inWinA = xA >= xWin(1) & xA <= xWin(2) & yA >= yWin(1) & yA <= yWin(2);
xAw = xA(inWinA); yAw = yA(inWinA);

% Combine for Pareto analysis (original + surrogate-sampled)
xAll = [x0w; xAw];
yAll = [y0w; yAw];

% Pareto frontier (minimise x and y)
[~, xFront, yFront] = paretoFront2D(xAll, yAll);
[~, ord] = sort(xFront, "ascend");
xFront = xFront(ord);
yFront = yFront(ord);

% ---------- Style ----------
fontName = "Times New Roman";
fsTick   = 22;
fsLabel  = 24;

lwAx   = 0.5;
lwLine = 1.0;

% Colours (low-saturation)
cSample = hex2rgb("#D95F02");   % samples scatter
cPareto = hex2rgb("#7570B3");   % frontier & Pareto-optimal
cEdge   = [0 0 0];

alphaSample = 0.65;

msSample = 32;
msFront  = 85;

% Density map settings (hexbin-like)
nBx = 65;              % horizontal bins
nBy = 45;              % vertical bins
densAlpha = 0.85;      % opacity of density layer
densFloor = 0;         % counts below this are transparent

% ---------- Plot ----------
fig = figure("Color","w","Units","centimeters","Position",[1 1 29.7 21.0]);
ax  = axes(fig); hold(ax,"on");

% ---- 1) Candidate density map (instead of scatter) ----
xb = linspace(xWin(1), xWin(2), nBx+1);
yb = linspace(yWin(1), yWin(2), nBy+1);

N = histcounts2(xAw, yAw, xb, yb);  % size: nBx x nBy

% Use log scale for dynamic range
Z = log10(N + 1);

% Make zeros transparent by alpha mask
A = ones(size(Z)) * densAlpha;
A(N <= densFloor) = 0;

% imagesc expects centres; plot as a raster covering bin area
xCent = (xb(1:end-1) + xb(2:end))/2;
yCent = (yb(1:end-1) + yb(2:end))/2;

hImg = imagesc(ax, xCent, yCent, Z');  % transpose to match axes
set(hImg, "AlphaData", A');           % transpose alpha too
set(ax, "YDir","normal");

% Colormap: low-saturation greys (Nature-like)
colormap(ax, flipud(gray(256)));

% ---- 2) Samples scatter (kept) ----
scatter(ax, x0w, y0w, msSample, ...
    "MarkerFaceColor", cSample, "MarkerEdgeColor", cEdge, ...
    "MarkerFaceAlpha", alphaSample, "LineWidth", 0.25);

% ---- 3) Pareto-optimal points ----
scatter(ax, xFront, yFront, msFront, ...
    "MarkerFaceColor", cPareto, "MarkerEdgeColor", cEdge, ...
    "MarkerFaceAlpha", 0.95, "LineWidth", 0.6);

% ---- 4) Pareto frontier line ----
plot(ax, xFront, yFront, "-", "Color", cPareto, "LineWidth", lwLine);

% Axes formatting
set(ax, "FontName", fontName, "FontSize", fsTick, "FontWeight","normal", ...
    "LineWidth", lwAx, "XColor","k", "YColor","k", ...
    "TickDir","out", "Box","off");

xlim(ax, xWin);
ylim(ax, yWin);

xlabel(ax, "CON^{-1}", "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");
ylabel(ax, "FE^{-1}",  "FontName",fontName, "FontSize",fsLabel, "FontWeight","bold", "Color","k");

% Legend (clean) – use dummy handles
h1 = scatter(nan,nan,msSample,"MarkerFaceColor",cSample,"MarkerEdgeColor",cEdge, ...
    "MarkerFaceAlpha",alphaSample,"LineWidth",0.25);
h2 = patch(nan,nan,[0.6 0.6 0.6],"EdgeColor","none","FaceAlpha",densAlpha); %#ok<NASGU>
h2 = plot(nan,nan,"s","MarkerFaceColor",[0.75 0.75 0.75],"MarkerEdgeColor","none","LineStyle","none");
h3 = scatter(nan,nan,msFront,"MarkerFaceColor",cPareto,"MarkerEdgeColor",cEdge, ...
    "MarkerFaceAlpha",0.95,"LineWidth",0.6);
h4 = plot(nan,nan,"-","Color",cPareto,"LineWidth",lwLine);

lg = legend(ax, [h1 h2 h3 h4], ...
    {"Samples", "GPR candidate density", "Pareto-optimal", "Pareto frontier"}, ...
    "FontName",fontName, "FontSize",16, "Box","off", "Location","northeast");
lg.ItemTokenSize = [18 8];

% ---------- Export ----------
pdfOut = fullfile(outDir, sprintf("pareto_CONinv_FEinv_%s_density_extendGPR.pdf", target));
pngOut = fullfile(outDir, sprintf("pareto_CONinv_FEinv_%s_density_extendGPR.png", target));

set(fig, "PaperUnits","centimeters");
set(fig, "PaperSize",[29.7 21.0]);
set(fig, "PaperPosition",[0 0 29.7 21.0]);

exportgraphics(fig, pdfOut, "ContentType","vector");
exportgraphics(fig, pngOut, "Resolution",600);

fprintf("Saved:\n  %s\n  %s\n", pdfOut, pngOut);

end

% ================= Pareto frontier for 2D minimisation =================
function [idxFront, xF, yF] = paretoFront2D(x, y)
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
