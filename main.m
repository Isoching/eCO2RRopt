%% ========= Single-objective 400(250) with full reporting =========
% this is the main script of bayes opt of eCO2R
% Targets: "FE" | "CON" | "JABS" | "SUM1" | "SUM2" | "WSUM"
% 250 -400 all tried, but stop at the best optimal point at 6.189
clearvars; clc; rng(1);

TARGET   = "SUM1";           % obj = FEz + CONz + JAz
dataFile = fullfile('dataset.xlsx');   % <-- change if needed
outDir   = 'fig_out_single';
if ~exist(outDir,'dir'), mkdir(outDir); end

% weights for WSUM (also used by SUM2 if you want consistent management)
wFE = 2; wCO = 1; wJA = 2;

%% 0) Load and clean
T = readtable(dataFile, 'VariableNamingRule','preserve', 'TextType','string');
required = {'H_E','sccm','W_E','Vc','a','Fa','FE','CON','CurrentDensity'};
T = renameToRequired(T, required);
assert(all(ismember(required, T.Properties.VariableNames)), ...
    'Missing required columns after header mapping.');
T = T(:, required);

for k = 1:width(T)
    if ~isnumeric(T.(k)), T.(k) = var2double(T.(k)); end
end
ok = all(isfinite(T{:,:}), 2);
T = T(ok, :);
if height(T) == 0, error('No valid rows after cleaning.'); end

%% 1) Predictors and responses
X   = T{:, {'H_E','sccm','W_E','Vc','a','Fa'}};
yFE = T.FE(:);
yCO = T.CON(:);
yJA = abs(T.CurrentDensity(:));   % absolute current density

%% 2) GP surrogates
gprOpts = {'KernelFunction','ardmatern52','Standardize',true};
mFE  = fitrgp(X, yFE, gprOpts{:});
mCO  = fitrgp(X, yCO, gprOpts{:});
mJA  = fitrgp(X, yJA, gprOpts{:});

%% 3) Bounds: engineering ∩ data
lb_data = min(X,[],1);
ub_data = max(X,[],1);
lb_eng  = [3,  2, 0.3, -3.2, 0.6, 0.5];
ub_eng  = [6, 12, 0.6, -2.8, 1.5, 4.5];

lb = max(lb_data, lb_eng);
ub = min(ub_data, ub_eng);

epsw = 1e-6;
for i = 1:numel(lb)
    if ~(lb(i) < ub(i))
        if lb(i) == ub(i)
            ub(i) = lb(i) + 1e-4;
        else
            error('Invalid bounds at dim %d', i);
        end
    end
    if ub(i) - lb(i) < epsw, ub(i) = lb(i) + 1e-4; end
end

%% 4) BO variables
vars = [ optimizableVariable('H_E', [lb(1) ub(1)], 'Type','real')
         optimizableVariable('sccm',[lb(2) ub(2)], 'Type','real')
         optimizableVariable('W_E', [lb(3) ub(3)], 'Type','real')
         optimizableVariable('Vc',  [lb(4) ub(4)], 'Type','real')
         optimizableVariable('a',   [lb(5) ub(5)], 'Type','real')
         optimizableVariable('Fa',  [lb(6) ub(6)], 'Type','real') ];

%% 5) Normalisation stats (z-score)
mu.FE = mean(yFE);  sg.FE = std(yFE);  if sg.FE==0, sg.FE=1; end
mu.CO = mean(yCO);  sg.CO = std(yCO);  if sg.CO==0, sg.CO=1; end
mu.JA = mean(yJA);  sg.JA = std(yJA);  if sg.JA==0, sg.JA=1; end
normZ = @(fe,co,ja) deal((fe-mu.FE)/sg.FE, (co-mu.CO)/sg.CO, (ja-mu.JA)/sg.JA);

%% 6) Objective switch
TARGET = upper(string(TARGET));
xvec   = @(z) [z.H_E, z.sccm, z.W_E, z.Vc, z.a, z.Fa];

switch TARGET
    case "FE"
        objFcn = @(z) -predict(mFE, xvec(z));
        ylab   = 'FE';
        mdlTarget = mFE;   yTarget = yFE;

    case "CON"
        objFcn = @(z) -predict(mCO, xvec(z));
        ylab   = 'Conversion';
        mdlTarget = mCO;  yTarget = yCO;

    case "JABS"
        objFcn = @(z) -predict(mJA, xvec(z));
        ylab   = '|J|';
        mdlTarget = mJA;  yTarget = yJA;

    case "SUM1"
        objFcn = @(z) -( sum1Score(predict(mFE,xvec(z)), predict(mCO,xvec(z)), predict(mJA,xvec(z)), normZ) );
        ylab   = 'FEz+CONz+JAz';
        mdlTarget = []; yTarget = [];

    case "SUM2"
        objFcn = @(z) -( sum2Score(predict(mFE,xvec(z)), predict(mCO,xvec(z)), predict(mJA,xvec(z)), normZ) );
        ylab   = '2FEz+CONz+2JAz';
        mdlTarget = []; yTarget = [];

    case "WSUM"
        objFcn = @(z) -( wsumScore(predict(mFE,xvec(z)), predict(mCO,xvec(z)), predict(mJA,xvec(z)), normZ, wFE, wCO, wJA) );
        ylab   = sprintf('WSUM[%g,%g,%g]', wFE, wCO, wJA);
        mdlTarget = []; yTarget = [];

    otherwise
        error('TARGET must be "FE","CON","JABS","SUM1","SUM2","WSUM".');
end

%% 7) Initial design (unique rows)
InitialX = unique(array2table(X, 'VariableNames', {'H_E','sccm','W_E','Vc','a','Fa'}));
inB = true(height(InitialX),1);
for i = 1:6
    xi = InitialX{:,i};
    inB = inB & xi >= lb(i) & xi <= ub(i);
end
InitialX = InitialX(inB,:);

%% 8) Run BO
results = bayesopt(objFcn, vars, ...
    'Verbose', 1, ...
    'IsObjectiveDeterministic', true, ...
    'AcquisitionFunctionName', 'expected-improvement-plus', ...
    'InitialX', InitialX, ...
    'MaxObjectiveEvaluations',400, ...
    'PlotFcn', {@plotMinObjective, @plotObjectiveModel}, ...
    'UseParallel', false);

save(fullfile(outDir, sprintf('bo_results_%s.mat', TARGET)), 'results');
best  = results.XAtMinObjective;
xbest = [best.H_E, best.sccm, best.W_E, best.Vc, best.a, best.Fa];

%% 9) Predict all outputs at optimum
FE_best = predict(mFE, xbest);
CO_best = predict(mCO, xbest);
JA_best = predict(mJA, xbest);

ResultRow = table(best.H_E, best.sccm, best.W_E, best.Vc, best.a, best.Fa, ...
                  FE_best, CO_best, JA_best, ...
    'VariableNames', {'H_E','sccm','W_E','Vc','a','Fa','FE','CON','CurrentDensity'});
disp('==== Full result at the selected optimum ====');
disp(ResultRow);
writetable(ResultRow, fullfile(outDir, sprintf('single_obj_%s_best.csv', TARGET)));

%% 10) 5-fold CV parity and metrics
[yp_FE, R2_FE, RMSE_FE, MAE_FE] = kfoldParityAll(X, yFE, gprOpts);
[yp_CO, R2_CO, RMSE_CO, MAE_CO] = kfoldParityAll(X, yCO, gprOpts);
[yp_JA, R2_JA, RMSE_JA, MAE_JA] = kfoldParityAll(X, yJA, gprOpts);

metricsTbl = table( ...
    ["FE";"CON";"|J|"], ...
    [R2_FE;R2_CO;R2_JA], ...
    [RMSE_FE;RMSE_CO;RMSE_JA], ...
    [MAE_FE;MAE_CO;MAE_JA], ...
    'VariableNames', {'Objective','R2','RMSE','MAE'});
writetable(metricsTbl, fullfile(outDir, sprintf('single_obj_%s_metrics.csv', TARGET)));

%% 11) Local robustness near optimum
rng(7); N = 2000;
span = ub - lb;
pert = 0.02*span;                         % 2% perturbation
Xmc  = repmat(xbest, N, 1) + randn(N, numel(xbest)).*pert;
Xmc  = min(max(Xmc, lb), ub);

switch TARGET
    case "FE",   Score_mc = predict(mFE, Xmc);
    case "CON",  Score_mc = predict(mCO, Xmc);
    case "JABS", Score_mc = predict(mJA, Xmc);
    case "SUM1"
        fe = predict(mFE,Xmc); co = predict(mCO,Xmc); ja = predict(mJA,Xmc);
        Score_mc = sum1Score(fe,co,ja,normZ);
    case "SUM2"
        fe = predict(mFE,Xmc); co = predict(mCO,Xmc); ja = predict(mJA,Xmc);
        Score_mc = sum2Score(fe,co,ja,normZ);
    case "WSUM"
        fe = predict(mFE,Xmc); co = predict(mCO,Xmc); ja = predict(mJA,Xmc);
        Score_mc = wsumScore(fe,co,ja,normZ,wFE,wCO,wJA);
end

%% 12) PD over Fa (using BO optimum as anchor)
Ngrid  = 200;
faGrid = linspace(lb(6), ub(6), Ngrid)';

x_anchor = xbest;
x_anchor(6) = NaN;

[FE_mu, FE_lo, FE_hi, FE_tp_idx] = pd1D_Fa(mFE, faGrid, x_anchor);
[CO_mu, CO_lo, CO_hi, CO_tp_idx] = pd1D_Fa(mCO, faGrid, x_anchor);

fa_raw = X(:,6);
fe_raw = yFE;
co_raw = yCO;

%% 13) Save plotting payload for a standalone plotting script
payload = struct();
payload.TARGET = TARGET;
payload.ylab   = ylab;
payload.outDir = outDir;

payload.X      = X;
payload.yFE    = yFE; payload.yCO = yCO; payload.yJA = yJA;

payload.yp_FE  = yp_FE; payload.R2_FE = R2_FE; payload.RMSE_FE = RMSE_FE; payload.MAE_FE = MAE_FE;
payload.yp_CO  = yp_CO; payload.R2_CO = R2_CO; payload.RMSE_CO = RMSE_CO; payload.MAE_CO = MAE_CO;
payload.yp_JA  = yp_JA; payload.R2_JA = R2_JA; payload.RMSE_JA = RMSE_JA; payload.MAE_JA = MAE_JA;

payload.Score_mc = Score_mc;

payload.lb = lb; payload.ub = ub;
payload.xbest = xbest;
payload.ResultRow = ResultRow;

payload.faGrid = faGrid;
payload.FE_mu = FE_mu; payload.FE_lo = FE_lo; payload.FE_hi = FE_hi; payload.FE_tp_idx = FE_tp_idx;
payload.CO_mu = CO_mu; payload.CO_lo = CO_lo; payload.CO_hi = CO_hi; payload.CO_tp_idx = CO_tp_idx;
payload.fa_raw = fa_raw; payload.fe_raw = fe_raw; payload.co_raw = co_raw;

% Plotting style defaults (single-column friendly)
payload.paletteHex = ["#1B9E77","#D95F02","#7570B3","#E7298A", ...
                      "#66A61E","#E6AB02","#A6761D","#666666"];
payload.optsFig = struct();
payload.optsFig.outDir    = outDir;
payload.optsFig.width_cm  = 8.6;
payload.optsFig.height_cm = 8.6;
payload.optsFig.dpi       = 600;
payload.optsFig.font      = 'Arial';
payload.optsFig.fontSize  = 8;
payload.optsFig.lw        = 0.8;
payload.optsFig.ms        = 6;

save(fullfile(outDir, sprintf('plot_payload_%s.mat', TARGET)), 'payload');
%采样补足新的点
save(fullfile(outDir, sprintf('gpr_models_%s.mat', TARGET)), 'mFE','mCO','lb','ub');

disp('==== BO finished. Plot payload saved. ====');
disp(fullfile(outDir, sprintf('plot_payload_%s.mat', TARGET)));

%% ===== helper functions =====
function s = sum1Score(fe,co,ja,normZ)
    [fez,coz,jaz] = normZ(fe,co,ja);
    s = fez + coz + jaz;
end
function s = sum2Score(fe,co,ja,normZ)
    [fez,coz,jaz] = normZ(fe,co,ja);
    s = 2*fez + 1*coz + 2*jaz;
end
function s = wsumScore(fe,co,ja,normZ,wFE,wCO,wJA)
    [fez,coz,jaz] = normZ(fe,co,ja);
    s = wFE*fez + wCO*coz + wJA*jaz;
end

function [yp, R2, RMSE, MAE] = kfoldParityAll(X, y, gprOpts)
    cvp = cvpartition(numel(y),'KFold',5);
    yp = zeros(size(y));
    for k = 1:cvp.NumTestSets
        tr = training(cvp,k); te = test(cvp,k);
        m  = fitrgp(X(tr,:), y(tr), gprOpts{:});
        yp(te) = predict(m, X(te,:));
    end
    R2   = 1 - sum((y-yp).^2)/sum((y-mean(y)).^2);
    RMSE = sqrt(mean((y-yp).^2));
    MAE  = mean(abs(y-yp));
end

function T = renameToRequired(T, required)
    raw = T.Properties.VariableNames;
    canon = lower(regexprep(strrep(strrep(raw,'-','_'),' ','_'), '[^\w]',''));
    dict = containers.Map;
    dict('h_e')='H_E'; dict('sccm')='sccm'; dict('w_e')='W_E'; dict('vc')='Vc';
    dict('a')='a'; dict('fa')='Fa'; dict('fe')='FE'; dict('con')='CON';
    dict('currentdensity')='CurrentDensity';
    dict('current_density')='CurrentDensity';
    dict('currentdensigy')='CurrentDensity';
    dict('conversion')='CON'; dict('faradicefficiency')='FE';
    newNames = raw;
    for i=1:numel(raw)
        key = canon{i};
        if isKey(dict,key), newNames{i} = dict(key); end
    end
    [~,~,ic] = unique(newNames,'stable');
    if numel(unique(ic)) < numel(ic)
        for i=1:numel(newNames)
            dupIdx = find(strcmp(newNames{i}, newNames));
            for j = 2:numel(dupIdx)
                newNames{dupIdx(j)} = sprintf('%s_%d', newNames{dupIdx(j)}, j);
            end
        end
    end
    T.Properties.VariableNames = newNames;
end

function v = var2double(col)
    if isstring(col) || ischar(col) || iscellstr(col)
        v = str2double(col);
    elseif iscell(col)
        v = nan(size(col));
        for i=1:numel(col), v(i) = str2double(string(col{i})); end
    else
        try, v = double(col); catch, v = nan(size(col)); end
    end
end

function [mu, lo, hi, tp_idx] = pd1D_Fa(mdl, faGrid, x_anchor)
    N = numel(faGrid);
    Xs = repmat(x_anchor, N, 1);
    Xs(:,6) = faGrid;

    [mu, sd] = predict(mdl, Xs);
    lo = mu - 1.96*sd;
    hi = mu + 1.96*sd;

    dmu = gradient(mu, faGrid);
    sgn = sign(dmu);
    zc  = find(diff(sgn) ~= 0);

    tp_idx = [];
    for k = 1:numel(zc)
        i0 = max(1, zc(k)-2); i1 = min(N, zc(k)+2);
        xw = faGrid(i0:i1); yw = mu(i0:i1);
        if numel(xw) >= 3
            p = polyfit(xw, yw, 2);
            if p(1) ~= 0
                xpeak = -p(2)/(2*p(1));
                [~, idx] = min(abs(faGrid - xpeak));
                tp_idx(end+1,1) = idx; %#ok<AGROW>
            end
        end
    end
    tp_idx = unique(tp_idx);
end
