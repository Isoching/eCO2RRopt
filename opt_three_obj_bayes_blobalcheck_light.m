%% ========== Three-objective BO + Global Check (light, R2021b-safe) ==========
% File: opt_three_obj_bayes_globalcheck_light.m
% Weighted score S_w = wFE*FE_n + wCO*CON_n + wJA*|J|_n  (default 2:1:2, range 0–5)

clear; clc;
rng(1);
dataFile = 'dataset.xlsx';
outDir   = 'fig_out_globalcheck_light';
if ~exist(outDir,'dir'), mkdir(outDir); end

%% ===== User settings =====
wFE = 1; wCO = 1; wJA = 1;  % weights 2:1:2
scoreLabel = sprintf('Weighted score (%d*FE_n + %d*CON_n + %d*|J|_n)', wFE, wCO, wJA);

% Smaller test sizes
acqList = ["expected-improvement-plus","lower-confidence-bound"]; % 仅两种采集函数
seeds   = 1:4;           % fewer restarts
maxEvals = 60;           % fewer BO evaluations

N_sobol = 20000;         % surrogate global samples
K_keep  = 100;           % local refinements

%% 0) Load & clean
T = readtable(dataFile, 'VariableNamingRule','preserve', 'TextType','string');

required = {'H_E','sccm','W_E','Vc','a','Fa','FE','CON','CurrentDensity'};
T = renameToRequired(T, required);
assert(all(ismember(required, T.Properties.VariableNames)), ...
    'Missing required columns after header mapping.');
T = T(:, required);

% 将可能的字符串列转为 double；绝不使用单下标
for k = 1:width(T)
    vname = T.Properties.VariableNames{k};
    if ~isnumeric(T.(vname))
        T.(vname) = var2double(T.(vname));
    end
end
% 删除含 NaN 的行
ok = all(isfinite(T{:,:}), 2);
T = T(ok, :);
if height(T)==0
    error('No valid rows after cleaning.');
end

%% 1) X and responses（使用花括号或双下标）
X   = T{:, {'H_E','sccm','W_E','Vc','a','Fa'}};
yFE = T.FE(:);
yCO = T.CON(:);
yJA = abs(T.CurrentDensity(:));

%% 2) GPR surrogates
gprOpts = {'KernelFunction','ardmatern52','Standardize',true};
mFE = fitrgp(X, yFE, gprOpts{:});
mCO = fitrgp(X, yCO, gprOpts{:});
mJA = fitrgp(X, yJA, gprOpts{:});

%% 3) Scaling
sFE = [min(yFE) max(yFE)];
sCO = [min(yCO) max(yCO)];
sJA = [min(yJA) max(yJA)];
norm01 = @(y,s) max(0, min(1, (y - s(1)) / max(1e-12, s(2)-s(1))));

%% 4) Bounds (engineering ∩ data)
lb_data = min(X,[],1);  ub_data = max(X,[],1);
lb_eng  = [3,  2, 0.3, -3.2, 0.6, 0.5];
ub_eng  = [6, 12, 0.6, -2.8, 1.5, 4.5];
lb = max(lb_data, lb_eng);
ub = min(ub_data, ub_eng);

vars = [ optimizableVariable('H_E', [lb(1) ub(1)] )
         optimizableVariable('sccm',[lb(2) ub(2)] )
         optimizableVariable('W_E', [lb(3) ub(3)] )
         optimizableVariable('Vc',  [lb(4) ub(4)] )
         optimizableVariable('a',   [lb(5) ub(5)] )
         optimizableVariable('Fa',  [lb(6) ub(6)] ) ];

%% 5) Negative objective for bayesopt
objFcn = @(z) threeObjNegWeighted(z, mFE, mCO, mJA, sFE, sCO, sJA, wFE, wCO, wJA);

% Warm-start: historic + small Sobol cover
InitialX_hist = array2table(unique(X,'rows'), 'VariableNames', {'H_E','sccm','W_E','Vc','a','Fa'});
p = sobolset(6,'Skip',1e3,'Leap',1e2);
U = net(p, 40);
Xs = lb + U.*(ub - lb);
SobolX = array2table(Xs, 'VariableNames', {'H_E','sccm','W_E','Vc','a','Fa'});

% 不能用单下标；用 vertcat + unique rows
InitialX = [InitialX_hist; SobolX];
InitialX = unique(InitialX, 'rows');

%% 6) Multi-start BO (small)
BOsum = multistart_bayesopt(objFcn, vars, InitialX, maxEvals, acqList, seeds);

% 这里 BOsum 是扁平化后的表（不含嵌套），可直接用双下标取值
[~,ixBO] = min(BOsum.MinObj);
bestStruct_BO = table2struct(BOsum(ixBO, {'H_E','sccm','W_E','Vc','a','Fa'}));
xbest_bo = [bestStruct_BO.H_E, bestStruct_BO.sccm, bestStruct_BO.W_E, ...
            bestStruct_BO.Vc, bestStruct_BO.a, bestStruct_BO.Fa];

[FE_bo, CO_bo, JA_bo, S_bo] = evalWeighted(mFE,mCO,mJA, xbest_bo, sFE,sCO,sJA, norm01, wFE,wCO,wJA);

%% 7) Surrogate global sweep + local refine (small)
scoreFcnNeg = @(xrow) - evalWeightedFast(mFE,mCO,mJA, xrow, sFE,sCO,sJA, wFE,wCO,wJA);
[x_gs, f_gs, topK] = surrogate_global_refine(scoreFcnNeg, lb, ub, K_keep, N_sobol);
S_gs = -f_gs;
[FE_gs, CO_gs, JA_gs, ~] = evalWeighted(mFE,mCO,mJA, x_gs, sFE,sCO,sJA, norm01, wFE,wCO,wJA);

%% 8) Robustness (±2%) for BOTH
rng(7); Nmc = 1000; pert = 0.02*(ub - lb);

Xmc_bo = repmat(xbest_bo, Nmc, 1) + randn(Nmc,6).*pert;
Xmc_bo = min(max(Xmc_bo, lb), ub);
Score_mc_bo = evalWeightedVec(mFE,mCO,mJA, Xmc_bo, sFE,sCO,sJA, norm01, wFE,wCO,wJA);

Xmc_gs = repmat(x_gs, Nmc, 1) + randn(Nmc,6).*pert;
Xmc_gs = min(max(Xmc_gs, lb), ub);
Score_mc_gs = evalWeightedVec(mFE,mCO,mJA, Xmc_gs, sFE,sCO,sJA, norm01, wFE,wCO,wJA);

%% 9) CV metrics (for record)
[yp_FE, R2_FE, RMSE_FE, MAE_FE] = kfoldParity(X, yFE, gprOpts);
[yp_CO, R2_CO, RMSE_CO, MAE_CO] = kfoldParity(X, yCO, gprOpts);
[yp_JA, R2_JA, RMSE_JA, MAE_JA] = kfoldParity(X, yJA, gprOpts);

%% 10) Reporting
BO_row = table("BO-best", FE_bo, CO_bo, JA_bo, S_bo, ...
    xbest_bo(1), xbest_bo(2), xbest_bo(3), xbest_bo(4), xbest_bo(5), xbest_bo(6), ...
    'VariableNames', {'Source','FE','CON','Jabs','WeightedScore', 'H_E','sccm','W_E','Vc','a','Fa'});

GS_row = table("GlobalScan-best", FE_gs, CO_gs, JA_gs, S_gs, ...
    x_gs(1), x_gs(2), x_gs(3), x_gs(4), x_gs(5), x_gs(6), ...
    'VariableNames', {'Source','FE','CON','Jabs','WeightedScore', 'H_E','sccm','W_E','Vc','a','Fa'});

CompareTbl = [BO_row; GS_row];
disp('==== Comparison: BO vs Surrogate Global Scan (weighted score) ====');
disp(CompareTbl);
writetable(CompareTbl, fullfile(outDir, 'compare_BO_vs_GlobalScan_light.csv'));

metricsTbl = table( ...
    ["FE";"CON";"|J|"], ...
    [R2_FE;R2_CO;R2_JA], ...
    [RMSE_FE;RMSE_CO;RMSE_JA], ...
    [MAE_FE;MAE_CO;MAE_JA], ...
    'VariableNames', {'Objective','R2','RMSE','MAE'});
writetable(metricsTbl, fullfile(outDir,'three_obj_metrics_light.csv'));

%% 11) Plots (parity + robustness overlap)
try
    paletteHex = ["#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02","#A6761D","#666666"];
    optsFig = struct('outDir',outDir,'width_cm',8.6,'height_cm',7.0,'dpi',1200, ...
                     'font','Arial','fontSize',6,'ms',8,'lw',1.2,'tightInset',true, ...
                     'panel2x2_w_cm',18,'panel2x2_h_cm',14);
    nature_plots( ...
        yFE, yp_FE, R2_FE, RMSE_FE, ...
        yCO, yp_CO, R2_CO, RMSE_CO, ...
        yJA, yp_JA, R2_JA, RMSE_JA, ...
        Score_mc_bo, paletteHex, optsFig);
catch ME
    warning('nature_plots.m not found or failed; skipping Nature-style figure.\n%s', ME.message);
end

figure('Color','w');
h1 = histogram(Score_mc_bo, 36, 'FaceAlpha',0.6, 'EdgeColor','none'); hold on;
h2 = histogram(Score_mc_gs, 36, 'FaceAlpha',0.6, 'EdgeColor','none');
h1.FaceColor = [0.10 0.45 0.75]; % muted blue
h2.FaceColor = [0.85 0.37 0.01]; % terracotta
xlabel([scoreLabel, ' under ±2% perturbations']);
ylabel('Count'); grid on; box on;
title('Robustness: BO-best vs GlobalScan-best');
legend({'BO-best','GlobalScan-best'}, 'Location','best');
print(fullfile(outDir,'robustness_BO_vs_GlobalScan_light.tif'),'-dtiff','-r600');

disp(['All outputs saved to: ', outDir]);

%% ================== Helper functions ==================
function f = threeObjNegWeighted(z, mFE, mCO, mJA, sFE, sCO, sJA, wFE, wCO, wJA)
    x = [z.H_E, z.sccm, z.W_E, z.Vc, z.a, z.Fa];
    FEp = predict(mFE, x);
    COp = predict(mCO, x);
    JAp = predict(mJA, x);
    norm01 = @(y,s) max(0, min(1, (y - s(1)) / max(1e-12, s(2)-s(1))));
    FEpn = norm01(FEp, sFE);
    COpn = norm01(COp, sCO);
    JApn = norm01(JAp, sJA);
    scoreWeighted = wFE*FEpn + wCO*COpn + wJA*JApn;
    f = -scoreWeighted; % bayesopt minimises
end

function [FEv, COv, JAv, Sv] = evalWeighted(mFE,mCO,mJA, xrow, sFE,sCO,sJA, norm01, wFE,wCO,wJA)
    FEv = predict(mFE, xrow);
    COv = predict(mCO, xrow);
    JAv = predict(mJA, xrow);
    FEpn = norm01(FEv, sFE);
    COpn = norm01(COv, sCO);
    JApn = norm01(JAv, sJA);
    Sv   = wFE*FEpn + wCO*COpn + wJA*JApn;
end

function Svec = evalWeightedVec(mFE,mCO,mJA, Xrows, sFE,sCO,sJA, norm01, wFE,wCO,wJA)
    FEv = predict(mFE, Xrows);
    COv = predict(mCO, Xrows);
    JAv = predict(mJA, Xrows);
    FEpn = norm01(FEv, sFE);
    COpn = norm01(COv, sCO);
    JApn = norm01(JAv, sJA);
    Svec = wFE*FEpn + wCO*COpn + wJA*JApn;
end

function Sw = evalWeightedFast(mFE,mCO,mJA, xrow, sFE,sCO,sJA, wFE,wCO,wJA)
    FEv = predict(mFE, xrow);
    COv = predict(mCO, xrow);
    JAv = predict(mJA, xrow);
    FEpn = max(0,min(1,(FEv - sFE(1))/max(1e-12,sFE(2)-sFE(1))));
    COpn = max(0,min(1,(COv - sCO(1))/max(1e-12,sCO(2)-sCO(1))));
    JApn = max(0,min(1,(JAv - sJA(1))/max(1e-12,sJA(2)-sJA(1))));
    Sw   = wFE*FEpn + wCO*COpn + wJA*JApn;
end

function BOsumFlat = multistart_bayesopt(objFcn, vars, InitialX, maxEvals, acqList, seeds)
    if nargin<5 || isempty(acqList)
        acqList = ["expected-improvement-plus","expected-improvement","lower-confidence-bound","probability-of-improvement"];
    end
    if nargin<6 || isempty(seeds)
        seeds = 1:4;
    end

    rows = cell(0,9); % Acquisition, Seed, MinObj, H_E, sccm, W_E, Vc, a, Fa

    for a = 1:numel(acqList)
        for s = 1:numel(seeds)
            rng(seeds(s));
            % LCB 才加 ExplorationRatio，其他采集函数不要带这个参数
            if strcmp(acqList(a), "lower-confidence-bound")
                results = bayesopt(objFcn, vars, ...
                    'Verbose', 0, ...
                    'IsObjectiveDeterministic', true, ...
                    'AcquisitionFunctionName', acqList(a), ...
                    'ExplorationRatio', 0.5, ...
                    'InitialX', InitialX, ...
                    'MaxObjectiveEvaluations', maxEvals, ...
                    'UseParallel', false);
            else
                results = bayesopt(objFcn, vars, ...
                    'Verbose', 0, ...
                    'IsObjectiveDeterministic', true, ...
                    'AcquisitionFunctionName', acqList(a), ...
                    'InitialX', InitialX, ...
                    'MaxObjectiveEvaluations', maxEvals, ...
                    'UseParallel', false);
            end

            best = results.XAtMinObjective;
            fmin = results.MinObjective;

            rows(end+1,:) = {char(acqList(a)), seeds(s), fmin, ...
                best.H_E, best.sccm, best.W_E, best.Vc, best.a, best.Fa}; %#ok<AGROW>
        end
    end

    % 扁平化表（不含嵌套列），可直接写 CSV
    BOsumFlat = cell2table(rows, ...
        'VariableNames', {'Acquisition','Seed','MinObj','H_E','sccm','W_E','Vc','a','Fa'});

    % 保存 CSV
    writetable(BOsumFlat, fullfile('fig_out_globalcheck_light','BO_multistart_summary_light.csv'));
end

function [xBest, fBest, topK] = surrogate_global_refine(scoreFcnNeg, lb, ub, K, N)
    D = numel(lb);
    p = sobolset(D,'Skip',1e3,'Leap',1e2);
    U = net(p, N);
    X = bsxfun(@plus, lb, bsxfun(@times, U, (ub - lb)));
    f = zeros(N,1);
    for i=1:N
        f(i) = scoreFcnNeg(X(i,:));
    end
    [~,ord] = mink(f, K);
    topK.X = X(ord,:);
    topK.f = f(ord);
    opts = optimoptions('fmincon','Display','none','MaxIterations',300,'StepTolerance',1e-8);
    xBest = topK.X(1,:);
    fBest = topK.f(1);
    for i=1:K
        try
            [xloc,floc] = fmincon(@(x) scoreFcnNeg(x), topK.X(i,:), [],[],[],[], lb, ub, [], opts);
            if floc < fBest
                fBest = floc;
                xBest = xloc;
            end
        catch
            % skip failed local solves
        end
    end
end

function [yp, R2, RMSE, MAE] = kfoldParity(X, y, gprOpts)
    cvp = cvpartition(numel(y),'KFold',5);
    yp = zeros(size(y));
    for k = 1:cvp.NumTestSets
        tr = training(cvp,k);
        te = test(cvp,k);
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
    dict('currentdensity')='CurrentDensity'; dict('current_density')='CurrentDensity';
    dict('currentdensigy')='CurrentDensity'; dict('conversion')='CON';
    dict('faradicefficiency')='FE'; dict('faradaicefficiency')='FE'; dict('we')='W_E';
    newNames = raw;
    for i=1:numel(raw)
        key = canon{i};
        if isKey(dict,key)
            newNames{i} = dict(key);
        end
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
        for i=1:numel(col)
            v(i) = str2double(string(col{i}));
        end
    else
        try
            v = double(col);
        catch
            v = nan(size(col));
        end
    end
end
