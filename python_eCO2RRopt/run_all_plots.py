import os
import numpy as np
import pandas as pd
import pickle
from utils import rename_to_required, var2double, fit_gpr
from plots import plot_pareto_inv, plot_robustness_hist
from opt_three_obj import surrogate_global_refine

# Load payload and data
outDir = 'fig_out_single_py'
with open(os.path.join(outDir, 'plot_payload_SUM1.pkl'),'rb') as f:
    payload = pickle.load(f)

# Refit GPRs to ensure availability
# locate dataset.xlsx in current or parent directory
dataFile = 'dataset.xlsx' if os.path.exists('dataset.xlsx') else os.path.join('..','dataset.xlsx')
T = pd.read_excel(dataFile, engine='openpyxl')
required = ['H_E','sccm','W_E','Vc','a','Fa','FE','CON','CurrentDensity']
T = rename_to_required(T, required)
for k in T.columns:
    if not np.issubdtype(T[k].dtype, np.number):
        T[k] = var2double(T[k])
T = T.dropna()
X = T[['H_E','sccm','W_E','Vc','a','Fa']].to_numpy()
yFE = T['FE'].to_numpy().astype(float)
yCO = T['CON'].to_numpy().astype(float)
yJA = np.abs(T['CurrentDensity'].to_numpy().astype(float))

mFE = fit_gpr(X, yFE)
mCO = fit_gpr(X, yCO)
mJA = fit_gpr(X, yJA)

# Pareto sampling (surrogate)
lb = payload['lb']
ub = payload['ub']
CON_IS_FRACTION = False
xWin = [0,0.5]
yWin = [0,0.15]

rng = np.random.default_rng(13)
Nsamp0 = 5000
maxRounds = 5
Xadd_all = []
FE_add_all = []
CO_add_all = []
for r in range(1, maxRounds+1):
    Nsamp = Nsamp0 * (2**(r-1))
    U = rng.random((Nsamp, len(lb)))
    Xs = lb + U * (ub - lb)
    FEp = mFE.predict(Xs)
    COp = mCO.predict(Xs)
    if CON_IS_FRACTION:
        COp = 100*COp
    ok = np.isfinite(FEp) & np.isfinite(COp) & (FEp>0) & (COp>0)
    FEp = FEp[ok]; COp = COp[ok]; Xs = Xs[ok]
    xS = 1.0 / COp
    yS = 1.0 / FEp
    inWin = (xS >= xWin[0]) & (xS <= xWin[1]) & (yS >= yWin[0]) & (yS <= yWin[1])
    FEp = FEp[inWin]; COp = COp[inWin]; Xs = Xs[inWin]
    Xadd_all.append(Xs); FE_add_all.append(FEp); CO_add_all.append(COp)

if len(Xadd_all) > 0:
    Xadd_all = np.vstack(Xadd_all)
    FE_add_all = np.hstack(FE_add_all)
    CO_add_all = np.hstack(CO_add_all)
else:
    Xadd_all = np.empty((0,6)); FE_add_all = np.array([]); CO_add_all = np.array([])

# original samples
FE0 = payload['yFE']
CON0 = payload['yCO']
if CON_IS_FRACTION:
    CON0 = 100*CON0
ok0 = np.isfinite(FE0) & np.isfinite(CON0) & (FE0>0) & (CON0>0)
FE0 = FE0[ok0]; CON0 = CON0[ok0]
x0 = 1.0/CON0; y0 = 1.0/FE0
xA = 1.0/CO_add_all if len(CO_add_all)>0 else np.array([])
yA = 1.0/FE_add_all if len(FE_add_all)>0 else np.array([])

# Pareto front computation
def pareto_front_2d(x, y):
    n = x.size
    idx = np.arange(n)
    ord_idx = np.lexsort((y, x))
    xS = x[ord_idx]; yS = y[ord_idx]; idxS = idx[ord_idx]
    keep = []
    ybest = np.inf
    for k in range(len(xS)):
        if yS[k] < ybest:
            keep.append(idxS[k])
            ybest = yS[k]
    xF = x[keep]; yF = y[keep]
    return keep, xF, yF

xAll = np.concatenate([x0, xA]) if xA.size>0 else x0
yAll = np.concatenate([y0, yA]) if yA.size>0 else y0
idxFront, xFront, yFront = pareto_front_2d(xAll, yAll)

# Save pareto plot
plot_pareto_inv(x0, y0, xA, yA, xFront, yFront, outDir, 'SUM1')

# Robustness: BO-best from payload
Score_mc_bo = payload['Score_mc']

# Global surrogate refine (weighted score using min/max normalization)
sFE = [np.min(yFE), np.max(yFE)]; sCO = [np.min(yCO), np.max(yCO)]; sJA = [np.min(yJA), np.max(yJA)]

def norm01_arr(y, s):
    return np.clip((y - s[0]) / max(1e-12, s[1]-s[0]), 0, 1)

def score_weighted_neg(xrow):
    xrow = np.asarray(xrow).reshape(1,-1)
    FEv = mFE.predict(xrow)[0]
    COv = mCO.predict(xrow)[0]
    JAv = mJA.predict(xrow)[0]
    FEpn = norm01_arr(FEv, sFE); COpn = norm01_arr(COv, sCO); JApn = norm01_arr(JAv, sJA)
    return -(2*FEpn + 1*COpn + 2*JApn)

x_gs, f_gs, topK = surrogate_global_refine(score_weighted_neg, lb, ub, K=100, N=20000)

# robustness around x_gs
rng = np.random.default_rng(7)
Nmc = 1000
pert = 0.02 * (ub - lb)
Xmc_gs = np.tile(x_gs, (Nmc,1)) + rng.standard_normal((Nmc, len(lb))) * pert
Xmc_gs = np.minimum(np.maximum(Xmc_gs, lb), ub)
FEv = mFE.predict(Xmc_gs); COv = mCO.predict(Xmc_gs); JAv = mJA.predict(Xmc_gs)
FEpn = norm01_arr(FEv, sFE); COpn = norm01_arr(COv, sCO); JApn = norm01_arr(JAv, sJA)
Score_mc_gs = 2*FEpn + 1*COpn + 2*JApn

# Plot robustness hist
plot_robustness_hist(Score_mc_bo, Score_mc_gs, outDir)

print('Pareto and robustness plots saved to', outDir)
