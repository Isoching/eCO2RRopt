import os
import numpy as np
import pandas as pd
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel, WhiteKernel
from skopt import gp_minimize
from skopt.space import Real
from skopt.utils import use_named_args
from utils import rename_to_required, var2double, fit_gpr, kfold_parity_all, pd1D_Fa
from plots import parity_triptych, plot_bo_convergence, plot_pareto_inv, plot_pd_fa, plot_robustness_hist
from opt_three_obj import eval_weighted, surrogate_global_refine

# Main translation of main.m
if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('--target', default='SUM1', help='TARGET to optimise (FE,CON,JABS,SUM1,SUM2,WSUM)')
    p.add_argument('--n_calls', type=int, default=120, help='Number of BO calls')
    p.add_argument('--gpr_restarts', type=int, default=10, help='GPR n_restarts_optimizer')
    args = p.parse_args()
    TARGET = args.target
    dataFile = os.path.join('..','dataset.xlsx') if not os.path.exists('dataset.xlsx') else 'dataset.xlsx'
    outDir = 'fig_out_single_py'
    os.makedirs(outDir, exist_ok=True)

    wFE=2; wCO=1; wJA=2

    # 0) Load and clean
    T = pd.read_excel(dataFile, engine='openpyxl')
    required = ['H_E','sccm','W_E','Vc','a','Fa','FE','CON','CurrentDensity']
    T = rename_to_required(T, required)
    for k in T.columns:
        if not np.issubdtype(T[k].dtype, np.number):
            T[k] = var2double(T[k])
    T = T.dropna()
    if T.shape[0]==0:
        raise RuntimeError('No valid rows after cleaning')

    # 1) Predictors and responses
    X = T[['H_E','sccm','W_E','Vc','a','Fa']].to_numpy()
    yFE = T['FE'].to_numpy().astype(float)
    yCO = T['CON'].to_numpy().astype(float)
    yJA = np.abs(T['CurrentDensity'].to_numpy().astype(float))

    # 2) GP surrogates
    mFE = fit_gpr(X, yFE, n_restarts_optimizer=args.gpr_restarts, random_state=1)
    mCO = fit_gpr(X, yCO, n_restarts_optimizer=args.gpr_restarts, random_state=1)
    mJA = fit_gpr(X, yJA, n_restarts_optimizer=args.gpr_restarts, random_state=1)

    # 3) Bounds
    lb_data = X.min(axis=0); ub_data = X.max(axis=0)
    lb_eng = np.array([3,2,0.3,-3.2,0.6,0.5]); ub_eng = np.array([6,12,0.6,-2.8,1.5,4.5])
    lb = np.maximum(lb_data, lb_eng); ub = np.minimum(ub_data, ub_eng)
    epsw = 1e-6
    for i in range(len(lb)):
        if not (lb[i] < ub[i]):
            if lb[i]==ub[i]: ub[i]=lb[i]+1e-4
            else: raise RuntimeError('Invalid bounds')
        if ub[i]-lb[i] < epsw: ub[i]=lb[i]+1e-4

    # 5) Normalisation stats
    mu = {'FE':np.mean(yFE), 'CO':np.mean(yCO), 'JA':np.mean(yJA)}
    sg = {'FE':np.std(yFE) if np.std(yFE)!=0 else 1.0, 'CO':np.std(yCO) if np.std(yCO)!=0 else 1.0, 'JA':np.std(yJA) if np.std(yJA)!=0 else 1.0}
    def normZ(fe,co,ja):
        return (fe-mu['FE'])/sg['FE'], (co-mu['CO'])/sg['CO'], (ja-mu['JA'])/sg['JA']

    # Build objective based on TARGET
    TARGET = TARGET.upper()
    def xvec(z):
        return np.array([z[0], z[1], z[2], z[3], z[4], z[5]])

    if TARGET == 'SUM1':
        def score_sum1(xarr):
            fe = mFE.predict(xarr.reshape(1,-1))[0]
            co = mCO.predict(xarr.reshape(1,-1))[0]
            ja = mJA.predict(xarr.reshape(1,-1))[0]
            fez,coz,jaz = normZ(fe,co,ja)
            return -(fez + coz + jaz)
        obj = score_sum1
    else:
        raise NotImplementedError('Only SUM1 implemented in this conversion')

    # 7) InitialX (unique rows within bounds)
    InitialX = np.unique(X, axis=0)
    inB = np.all((InitialX >= lb) & (InitialX <= ub), axis=1)
    InitialX = InitialX[inB]

    # 8) Run BO using skopt
    space = [Real(lb[i], ub[i], name=name) for i,name in enumerate(['H_E','sccm','W_E','Vc','a','Fa'])]
    @use_named_args(space)
    def objective(**params):
        x = np.array([params['H_E'], params['sccm'], params['W_E'], params['Vc'], params['a'], params['Fa']])
        return obj(x)

    # use gp_minimize
    n_calls = args.n_calls
    n_initial = min(20, InitialX.shape[0])
    x0 = InitialX[:n_initial].tolist() if InitialX.shape[0] > 0 else None
    res = gp_minimize(objective, space, n_calls=n_calls, x0=x0, n_initial_points=n_initial, random_state=1, verbose=True)
    best = res.x
    xbest = np.array(best)

    # 9) Predict outputs at optimum
    FE_best = mFE.predict(xbest.reshape(1,-1))[0]
    CO_best = mCO.predict(xbest.reshape(1,-1))[0]
    JA_best = mJA.predict(xbest.reshape(1,-1))[0]
    ResultRow = pd.DataFrame([{'H_E':xbest[0],'sccm':xbest[1],'W_E':xbest[2],'Vc':xbest[3],'a':xbest[4],'Fa':xbest[5],'FE':FE_best,'CON':CO_best,'CurrentDensity':JA_best}])
    print('==== Full result at the selected optimum ====')
    print(ResultRow)
    ResultRow.to_csv(os.path.join(outDir, f'single_obj_{TARGET}_best.csv'), index=False)

    # 10) 5-fold CV parity and metrics
    yp_FE, R2_FE, RMSE_FE, MAE_FE = kfold_parity_all(X, yFE)
    yp_CO, R2_CO, RMSE_CO, MAE_CO = kfold_parity_all(X, yCO)
    yp_JA, R2_JA, RMSE_JA, MAE_JA = kfold_parity_all(X, yJA)
    metricsTbl = pd.DataFrame({'Objective':['FE','CON','|J|'],'R2':[R2_FE,R2_CO,R2_JA],'RMSE':[RMSE_FE,RMSE_CO,RMSE_JA],'MAE':[MAE_FE,MAE_CO,MAE_JA]})
    metricsTbl.to_csv(os.path.join(outDir, f'single_obj_{TARGET}_metrics.csv'), index=False)

    # 11) Local robustness near optimum
    rng = np.random.default_rng(7)
    N = 2000
    span = ub - lb
    pert = 0.02*span
    Xmc = np.tile(xbest, (N,1)) + rng.standard_normal((N, xbest.size))*pert
    Xmc = np.minimum(np.maximum(Xmc, lb), ub)
    # Score_mc for SUM1
    fe = mFE.predict(Xmc); co = mCO.predict(Xmc); ja = mJA.predict(Xmc)
    Score_mc = ( (fe - mu['FE'])/sg['FE'] + (co - mu['CO'])/sg['CO'] + (ja - mu['JA'])/sg['JA'] )

    # 12) PD over Fa
    Ngrid=200
    faGrid = np.linspace(lb[5], ub[5], Ngrid)
    x_anchor = xbest.copy(); x_anchor[5] = np.nan
    mu_FE, lo_FE, hi_FE, tpFE = pd1D_Fa(mFE, faGrid, x_anchor)
    mu_CO, lo_CO, hi_CO, tpCO = pd1D_Fa(mCO, faGrid, x_anchor)

    # 13) Save payload and plots
    payload = {
        'TARGET':TARGET,'ylab':'FEz+CONz+JAz','outDir':outDir,
        'X':X,'yFE':yFE,'yCO':yCO,'yJA':yJA,
        'yp_FE':yp_FE,'R2_FE':R2_FE,'RMSE_FE':RMSE_FE,'MAE_FE':MAE_FE,
        'yp_CO':yp_CO,'R2_CO':R2_CO,'RMSE_CO':RMSE_CO,'MAE_CO':MAE_CO,
        'yp_JA':yp_JA,'R2_JA':R2_JA,'RMSE_JA':RMSE_JA,'MAE_JA':MAE_JA,
        'Score_mc':Score_mc,'lb':lb,'ub':ub,'xbest':xbest,'ResultRow':ResultRow,
        'faGrid':faGrid,'FE_mu':mu_FE,'FE_lo':lo_FE,'FE_hi':hi_FE,'FE_tp_idx':tpFE,
        'CO_mu':mu_CO,'CO_lo':lo_CO,'CO_hi':hi_CO,'CO_tp_idx':tpCO,'fa_raw':X[:,5],'fe_raw':yFE,'co_raw':yCO
    }
    # Save payload
    import pickle
    with open(os.path.join(outDir, f'plot_payload_{TARGET}.pkl'),'wb') as f:
        pickle.dump(payload, f)

    # Plots
    parity_triptych(yFE, yp_FE, yCO, yp_CO, yJA, yp_JA, outDir, TARGET)
    # skopt stores function values in res.func_vals
    plot_bo_convergence(getattr(res, 'func_vals', None), outDir, TARGET)
    plot_pd_fa(faGrid, mu_FE, lo_FE, hi_FE, mu_CO, lo_CO, hi_CO, payload['fa_raw'], payload['fe_raw'], payload['co_raw'], outDir, TARGET)

    print('==== BO finished. Plot payload saved. ====')
