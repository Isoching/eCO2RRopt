import numpy as np
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor

# functions adapted from opt_three_obj_bayes_blobalcheck_light.m

def norm01(y, s):
    return np.clip((y - s[0]) / max(1e-12, s[1]-s[0]), 0, 1)


def eval_weighted(gpr_FE, gpr_CO, gpr_JA, xrow, sFE, sCO, sJA, wFE, wCO, wJA):
    FEv = gpr_FE.predict(xrow.reshape(1,-1))[0]
    COv = gpr_CO.predict(xrow.reshape(1,-1))[0]
    JAv = gpr_JA.predict(xrow.reshape(1,-1))[0]
    FEpn = norm01(FEv, sFE); COpn = norm01(COv, sCO); JApn = norm01(JAv, sJA)
    Sv = wFE*FEpn + wCO*COpn + wJA*JApn
    return FEv, COv, JAv, Sv


def surrogate_global_refine(scoreFcnNeg, lb, ub, K, N):
    D = len(lb)
    sampler = qmc.Sobol(d=D,scramble=True)
    U = sampler.random_base2(m=int(np.ceil(np.log2(N))))
    U = U[:N,:]
    X = lb + U*(ub-lb)
    f = np.array([scoreFcnNeg(x) for x in X])
    ord_idx = np.argsort(f)[:K]
    topX = X[ord_idx]
    topF = f[ord_idx]
    # local refine using scipy.optimize.minimize
    from scipy.optimize import minimize
    xBest = topX[0]; fBest = topF[0]
    bounds = [(lb[i], ub[i]) for i in range(D)]
    for i in range(min(K, topX.shape[0])):
        try:
            res = minimize(lambda xx: scoreFcnNeg(xx), topX[i], bounds=bounds, method='L-BFGS-B')
            if res.fun < fBest:
                fBest = res.fun; xBest = res.x
        except Exception:
            pass
    return xBest, fBest, {'X':topX, 'f':topF}
