import numpy as np
import pandas as pd
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, WhiteKernel, ConstantKernel
from sklearn.model_selection import KFold

# Data cleaning and mapping similar to renameToRequired
def rename_to_required(df, required):
    # lower-clean keys
    raw = list(df.columns)
    canon = ["".join(ch.lower() for ch in col.replace('-', '_').replace(' ', '_') if ch.isalnum() or ch=='_') for col in raw]
    mapping = {
        'h_e':'H_E','sccm':'sccm','w_e':'W_E','vc':'Vc','a':'a','fa':'Fa',
        'fe':'FE','con':'CON','currentdensity':'CurrentDensity','current_density':'CurrentDensity',
        'currentdensigy':'CurrentDensity','conversion':'CON','faradicefficiency':'FE'
    }
    new_cols = []
    for i,k in enumerate(canon):
        new_cols.append(mapping.get(k, raw[i]))
    # handle duplicates
    seen = {}
    for i,n in enumerate(new_cols):
        if n in seen:
            seen[n]+=1
            new_cols[i] = f"{n}_{seen[n]}"
        else:
            seen[n]=1
    df = df.copy()
    df.columns = new_cols
    # assert required present
    for r in required:
        if r not in df.columns:
            raise ValueError(f"Missing required column {r}")
    return df[required]


def var2double(col):
    # convert pandas Series to numeric
    return pd.to_numeric(col, errors='coerce').to_numpy()


def fit_gpr(X, y, n_restarts_optimizer=10, random_state=0, alpha=1e-8):
    # Kernel similar to ardmatern52 with sklearn's Matern (nu=2.5).
    # Increased restarts and small alpha for numerical stability.
    kernel = ConstantKernel(1.0, (1e-6, 1e3)) * Matern(length_scale=np.ones(X.shape[1]), nu=2.5) + WhiteKernel(noise_level=1e-6)
    gpr = GaussianProcessRegressor(kernel=kernel, normalize_y=True,
                                   n_restarts_optimizer=max(0, int(n_restarts_optimizer)),
                                   alpha=alpha, random_state=int(random_state))
    gpr.fit(X, y)
    return gpr


def kfold_parity_all(X, y, n_splits=5):
    yp = np.zeros_like(y)
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=1)
    for tr_idx, te_idx in kf.split(X):
        gpr = fit_gpr(X[tr_idx], y[tr_idx])
        yp[te_idx] = gpr.predict(X[te_idx])
    ss_res = np.sum((y-yp)**2)
    ss_tot = np.sum((y - np.mean(y))**2)
    R2 = 1 - ss_res/ss_tot if ss_tot!=0 else np.nan
    RMSE = np.sqrt(np.mean((y-yp)**2))
    MAE = np.mean(np.abs(y-yp))
    return yp, R2, RMSE, MAE


def pd1D_Fa(gpr, fa_grid, x_anchor):
    N = fa_grid.shape[0]
    Xs = np.tile(x_anchor, (N,1)).astype(float)
    Xs[:,5] = fa_grid
    mu, sd = gpr.predict(Xs, return_std=True)
    lo = mu - 1.96*sd
    hi = mu + 1.96*sd
    # turning points detection via gradient
    dmu = np.gradient(mu, fa_grid)
    sgn = np.sign(dmu)
    zc = np.where(np.diff(sgn)!=0)[0]
    tp_idx = []
    for k in zc:
        i0 = max(0, k-2); i1 = min(N-1, k+2)
        xw = fa_grid[i0:i1+1]; yw = mu[i0:i1+1]
        if xw.size>=3:
            p = np.polyfit(xw, yw, 2)
            if p[0]!=0:
                xpeak = -p[1]/(2*p[0])
                idx = np.argmin(np.abs(fa_grid - xpeak))
                tp_idx.append(int(idx))
    tp_idx = np.unique(tp_idx).tolist()
    return mu, lo, hi, tp_idx
