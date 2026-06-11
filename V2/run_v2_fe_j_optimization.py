import json
import os
import time
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold
from sklearn.model_selection import train_test_split


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "V2"
FIG = OUT / "figures"
LOG = OUT / "logs"
DATA = ROOT / "dataset.xlsx"

FEATURES = ["H_E", "sccm", "W_E", "Vc", "a", "Fa"]
DISPLAY = {
    "H_E": "H_E (cm)",
    "sccm": "Q (sccm)",
    "W_E": "W_E (mm)",
    "Vc": "Vcell (V)",
    "a": "R/W (-)",
    "Fa": "F_a (MPa)",
}

# Study range from the user's table image.
BOUNDS = {
    "H_E": (3.0, 6.0),
    "sccm": (6.0, 24.0),
    "W_E": (0.3, 0.6),
    "Vc": (-3.2, -2.6),
    "a": (0.6, 1.5),
    "Fa": (0.5, 4.5),
}


def rename_columns(df):
    mapping = {
        "currentdensigy": "CurrentDensity",
        "currentdensity": "CurrentDensity",
        "current_density": "CurrentDensity",
        "q": "sccm",
        "gasflowrate": "sccm",
        "gas_flow_rate": "sccm",
        "vcell": "Vc",
        "operatingvoltage": "Vc",
        "rw": "a",
        "r_w": "a",
    }
    new_cols = []
    for col in df.columns:
        key = "".join(ch.lower() for ch in str(col).replace("-", "_").replace(" ", "_") if ch.isalnum() or ch == "_")
        new_cols.append(mapping.get(key, col))
    out = df.copy()
    out.columns = new_cols
    return out


def fit_gpr(X, y, seed=2):
    kernel = (
        ConstantKernel(1.0, (1e-5, 1e4))
        * Matern(length_scale=np.ones(X.shape[1]), length_scale_bounds=(1e-3, 1e3), nu=2.5)
        + WhiteKernel(noise_level=1e-5, noise_level_bounds=(1e-8, 1e1))
    )
    model = GaussianProcessRegressor(
        kernel=kernel,
        normalize_y=True,
        n_restarts_optimizer=12,
        random_state=seed,
        alpha=1e-8,
    )
    model.fit(X, y)
    return model


def kfold_metrics(X, y, name):
    pred = np.zeros_like(y, dtype=float)
    kf = KFold(n_splits=5, shuffle=True, random_state=2)
    for tr, te in kf.split(X):
        m = fit_gpr(X[tr], y[tr], seed=2)
        pred[te] = m.predict(X[te])
    return {
        "Objective": name,
        "R2": r2_score(y, pred),
        "RMSE": mean_squared_error(y, pred, squared=False),
        "MAE": mean_absolute_error(y, pred),
    }, pred


def pareto_mask_max(fe, j):
    order = np.lexsort((-j, -fe))
    keep = np.zeros(fe.shape[0], dtype=bool)
    best_j = -np.inf
    for idx in order:
        if j[idx] > best_j:
            keep[idx] = True
            best_j = j[idx]
    return keep


def normalise(y, lo, hi):
    return np.clip((y - lo) / max(hi - lo, 1e-12), 0.0, 1.0)


def flag_extrapolation(row, data_min, data_max):
    outside = []
    for col in FEATURES:
        if row[col] < data_min[col] - 1e-9 or row[col] > data_max[col] + 1e-9:
            outside.append(DISPLAY[col])
    return "yes: " + ", ".join(outside) if outside else "no"


def save_parity(y_fe, yp_fe, y_j, yp_j):
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.0), constrained_layout=True)
    for ax, y, yp, title in [
        (axes[0], y_fe, yp_fe, "FE parity"),
        (axes[1], y_j, yp_j, "|J| parity"),
    ]:
        ax.scatter(y, yp, s=34, color="#1b6a7f", alpha=0.78, edgecolor="white", linewidth=0.4)
        lo = min(np.min(y), np.min(yp))
        hi = max(np.max(y), np.max(yp))
        pad = 0.06 * (hi - lo)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="#d95f02", linewidth=1.5)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_title(title)
        ax.set_xlabel("Observed")
        ax.set_ylabel("Predicted")
        ax.grid(True, alpha=0.24)
    fig.savefig(FIG / "parity_FE_J.svg", format="svg")
    plt.close(fig)


def split_metrics(y_true, y_pred, objective, split):
    return {
        "Split": split,
        "Objective": objective,
        "R2": r2_score(y_true, y_pred),
        "RMSE": mean_squared_error(y_true, y_pred, squared=False),
        "MAE": mean_absolute_error(y_true, y_pred),
        "N": int(len(y_true)),
    }


def save_split_parity_plot(split_name, y_fe, yp_fe, y_j, yp_j, filename):
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.0), constrained_layout=True)
    panels = [
        (axes[0], y_fe, yp_fe, f"{split_name}: FE"),
        (axes[1], y_j, yp_j, f"{split_name}: J_abs"),
    ]
    for ax, y, yp, title in panels:
        ax.scatter(y, yp, s=38, color="#1b6a7f", alpha=0.8, edgecolor="white", linewidth=0.4)
        lo = min(np.min(y), np.min(yp))
        hi = max(np.max(y), np.max(yp))
        pad = 0.06 * max(hi - lo, 1e-12)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="#d95f02", linewidth=1.5)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_title(title)
        ax.set_xlabel("Observed")
        ax.set_ylabel("Predicted")
        ax.grid(True, alpha=0.24)
    fig.savefig(FIG / filename, format="svg")
    plt.close(fig)


def save_train_validation_test_parity(X, y_fe, y_j):
    idx = np.arange(X.shape[0])
    train_idx, temp_idx = train_test_split(idx, test_size=0.30, random_state=24, shuffle=True)
    val_idx, test_idx = train_test_split(temp_idx, test_size=0.50, random_state=24, shuffle=True)

    m_fe = fit_gpr(X[train_idx], y_fe[train_idx], seed=24)
    m_j = fit_gpr(X[train_idx], y_j[train_idx], seed=25)

    split_defs = [
        ("Train", train_idx, "parity_train_FE_J.svg"),
        ("Validation", val_idx, "parity_validation_FE_J.svg"),
        ("Test", test_idx, "parity_test_FE_J.svg"),
    ]
    rows = []
    for split_name, split_idx, filename in split_defs:
        pred_fe = m_fe.predict(X[split_idx])
        pred_j = m_j.predict(X[split_idx])
        save_split_parity_plot(split_name, y_fe[split_idx], pred_fe, y_j[split_idx], pred_j, filename)
        rows.append(split_metrics(y_fe[split_idx], pred_fe, "FE", split_name))
        rows.append(split_metrics(y_j[split_idx], pred_j, "J_abs", split_name))

    split_table = pd.DataFrame(rows)
    split_table.to_csv(OUT / "train_validation_test_metrics.csv", index=False)
    pd.DataFrame(
        {
            "row_index": np.concatenate([train_idx, val_idx, test_idx]),
            "split": ["Train"] * len(train_idx) + ["Validation"] * len(val_idx) + ["Test"] * len(test_idx),
        }
    ).sort_values("row_index").to_csv(OUT / "train_validation_test_split.csv", index=False)
    return split_table


def save_pareto_plot(df, front, picks, train_fe, train_j):
    fig, ax = plt.subplots(figsize=(7.4, 5.3), constrained_layout=True)
    ax.scatter(df["FE_pred"], df["J_abs_pred"], s=5, color="#b8c4cc", alpha=0.25, label="surrogate candidates")
    ax.scatter(train_fe, train_j, s=30, color="#264653", alpha=0.72, label="training data")
    ax.plot(front["FE_pred"], front["J_abs_pred"], color="#d95f02", linewidth=2.0, label="Pareto front")
    colors = ["#0072b2", "#009e73", "#cc79a7", "#e69f00"]
    for (_, row), color in zip(picks.iterrows(), colors):
        ax.scatter(row["FE_pred"], row["J_abs_pred"], s=86, color=color, edgecolor="black", linewidth=0.5, label=row["Recommendation"])
    ax.set_xlabel("Predicted FE")
    ax.set_ylabel("Predicted |J|")
    ax.set_title("FE and current-density Pareto optimisation")
    ax.grid(True, alpha=0.24)
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(FIG / "pareto_FE_J.svg", format="svg")
    plt.close(fig)


def save_vq_landscape(m_fe, m_j, anchor, fe_lo, fe_hi, j_lo, j_hi):
    q_grid = np.linspace(BOUNDS["sccm"][0], BOUNDS["sccm"][1], 130)
    v_grid = np.linspace(BOUNDS["Vc"][0], BOUNDS["Vc"][1], 130)
    Q, V = np.meshgrid(q_grid, v_grid)
    Xg = np.tile(anchor[FEATURES].to_numpy(dtype=float), (Q.size, 1))
    Xg[:, FEATURES.index("sccm")] = Q.ravel()
    Xg[:, FEATURES.index("Vc")] = V.ravel()
    fe = m_fe.predict(Xg).reshape(Q.shape)
    j = m_j.predict(Xg).reshape(Q.shape)
    score = 0.5 * normalise(fe, fe_lo, fe_hi) + 0.5 * normalise(j, j_lo, j_hi)

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.1), constrained_layout=True)
    panels = [(fe, "Predicted FE"), (j, "Predicted |J|"), (score, "Balanced score")]
    for ax, (Z, title) in zip(axes, panels):
        cs = ax.contourf(Q, V, Z, levels=18, cmap="viridis")
        ax.scatter(anchor["sccm"], anchor["Vc"], s=70, color="white", edgecolor="black", linewidth=0.7)
        ax.set_title(title)
        ax.set_xlabel("Q (sccm)")
        ax.set_ylabel("Vcell (V)")
        ax.grid(True, color="white", alpha=0.18)
        fig.colorbar(cs, ax=ax)
    fig.savefig(FIG / "V_Q_landscape.svg", format="svg")
    plt.close(fig)


def save_weight_tradeoff(weight_df):
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.0), constrained_layout=True)
    axes[0].plot(weight_df["w_FE"], weight_df["FE_pred"], marker="o", color="#0072b2")
    axes[0].plot(weight_df["w_FE"], weight_df["J_abs_pred"], marker="o", color="#d55e00")
    axes[0].set_xlabel("FE weight")
    axes[0].set_ylabel("Predicted response")
    axes[0].set_title("Objective trade-off")
    axes[0].legend(["FE", "|J|"], frameon=False)
    axes[1].plot(weight_df["w_FE"], weight_df["Vc"], marker="o", color="#009e73", label="Vcell")
    ax2 = axes[1].twinx()
    ax2.plot(weight_df["w_FE"], weight_df["sccm"], marker="s", color="#cc79a7", label="Q")
    axes[1].set_xlabel("FE weight")
    axes[1].set_ylabel("Vcell (V)")
    ax2.set_ylabel("Q (sccm)")
    axes[1].set_title("Key operating variables")
    axes[0].grid(True, alpha=0.24)
    axes[1].grid(True, alpha=0.24)
    fig.savefig(FIG / "weight_tradeoff_FE_J.svg", format="svg")
    plt.close(fig)


def save_1d_response(m_fe, m_j, anchor, data, x_col, filename, title):
    x_grid = np.linspace(BOUNDS[x_col][0], BOUNDS[x_col][1], 220)
    Xg = np.tile(anchor[FEATURES].to_numpy(dtype=float), (x_grid.size, 1))
    Xg[:, FEATURES.index(x_col)] = x_grid
    fe, fe_std = m_fe.predict(Xg, return_std=True)
    j, j_std = m_j.predict(Xg, return_std=True)

    fig, ax_fe = plt.subplots(figsize=(7.6, 4.4), constrained_layout=True)
    ax_j = ax_fe.twinx()

    ax_fe.plot(x_grid, fe, color="#0072b2", linewidth=2.2, label="Predicted FE")
    ax_fe.fill_between(x_grid, fe - 1.96 * fe_std, fe + 1.96 * fe_std, color="#0072b2", alpha=0.14)
    ax_j.plot(x_grid, j, color="#d55e00", linewidth=2.2, label="Predicted J_abs")
    ax_j.fill_between(x_grid, j - 1.96 * j_std, j + 1.96 * j_std, color="#d55e00", alpha=0.12)

    ax_fe.scatter(data[x_col], data["FE"], s=24, color="#0072b2", alpha=0.42, edgecolor="white", linewidth=0.3)
    ax_j.scatter(data[x_col], data["J_abs"], s=24, color="#d55e00", alpha=0.36, edgecolor="white", linewidth=0.3)
    ax_fe.axvline(anchor[x_col], color="#333333", linestyle="--", linewidth=1.1)

    ax_fe.set_xlabel(DISPLAY[x_col])
    ax_fe.set_ylabel("FE", color="#0072b2")
    ax_j.set_ylabel("J_abs = |CurrentDensity|", color="#d55e00")
    ax_fe.tick_params(axis="y", labelcolor="#0072b2")
    ax_j.tick_params(axis="y", labelcolor="#d55e00")
    ax_fe.set_title(title)
    ax_fe.grid(True, alpha=0.24)

    handles_fe, labels_fe = ax_fe.get_legend_handles_labels()
    handles_j, labels_j = ax_j.get_legend_handles_labels()
    ax_fe.legend(handles_fe + handles_j, labels_fe + labels_j, frameon=False, loc="best")
    fig.savefig(FIG / filename, format="svg")
    plt.close(fig)


def save_robustness(m_fe, m_j, picks, fe_lo, fe_hi, j_lo, j_hi):
    rng = np.random.default_rng(42)
    spans = np.array([BOUNDS[c][1] - BOUNDS[c][0] for c in FEATURES])
    rows = []
    for _, rec in picks.iterrows():
        base = rec[FEATURES].to_numpy(dtype=float)
        Xmc = base + rng.normal(0.0, 0.02, size=(1200, len(FEATURES))) * spans
        for i, col in enumerate(FEATURES):
            lo, hi = BOUNDS[col]
            Xmc[:, i] = np.clip(Xmc[:, i], lo, hi)
        fe = m_fe.predict(Xmc)
        j = m_j.predict(Xmc)
        score = 0.5 * normalise(fe, fe_lo, fe_hi) + 0.5 * normalise(j, j_lo, j_hi)
        for value in score:
            rows.append({"Recommendation": rec["Recommendation"], "Balanced_score": value})
    rob = pd.DataFrame(rows)
    rob.to_csv(OUT / "robustness_monte_carlo.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.4, 4.2), constrained_layout=True)
    labels = list(picks["Recommendation"])
    data = [rob.loc[rob["Recommendation"] == label, "Balanced_score"].to_numpy() for label in labels]
    ax.boxplot(data, labels=labels, showfliers=False)
    ax.set_ylabel("Balanced FE/J score")
    ax.set_title("Local robustness around selected operating points")
    ax.grid(True, axis="y", alpha=0.24)
    fig.savefig(FIG / "robustness_FE_J.svg", format="svg")
    plt.close(fig)

    return rob.groupby("Recommendation")["Balanced_score"].agg(["count", "mean", "std", "min", "median", "max"]).reset_index()


def main():
    t0 = time.time()
    started = datetime.now().astimezone()
    OUT.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    LOG.mkdir(exist_ok=True)

    raw = pd.read_excel(DATA, engine="openpyxl")
    data = rename_columns(raw)
    required = FEATURES + ["FE", "CurrentDensity"]
    data = data[required].apply(pd.to_numeric, errors="coerce").dropna().reset_index(drop=True)
    data["J_abs"] = np.abs(data["CurrentDensity"])
    X = data[FEATURES].to_numpy(dtype=float)
    y_fe = data["FE"].to_numpy(dtype=float)
    y_j = data["J_abs"].to_numpy(dtype=float)

    m_fe = fit_gpr(X, y_fe, seed=2)
    m_j = fit_gpr(X, y_j, seed=3)

    metrics_fe, yp_fe = kfold_metrics(X, y_fe, "FE")
    metrics_j, yp_j = kfold_metrics(X, y_j, "J_abs")
    metrics = pd.DataFrame([metrics_fe, metrics_j])
    metrics.to_csv(OUT / "model_metrics.csv", index=False)

    save_parity(y_fe, yp_fe, y_j, yp_j)
    split_metrics_table = save_train_validation_test_parity(X, y_fe, y_j)

    bounds_low = np.array([BOUNDS[c][0] for c in FEATURES])
    bounds_high = np.array([BOUNDS[c][1] for c in FEATURES])
    sampler = qmc.Sobol(d=len(FEATURES), scramble=True, seed=11)
    U = sampler.random_base2(m=16)
    Xcand = bounds_low + U * (bounds_high - bounds_low)
    fe_pred, fe_std = m_fe.predict(Xcand, return_std=True)
    j_pred, j_std = m_j.predict(Xcand, return_std=True)

    cand = pd.DataFrame(Xcand, columns=FEATURES)
    cand["FE_pred"] = fe_pred
    cand["FE_std"] = fe_std
    cand["J_abs_pred"] = j_pred
    cand["J_abs_std"] = j_std

    fe_lo, fe_hi = np.min(y_fe), np.max(y_fe)
    j_lo, j_hi = np.min(y_j), np.max(y_j)
    cand["FE_norm"] = normalise(cand["FE_pred"], fe_lo, fe_hi)
    cand["J_abs_norm"] = normalise(cand["J_abs_pred"], j_lo, j_hi)
    cand["balanced_score"] = 0.5 * cand["FE_norm"] + 0.5 * cand["J_abs_norm"]
    cand["conservative_score"] = cand["balanced_score"] - 0.5 * (
        cand["FE_std"] / max(np.std(y_fe), 1e-12) + cand["J_abs_std"] / max(np.std(y_j), 1e-12)
    )

    mask = pareto_mask_max(cand["FE_pred"].to_numpy(), cand["J_abs_pred"].to_numpy())
    front = cand.loc[mask].sort_values(["FE_pred", "J_abs_pred"]).reset_index(drop=True)
    front.to_csv(OUT / "pareto_front_FE_J.csv", index=False)
    cand.sample(n=4000, random_state=2).to_csv(OUT / "candidate_sample_FE_J.csv", index=False)

    pick_specs = [
        ("Balanced", 0.50, 0.50, "balanced_score"),
        ("FE priority", 0.75, 0.25, None),
        ("J priority", 0.25, 0.75, None),
        ("Conservative balanced", 0.50, 0.50, "conservative_score"),
    ]
    pick_rows = []
    for label, w_fe, w_j, existing_col in pick_specs:
        if existing_col is None:
            score = w_fe * cand["FE_norm"] + w_j * cand["J_abs_norm"]
            idx = int(score.idxmax())
        else:
            idx = int(cand[existing_col].idxmax())
        row = cand.loc[idx].copy()
        row["Recommendation"] = label
        row["w_FE"] = w_fe
        row["w_J_abs"] = w_j
        pick_rows.append(row)

    picks = pd.DataFrame(pick_rows).reset_index(drop=True)
    data_min = data[FEATURES].min()
    data_max = data[FEATURES].max()
    picks["Outside_training_range"] = [flag_extrapolation(row, data_min, data_max) for _, row in picks.iterrows()]
    cols = [
        "Recommendation",
        "w_FE",
        "w_J_abs",
        "Vc",
        "sccm",
        "H_E",
        "W_E",
        "a",
        "Fa",
        "FE_pred",
        "J_abs_pred",
        "FE_std",
        "J_abs_std",
        "balanced_score",
        "Outside_training_range",
    ]
    picks[cols].to_csv(OUT / "optimized_operating_parameters.csv", index=False)

    rep_count = min(12, front.shape[0])
    rep_idx = np.unique(np.linspace(0, front.shape[0] - 1, rep_count).round().astype(int))
    pareto_reps = front.iloc[rep_idx].copy().reset_index(drop=True)
    pareto_reps.insert(0, "Pareto_point", [f"P{i+1:02d}" for i in range(pareto_reps.shape[0])])
    pareto_reps["Outside_training_range"] = [
        flag_extrapolation(row, data_min, data_max) for _, row in pareto_reps.iterrows()
    ]
    rep_cols = [
        "Pareto_point",
        "Vc",
        "sccm",
        "H_E",
        "W_E",
        "a",
        "Fa",
        "FE_pred",
        "J_abs_pred",
        "FE_std",
        "J_abs_std",
        "balanced_score",
        "Outside_training_range",
    ]
    pareto_reps[rep_cols].to_csv(OUT / "pareto_representative_operating_parameters.csv", index=False)

    weight_rows = []
    for w_fe in np.linspace(0.0, 1.0, 11):
        w_j = 1.0 - w_fe
        score = w_fe * cand["FE_norm"] + w_j * cand["J_abs_norm"]
        row = cand.loc[int(score.idxmax())].copy()
        row["w_FE"] = w_fe
        row["w_J_abs"] = w_j
        weight_rows.append(row)
    weight_df = pd.DataFrame(weight_rows)
    weight_df.to_csv(OUT / "weight_sweep_FE_J.csv", index=False)

    save_pareto_plot(cand.sample(n=8000, random_state=3), front, picks, y_fe, y_j)
    save_vq_landscape(m_fe, m_j, picks.iloc[0], fe_lo, fe_hi, j_lo, j_hi)
    save_weight_tradeoff(weight_df)
    save_1d_response(m_fe, m_j, picks.iloc[0], data, "sccm", "Q_vs_FE_J.svg", "Q response at the balanced operating point")
    save_1d_response(m_fe, m_j, picks.iloc[0], data, "Vc", "V_vs_FE_J.svg", "Vcell response at the balanced operating point")
    rob_summary = save_robustness(m_fe, m_j, picks, fe_lo, fe_hi, j_lo, j_hi)
    rob_summary.to_csv(OUT / "robustness_summary.csv", index=False)

    finished = datetime.now().astimezone()
    elapsed = time.time() - t0
    metadata = {
        "version": "V2",
        "started": started.isoformat(timespec="seconds"),
        "finished": finished.isoformat(timespec="seconds"),
        "elapsed_seconds": elapsed,
        "dataset": str(DATA),
        "rows_after_cleaning": int(data.shape[0]),
        "features": FEATURES,
        "objectives": ["FE", "|CurrentDensity|"],
        "bounds": BOUNDS,
        "candidate_count": int(cand.shape[0]),
        "pareto_count": int(front.shape[0]),
        "pareto_representative_count": int(pareto_reps.shape[0]),
        "svg_figures": sorted([p.name for p in FIG.glob("*.svg")]),
    }
    with open(OUT / "solve_metadata.json", "w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=2)

    readme = f"""# V2

求解开始时间：{started.strftime('%Y-%m-%d %H:%M:%S %Z')}
求解结束时间：{finished.strftime('%Y-%m-%d %H:%M:%S %Z')}
总耗时：{elapsed:.2f} s

## 模型设定

使用原始 `dataset.xlsx` 重新训练模型。V2 只考虑两个优化目标：

- 最大化法拉第效率 `FE`
- 最大化电流密度绝对值 `J_abs = |CurrentDensity|`

操作变量范围采用用户给出的表格 study range：

| Variable | Symbol | Range |
|---|---|---:|
| channel length | H_E | 3-6 cm |
| gas flow rate | Q/sccm | 6-24 sccm |
| channel width | W_E | 0.3-0.6 mm |
| operating voltage | Vcell | -3.2--2.6 V |
| rib/channel width ratio | R/W | 0.6-1.5 |
| loading pressure | F_a | 0.5-4.5 MPa |

注意：原始数据中 `Q/sccm` 的训练范围为 {data_min['sccm']:.1f}-{data_max['sccm']:.1f}，`Vcell` 的训练范围为 {data_min['Vc']:.1f}-{data_max['Vc']:.1f}。V2 按 study range 做了更大范围搜索，因此部分结果属于 surrogate extrapolation。

## 推荐操作参数

重点列出你关注的 `Vcell` 和 `Q/sccm`，同时保留其他变量。

{picks[cols].to_markdown(index=False, floatfmt='.6g')}

## Pareto 前沿代表操作点

下表从 FE-J Pareto 前沿中抽取代表点，方便查看不同 FE/J 取舍下的 `Vcell` 和 `Q/sccm`。

{pareto_reps[rep_cols].to_markdown(index=False, floatfmt='.6g')}

## 交叉验证指标

{metrics.to_markdown(index=False, floatfmt='.6g')}

## 训练集/验证集/测试集指标

使用固定随机种子划分为 70% train、15% validation、15% test。下表中的模型只用 train 集训练，再分别预测三个集合。

{split_metrics_table.to_markdown(index=False, floatfmt='.6g')}

## 输出文件

| File | Description |
|---|---|
| `optimized_operating_parameters.csv` | 推荐操作参数表 |
| `model_metrics.csv` | FE 和 J_abs 的 5-fold CV 指标 |
| `train_validation_test_metrics.csv` | Train/validation/test parity 指标 |
| `train_validation_test_split.csv` | Train/validation/test 数据划分 |
| `pareto_front_FE_J.csv` | FE/J surrogate Pareto 前沿 |
| `pareto_representative_operating_parameters.csv` | Pareto 前沿代表操作点 |
| `candidate_sample_FE_J.csv` | 候选点抽样结果 |
| `weight_sweep_FE_J.csv` | 不同 FE/J 权重下的推荐点 |
| `robustness_monte_carlo.csv` | 推荐点局部扰动 Monte Carlo 明细 |
| `robustness_summary.csv` | 推荐点鲁棒性摘要 |
| `solve_metadata.json` | 求解时间、范围和文件元数据 |

## SVG 图

| Figure | Description |
|---|---|
| `figures/parity_FE_J.svg` | FE 和 J_abs 交叉验证 parity 图 |
| `figures/parity_train_FE_J.svg` | Train set parity 图 |
| `figures/parity_validation_FE_J.svg` | Validation set parity 图 |
| `figures/parity_test_FE_J.svg` | Test set parity 图 |
| `figures/pareto_FE_J.svg` | FE-J Pareto 前沿和推荐点 |
| `figures/V_Q_landscape.svg` | 固定其他变量时，Vcell-Q 对 FE、J_abs、综合分数的影响 |
| `figures/Q_vs_FE_J.svg` | 横坐标 Q，纵坐标 FE 和 J_abs |
| `figures/V_vs_FE_J.svg` | 横坐标 Vcell，纵坐标 FE 和 J_abs |
| `figures/weight_tradeoff_FE_J.svg` | FE/J 权重变化下的目标值、Vcell 和 Q 变化 |
| `figures/robustness_FE_J.svg` | 推荐操作点附近局部扰动鲁棒性 |
"""
    with open(OUT / "README.md", "w", encoding="utf-8") as f:
        f.write(readme)

    with open(LOG / "run_v2.log", "w", encoding="utf-8") as f:
        f.write(json.dumps(metadata, indent=2))
        f.write("\n\nOptimized operating parameters\n")
        f.write(picks[cols].to_string(index=False))
        f.write("\n\nMetrics\n")
        f.write(metrics.to_string(index=False))

    print(f"V2 finished in {elapsed:.2f} s")
    print(picks[cols].to_string(index=False))


if __name__ == "__main__":
    main()
