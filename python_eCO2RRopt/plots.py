import numpy as np
import matplotlib.pyplot as plt

# parity plot: 1x3 panels similar to parity_plot.m
def parity_triptych(yFE, ypFE, yCO, ypCO, yJA, ypJA, outdir, target):
    fig, axs = plt.subplots(1,3, figsize=(11.7,8.27))
    pairs = [ (yFE, ypFE, 'FE (%)'), (yCO, ypCO, 'Conversion (%)'), (yJA, ypJA, '|J| (mA cm^-2)') ]
    for ax, (y, yp, title) in zip(axs, pairs):
        ok = np.isfinite(y) & np.isfinite(yp)
        y = y[ok]; yp = yp[ok]
        mn = min(y.min(), yp.min()); mx = max(y.max(), yp.max())
        pad = 0.04*(mx-mn + 1e-12)
        lims = [max(0,mn-pad), mx+pad]
        ax.scatter(y, yp, s=18, alpha=0.85)
        ax.plot(lims, lims, 'k-', linewidth=1)
        ax.set_xlim(lims); ax.set_ylim(lims); ax.set_title(title)
        ax.set_xlabel('Multiphysics model output'); ax.set_ylabel('GPR surrogate model prediction')
        ax.set_aspect('equal','box')
    plt.tight_layout()
    fig.savefig(f"{outdir}/parity_triptych_{target}.png", dpi=300)
    fig.savefig(f"{outdir}/parity_triptych_{target}.pdf")
    plt.close(fig)

# BO convergence
def plot_bo_convergence(best_trace, outdir, target):
    fig, ax = plt.subplots(figsize=(11.7,8.27))
    it = np.arange(1, len(best_trace)+1)
    ax.plot(it, best_trace, '-', color='#4C72B0')
    ax.plot(it[::max(1,len(it)//12)], best_trace[::max(1,len(it)//12)], 'o', color='#4C72B0')
    ax.plot(it[-1], best_trace[-1], 'o', color='#1F3B75')
    ax.set_xlabel('Iteration'); ax.set_ylabel('Best objective')
    plt.tight_layout()
    fig.savefig(f"{outdir}/bo_convergence_{target}.png", dpi=300)
    fig.savefig(f"{outdir}/bo_convergence_{target}.pdf")
    plt.close(fig)

# Pareto plot (inverse spaces)
def plot_pareto_inv(x0, y0, xA, yA, xFront, yFront, outdir, target):
    fig, ax = plt.subplots(figsize=(11.7,8.27))
    # Surrogate-added points: scatter with low alpha for density effect (no gray hexbin overlay)
    if len(xA) > 0:
        ax.scatter(xA, yA, s=15, c='#E8E8E8', edgecolor='none', alpha=0.4, label='GPR candidate points')
    # Original experimental samples
    ax.scatter(x0, y0, s=40, c='#D95F02', edgecolor='k', alpha=0.8, linewidths=0.5, label='Experimental samples')
    # Pareto-optimal points
    ax.scatter(xFront, yFront, s=120, c='#7570B3', edgecolor='k', alpha=0.95, linewidths=0.7, label='Pareto-optimal')
    # Pareto frontier line
    if len(xFront) > 1:
        ax.plot(xFront, yFront, '-', color='#7570B3', linewidth=1.5, alpha=0.8)
    ax.set_xlim(0,0.5); ax.set_ylim(0,0.15)
    ax.set_xlabel('CON^{-1}', fontsize=11); ax.set_ylabel('FE^{-1}', fontsize=11)
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(True, alpha=0.2)
    plt.tight_layout()
    fig.savefig(f"{outdir}/pareto_inv_{target}.png", dpi=300)
    fig.savefig(f"{outdir}/pareto_inv_{target}.pdf")
    plt.close(fig)

# PD plot
def plot_pd_fa(faGrid, FE_mu, FE_lo, FE_hi, CO_mu, CO_lo, CO_hi, fa_raw, fe_raw, co_raw, outdir, target):
    fig, ax1 = plt.subplots(figsize=(11.7,8.27))
    ax1.fill_between(faGrid, FE_lo, FE_hi, color='#1F4E8C', alpha=0.18)
    ax1.plot(faGrid, FE_mu, color='#1F4E8C')
    ax1.scatter(fa_raw, fe_raw, s=8, color='#1F4E8C', alpha=0.16)
    ax1.set_ylabel('FE (%)')
    ax2 = ax1.twinx()
    ax2.fill_between(faGrid, CO_lo, CO_hi, color='#C85A17', alpha=0.18)
    ax2.plot(faGrid, CO_mu, color='#C85A17')
    ax2.scatter(fa_raw, co_raw, s=8, color='#C85A17', alpha=0.14)
    ax2.set_ylabel('Conversion (%)')
    ax1.set_xlabel('Fa')
    plt.tight_layout()
    fig.savefig(f"{outdir}/pd_Fa_{target}.png", dpi=300)
    fig.savefig(f"{outdir}/pd_Fa_{target}.pdf")
    plt.close(fig)

# Robustness histogram
def plot_robustness_hist(score_mc_bo, score_mc_gs, outdir):
    fig, ax = plt.subplots(figsize=(10,6))
    # Determine unified bin range to avoid peak misalignment
    all_scores = np.concatenate([score_mc_bo, score_mc_gs])
    vmin, vmax = np.min(all_scores), np.max(all_scores)
    bins = np.linspace(vmin, vmax, 40)
    
    # Plot histograms with statistics in legend
    ax.hist(score_mc_bo, bins=bins, alpha=0.65, color='#1965B0', 
            label=f'BO-best (μ={np.mean(score_mc_bo):.3f}, σ={np.std(score_mc_bo):.3f})',
            edgecolor='k', linewidth=0.5)
    ax.hist(score_mc_gs, bins=bins, alpha=0.65, color='#D65F02',
            label=f'GlobalScan-best (μ={np.mean(score_mc_gs):.3f}, σ={np.std(score_mc_gs):.3f})',
            edgecolor='k', linewidth=0.5)
    ax.set_xlabel('Weighted score under ±2% perturbations', fontsize=11)
    ax.set_ylabel('Count', fontsize=11)
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(True, alpha=0.3, axis='y')
    plt.tight_layout()
    fig.savefig(f"{outdir}/robustness_hist.png", dpi=300)
    plt.close(fig)
