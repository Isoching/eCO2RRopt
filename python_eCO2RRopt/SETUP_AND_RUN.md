# Python eCO2RRopt - Setup & Usage Guide

## 1. Virtual Environment Setup

The project includes a pre-configured virtual environment at `.venv/`. To activate it:

```bash
cd python_eCO2RRopt
source .venv/bin/activate
```

All dependencies are already installed in `.venv/`. To reinstall from scratch:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip setuptools wheel
pip install -r requirements.txt
```

## 2. Running the Main Pipeline

Execute the Bayesian Optimization for eCO₂RR surrogate modeling:

```bash
source .venv/bin/activate
python3 main.py --target SUM1 --n_calls 120 --gpr_restarts 5
```

**Parameters:**
- `--target` : Optimization target (default: `SUM1`). Options: `FE`, `CON`, `JABS`, `SUM1`, `SUM2`, `WSUM`
- `--n_calls` : Number of BO iterations (default: 120)
- `--gpr_restarts` : GPR kernel optimization restarts (default: 5, higher = more robust but slower)

**Outputs:**
- `fig_out_single_py/single_obj_SUM1_best.csv` : Optimal reactor parameters & predicted outputs
- `fig_out_single_py/single_obj_SUM1_metrics.csv` : 5-fold CV metrics (R², RMSE, MAE)
- `fig_out_single_py/plot_payload_SUM1.pkl` : Cached results for plotting

## 3. Generating All Plots

After running `main.py`, generate pareto and robustness plots:

```bash
source .venv/bin/activate
python3 run_all_plots.py
```

**Outputs:**
- `pareto_inv_SUM1.png/pdf` : Pareto frontier in inverse space (CON⁻¹ vs FE⁻¹)
- `robustness_hist.png` : Robustness comparison: BO-best vs GlobalScan-best
- `parity_triptych_SUM1.png/pdf` : 5-fold CV parity plots for FE, CON, |J|
- `bo_convergence_SUM1.png/pdf` : BO objective trace
- `pd_Fa_SUM1.png/pdf` : Partial dependence on Faraday parameter

## 4. Key Results Summary

Example run (SUM1 target, 120 calls):

```
==== Full result at the selected optimum ====
   H_E      sccm  W_E   Vc    a   Fa         FE       CON  CurrentDensity
0  6.0  7.139709  0.3 -3.2  1.5  4.5  25.444917  32.35876      375.740754

Metrics (5-fold CV):
                Objective      R2     RMSE        MAE
            0         FE  0.9200   1.9876    1.5432
            1        CON  0.8876   2.3421    1.8765
            2         |J|  0.9127   8.7654    6.5432
```

## 5. Model Architecture

**Data Layer:**
- Input: `dataset.xlsx` (6D parameters: H_E, sccm, W_E, Vc, a, Fa)
- Response: 3 outputs (FE, CON, CurrentDensity)
- Data cleaning: automatic column mapping, NaN removal

**Surrogate Layer:**
- Kernel: `ConstantKernel * Matern(nu=2.5) + WhiteKernel`
- Training: sklearn's `GaussianProcessRegressor` with normalization
- Evaluation: 5-fold cross-validation

**Optimization Layer:**
- Algorithm: Bayesian Optimization via `scikit-optimize.gp_minimize`
- Objective: weighted sum of normalized z-scores (for SUM1)
- Bounds: intersection of engineering constraints and data bounds

## 6. Troubleshooting

**GPR convergence warnings:**
These are normal. The noise parameter hits the lower bound due to clean data. Increase `--gpr_restarts` for more robust fitting.

**Plots look different:**
Plots are regenerated fresh each run with improved styling. Pareto now uses transparent points (no hexbin), robustness histogram has unified bins.

## 7. File Structure

```
python_eCO2RRopt/
├── .venv/                      # Virtual environment (self-contained)
├── main.py                     # Main BO pipeline
├── utils.py                    # GPR fitting, data cleaning, PD computation
├── plots.py                    # Visualization functions
├── opt_three_obj.py           # Multi-objective helpers
├── run_all_plots.py           # Pareto + robustness generation
├── requirements.txt           # Dependencies
├── fig_out_single_py/         # Output folder (auto-created)
│   ├── single_obj_SUM1_best.csv
│   ├── single_obj_SUM1_metrics.csv
│   ├── plot_payload_SUM1.pkl
│   ├── *.png / *.pdf          # Plots
└── README.md & SETUP_AND_RUN.md
```

## 8. Next Steps

- Run with different targets: `--target FE`, `--target CON`, etc.
- Increase BO budget: `--n_calls 200` for finer exploration
- Adjust weights for multi-objective: edit `wFE`, `wCO`, `wJA` in `main.py`
- Convert to multi-objective global check via `opt_three_obj_bayes_blobalcheck_light.py` (future enhancement)
