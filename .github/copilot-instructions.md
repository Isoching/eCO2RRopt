# eCO2RRopt: Copilot Instructions

## Project Overview
**eCO2RRopt** is a MATLAB-based Bayesian Optimization (BO) framework for electrochemical CO₂ reduction (eCO₂RR) reactor optimization. It uses Gaussian Process Regression (GPR) surrogates to model experimental performance metrics and employs BO to find optimal reactor operating parameters.

## Architecture & Data Flow

### Core Components
1. **Data Layer**: `dataset.xlsx` contains experimental measurements (6 input parameters + 3 response variables)
2. **Surrogate Models**: Three independent GPR models (`fitrgp` with ARD Matérn5.2 kernel):
   - `mFE`: Faradaic Efficiency predictor
   - `mCO`: CO₂ conversion predictor  
   - `mJA`: Current density predictor (absolute value)
3. **Optimization Layer**: Bayesian Optimization via `bayesopt()` with weighted composite objectives
4. **Visualization Layer**: Standalone plotting functions consume `.mat` payload files

### Key Input Parameters (6D space)
- `H_E`: Electrode potential (V)
- `sccm`: Gas flow rate (standard cubic cm/min)
- `W_E`: Electrode width (cm)
- `Vc`: Cell voltage (V)
- `a`: Electrode surface area parameter
- `Fa`: Faraday constant/current scaling factor

### Output Variables
- `FE`: Faradaic Efficiency (%)
- `CON`: CO₂ Conversion (% or fraction, configurable)
- `CurrentDensity`: Absolute current (mA/cm²)

## Critical Workflows

### Standard BO Run
1. **Data Cleaning**: `main.m` lines 15–29 map Excel headers via `renameToRequired()`, remove NaN rows
2. **GPR Training**: Lines 36–40 fit surrogates with `ardmatern52` kernel on z-score normalized data
3. **Bound Enforcement**: Lines 42–69 compute intersection of engineering bounds (hard-coded) and data bounds
4. **Objective Construction**: Lines 71–112 — switch between single-objective (FE, CON, JABS) and weighted composite (SUM1, SUM2, WSUM)
5. **BO Execution**: Line 124 runs `bayesopt()` with 400 evaluations; saves results and payload struct
6. **Local Robustness Analysis**: Lines 156–177 — Monte Carlo perturbation (±2% of bounds) at optimum
7. **Partial Dependence**: Lines 179–187 compute 1D PD over Fa with confidence bands, detect turning points via gradient

### Multi-Objective BO (Global Check)
- `opt_three_obj_bayes_blobalcheck_light.m` runs simultaneous optimization with user-configurable weights
- Computes 20k surrogate evaluations for global landscape sampling
- Saves minimal payload for lightweight execution (R2021b compatible)

### Plotting Workflow
All plot functions consume `.mat` payloads (saved by BO scripts):
- `parity_plot()`: 3-panel 5-fold CV parity (FE, CON, |J|), extracts R², RMSE, MAE
- `plot_BO_convergence()`: Best-so-far convergence trace from bayesopt results
- `plot_pareto_*()`: Inverted pareto fronts (1/CON vs 1/FE) with hexbin density maps

## Project-Specific Conventions

### Objective Weighting & Normalization
- **Z-score normalization** (lines 87–89): $(y - \mu) / \sigma$ — always verify σ ≠ 0
- **Composite objectives** (SUM1, SUM2, WSUM) combine normalized responses; see helper functions at lines 315–323
- **Default weights** for WSUM: `wFE=2, wCO=1, wJA=2` (editable in both scripts)

### Output Directory Convention
- Single-objective runs → `fig_out_single/`
- Multi-objective global check → `fig_out_globalcheck_light/`
- Each run saves:
  - `bo_results_<TARGET>.mat`: raw bayesopt results object
  - `plot_payload_<TARGET>.mat`: cleaned data + metadata for plots
  - `gpr_models_<TARGET>.mat`: trained GPR models (for reuse)
  - CSV outputs: metrics, best point, parity predictions

### Data Mapping Robustness
- `renameToRequired()` (lines 324–345) flexibly maps 9+ column name variants to canonical form
- Handles spaces, dashes, Unicode equivalence (`currentdensigy` → `CurrentDensity`)
- Deduplication for repeated columns post-mapping
- **Critical**: CON may be stored as fraction (0–1) or percentage (0–100); each plot file has local `CON_IS_FRACTION` flag

### Bounds & Domain
- **Engineering bounds** (hardcoded in lines 47–48):
  - `[3, 2, 0.3, -3.2, 0.6, 0.5]` ≤ params ≤ `[6, 12, 0.6, -2.8, 1.5, 4.5]`
- **Data bounds** computed as `min()/max()` of experimental X matrix
- **Final bounds** = intersection, with epsilon check (1e-4) to prevent zero-width intervals

## Extension & Common Tasks

### Modifying Objectives
- Edit lines 87–112 in `main.m` to add new objective types (case statements)
- Register scoring helper function at lines 315–323
- Update `TARGET` variable documentation at line 3

### Retraining for New Data
1. Replace `dataset.xlsx` with new experimental points
2. Rerun `main.m`; data cleaning automatically applies header mapping
3. GPR models automatically refit; BO bounds recomputed
4. All downstream plots use saved payloads — no manual updates needed

### Inspecting Surrogate Quality
- Parity plots are primary diagnostic (5-fold CV)
- Extract R², RMSE, MAE from `metricsTbl` (lines 147–150)
- If R² < 0.7, consider:
  - Adding training data
  - Increasing `ardmatern52` flexibility (check `fitrgp` options)
  - Checking for outliers in raw data

### Partial Dependence Over Multiple Variables
- `pd1D_Fa()` (lines 363–393) is the reference template
- Adapt for other parameters by changing the line `Xs(:,i) = gridvar` and integration anchor
- Turning-point detection via gradient-sign changes + 2nd-order polynomial refinement

## Debugging & Testing Notes

### Data Validation
- Always run lines 15–29 in isolation first; check `height(T)` post-cleaning
- Verify X matrix shape matches expected (N × 6) before GPR fitting
- Confirm bounds are strictly ordered: `lb < ub` (enforced lines 57–69)

### BO Convergence
- `MaxObjectiveEvaluations=400` is empirical; tune based on problem complexity
- `InitialX` populated from unique data rows within bounds; inspect for empty table
- Set `'Verbose',1` to monitor iteration progress and final result

### Plotting Reproducibility
- All plots hardcode aesthetics (font, colors, sizes) for publication consistency
- Figure export: PDF (vector) + PNG (600 dpi) — ensure output dir exists
- Times New Roman font assumed available; fallback to Arial if missing

## File Reference
- [main.m](../main.m): Single-objective BO orchestrator
- [opt_three_obj_bayes_blobalcheck_light.m](../opt_three_obj_bayes_blobalcheck_light.m): Multi-objective & global sampling
- [parity_plot.m](../parity_plot.m): 3-panel 5-fold CV diagnostic
- [plot_BO_convergence.m](../plot_BO_convergence.m): Optimization progress
- [plot_pareto_*.m](../plot_pareto_CONinv_FEinv_extend_GPRnew.m): Pareto front visualization
- [plot_PD_Fa_FE_CON.m](../plot_PD_Fa_FE_CON.m): Partial dependence on Fa
