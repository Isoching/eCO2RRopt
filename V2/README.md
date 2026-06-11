# V2

求解开始时间：2026-06-11 01:37:09 BST
求解结束时间：2026-06-11 01:37:26 BST
总耗时：16.98 s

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

注意：原始数据中 `Q/sccm` 的训练范围为 2.0-12.0，`Vcell` 的训练范围为 -3.2--2.8。V2 按 study range 做了更大范围搜索，因此部分结果属于 surrogate extrapolation。

## 推荐操作参数

重点列出你关注的 `Vcell` 和 `Q/sccm`，同时保留其他变量。

| Recommendation        |   w_FE |   w_J_abs |       Vc |    sccm |     H_E |      W_E |        a |      Fa |   FE_pred |   J_abs_pred |   FE_std |   J_abs_std |   balanced_score | Outside_training_range   |
|:----------------------|-------:|----------:|---------:|--------:|--------:|---------:|---------:|--------:|----------:|-------------:|---------:|------------:|-----------------:|:-------------------------|
| Balanced              |   0.5  |      0.5  | -3.19499 | 10.7109 | 3.06419 | 0.31705  | 1.00425  | 4.21421 |   31.7738 |      426.607 | 0.338933 |     3.05369 |         0.963743 | no                       |
| FE priority           |   0.75 |      0.25 | -3.19819 | 10.8895 | 3.50298 | 0.333895 | 0.646104 | 3.06662 |   33.7478 |      373.331 | 0.202721 |     1.51551 |         0.932549 | no                       |
| J priority            |   0.25 |      0.75 | -3.19499 | 10.7109 | 3.06419 | 0.31705  | 1.00425  | 4.21421 |   31.7738 |      426.607 | 0.338933 |     3.05369 |         0.963743 | no                       |
| Conservative balanced |   0.5  |      0.5  | -3.19499 | 10.7109 | 3.06419 | 0.31705  | 1.00425  | 4.21421 |   31.7738 |      426.607 | 0.338933 |     3.05369 |         0.963743 | no                       |

## Pareto 前沿代表操作点

下表从 FE-J Pareto 前沿中抽取代表点，方便查看不同 FE/J 取舍下的 `Vcell` 和 `Q/sccm`。

| Pareto_point   |       Vc |     sccm |     H_E |      W_E |        a |       Fa |   FE_pred |   J_abs_pred |   FE_std |   J_abs_std |   balanced_score | Outside_training_range   |
|:---------------|---------:|---------:|--------:|---------:|---------:|---------:|----------:|-------------:|---------:|------------:|-----------------:|:-------------------------|
| P01            | -3.19352 |  9.5637  | 3.36955 | 0.306253 | 1.1626   | 4.39758  |   30.7418 |      432.319 | 0.320512 |     2.7384  |         0.951303 | no                       |
| P02            | -3.19499 | 10.7109  | 3.06419 | 0.31705  | 1.00425  | 4.21421  |   31.7738 |      426.607 | 0.338933 |     3.05369 |         0.963743 | no                       |
| P03            | -3.19405 | 11.4663  | 4.00509 | 0.31278  | 0.81451  | 3.46892  |   32.919  |      387.027 | 0.267447 |     2.40179 |         0.936624 | no                       |
| P04            | -3.19819 | 10.8895  | 3.50298 | 0.333895 | 0.646104 | 3.06662  |   33.7478 |      373.331 | 0.202721 |     1.51551 |         0.932549 | no                       |
| P05            | -3.1922  | 11.978   | 3.25707 | 0.32424  | 0.742262 | 2.90424  |   34.2857 |      366.201 | 0.295045 |     2.88064 |         0.924185 | no                       |
| P06            | -3.19743 | 12.5526  | 4.251   | 0.303099 | 0.685888 | 2.5566   |   34.7277 |      359.374 | 0.375982 |     3.16971 |         0.916178 | yes: Q (sccm)            |
| P07            | -3.1919  | 14.0657  | 3.77349 | 0.304929 | 1.12155  | 1.35518  |   35.0622 |      320.043 | 0.878448 |     8.8482  |         0.870042 | yes: Q (sccm)            |
| P08            | -3.17703 | 12.2443  | 3.0176  | 0.302322 | 0.802447 | 1.79752  |   35.9451 |      318.001 | 0.301207 |     3.40776 |         0.867646 | yes: Q (sccm)            |
| P09            | -3.19377 | 13.4568  | 3.02541 | 0.331038 | 1.0541   | 0.771938 |   36.0217 |      296.814 | 0.770073 |     8.96808 |         0.842794 | yes: Q (sccm)            |
| P10            | -3.19637 |  9.98948 | 3.07624 | 0.339413 | 0.792987 | 1.01888  |   36.0458 |      289.014 | 0.398514 |     4.30597 |         0.833645 | no                       |
| P11            | -3.17165 | 14.2688  | 3.33917 | 0.313112 | 0.784034 | 0.565206 |   36.2869 |      270.725 | 1.07912  |    11.9964  |         0.812191 | yes: Q (sccm)            |
| P12            | -3.17305 | 13.7225  | 3.17929 | 0.351398 | 0.621688 | 0.561971 |   36.3085 |      258.097 | 0.831555 |     9.7512  |         0.797379 | yes: Q (sccm)            |

## 交叉验证指标

| Objective   |       R2 |    RMSE |     MAE |
|:------------|---------:|--------:|--------:|
| FE          | 0.996299 | 0.47229 | 0.31368 |
| J_abs       | 0.996291 | 6.02038 | 3.57887 |

## 训练集/验证集/测试集指标

使用固定随机种子划分为 70% train、15% validation、15% test。下表中的模型只用 train 集训练，再分别预测三个集合。

| Split      | Objective   |       R2 |        RMSE |         MAE |   N |
|:-----------|:------------|---------:|------------:|------------:|----:|
| Train      | FE          | 1        | 3.66843e-06 | 2.67718e-06 |  70 |
| Train      | J_abs       | 1        | 4.94972e-05 | 3.69798e-05 |  70 |
| Validation | FE          | 0.996361 | 0.472946    | 0.338793    |  15 |
| Validation | J_abs       | 0.996551 | 6.44314     | 4.1245      |  15 |
| Test       | FE          | 0.994904 | 0.676029    | 0.450724    |  15 |
| Test       | J_abs       | 0.997389 | 3.84727     | 3.10369     |  15 |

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
