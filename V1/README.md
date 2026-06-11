# V1

输出整理时间：2026-06-10 00:14:31 BST

## 当前模型结果

本次整理以当前磁盘上的结果文件为准，来源目录为 `python_eCO2RRopt/fig_out_single_py/`。当前 Python 模型已完成 `SUM1` 单目标优化，目标函数为同时提升标准化后的 `FE`、`CON` 和 `|CurrentDensity|`：

`SUM1 = FEz + CONz + JAz`

当前最优点如下：

| H_E | sccm | W_E | Vc | a | Fa | FE | CON | CurrentDensity |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 7.139709 | 0.3 | -3.2 | 1.5 | 4.5 | 25.444917 | 32.358760 | 375.740754 |

说明：原始数据列名为 `CurrentDensigy`，代码中已映射为 `CurrentDensity`，并以绝对值 `|CurrentDensity|` 参与建模和优化。

## 模型精度

5-fold cross validation 指标如下：

| Objective | R2 | RMSE | MAE |
|---|---:|---:|---:|
| FE | 0.996522 | 0.457811 | 0.319704 |
| CON | 0.989176 | 0.881957 | 0.527765 |
| \|J\| | 0.994627 | 7.246068 | 3.901725 |

## 鲁棒性结果

围绕当前最优点进行了 2000 次局部扰动 Monte Carlo 评估，扰动尺度为每个变量范围的 2%。

| Metric | Value |
|---|---:|
| count | 2000 |
| mean | 6.197790 |
| std | 0.137929 |
| min | 5.385247 |
| p5 | 5.901829 |
| median | 6.252370 |
| p95 | 6.321373 |
| max | 6.322892 |

## 搜索范围

| Variable | Lower bound | Upper bound |
|---|---:|---:|
| H_E | 3.0 | 6.0 |
| sccm | 2.0 | 12.0 |
| W_E | 0.3 | 0.6 |
| Vc | -3.2 | -2.8 |
| a | 0.6 | 1.5 |
| Fa | 0.5 | 4.5 |

## 已输出文件

当前所有结果已复制到 `V1/current_results/`：

| File | Purpose |
|---|---|
| `single_obj_SUM1_best.csv` | 当前最优参数与预测输出 |
| `single_obj_SUM1_metrics.csv` | 5-fold CV 指标 |
| `plot_payload_SUM1.pkl` | 画图和后处理 payload |
| `pareto_inv_SUM1.png` | Pareto inverse plot 图片 |
| `pareto_inv_SUM1.pdf` | Pareto inverse plot PDF |
| `parity_triptych_SUM1.png` | FE / CON / \|J\| parity 图 |
| `parity_triptych_SUM1.pdf` | FE / CON / \|J\| parity 图 PDF |
| `pd_Fa_SUM1.png` | Fa 对 FE、CON 的 partial dependence 图 |
| `pd_Fa_SUM1.pdf` | Fa partial dependence PDF |
| `bo_convergence_SUM1.png` | Bayesian Optimization 收敛曲线 |
| `bo_convergence_SUM1.pdf` | Bayesian Optimization 收敛曲线 PDF |
| `robustness_hist.png` | BO 最优点与全局 surrogate refine 点的鲁棒性对比直方图 |

运行日志已复制到 `V1/logs/`：

| File | Purpose |
|---|---|
| `run_output.txt` | 主优化流程运行日志 |
| `run_all_plots_output.txt` | Pareto 和 robustness 图生成日志 |

原始结果文件生成时间：

| File | Original modified time |
|---|---|
| `single_obj_SUM1_best.csv` | 2026-02-04 23:12:44 GMT |
| `single_obj_SUM1_metrics.csv` | 2026-02-04 23:12:52 GMT |
| `plot_payload_SUM1.pkl` | 2026-02-04 23:12:52 GMT |
| `parity_triptych_SUM1.png` | 2026-02-04 23:12:53 GMT |
| `parity_triptych_SUM1.pdf` | 2026-02-04 23:12:54 GMT |
| `pd_Fa_SUM1.png` | 2026-02-04 23:12:54 GMT |
| `pd_Fa_SUM1.pdf` | 2026-02-04 23:12:54 GMT |
| `bo_convergence_SUM1.png` | 2026-02-04 23:12:54 GMT |
| `bo_convergence_SUM1.pdf` | 2026-02-04 23:12:54 GMT |
| `pareto_inv_SUM1.png` | 2026-02-05 12:25:05 GMT |
| `pareto_inv_SUM1.pdf` | 2026-02-05 12:25:07 GMT |
| `robustness_hist.png` | 2026-02-05 12:25:21 GMT |

## 当前模型已完成的工作

1. 读取并清洗 `dataset.xlsx`，当前数据集为 100 行、9 列。
2. 将输入变量设为 `H_E, sccm, W_E, Vc, a, Fa`。
3. 将响应变量设为 `FE, CON, |CurrentDensity|`。
4. 为三个响应变量分别训练 Gaussian Process surrogate model。
5. 对 `SUM1` 目标执行 120 次 Bayesian Optimization。
6. 输出当前最优参数和对应预测结果。
7. 完成 5-fold cross validation，并生成 parity 图。
8. 完成 BO 收敛分析，并生成收敛曲线。
9. 完成 `Fa` 的 partial dependence 分析。
10. 完成 surrogate sampling Pareto inverse 图。
11. 完成最优点附近的 Monte Carlo 鲁棒性评估。
12. 完成 BO 最优点和 global surrogate refine 点的鲁棒性直方图对比。

## 注意事项

`run_output.txt` 末尾打印的最优点为 `sccm=7.323283, FE=25.629266, CON=31.820505, CurrentDensity=378.625487`，与当前 `single_obj_SUM1_best.csv` 和 `plot_payload_SUM1.pkl` 中保存的最优点略有不同。当前报告采用磁盘上结构化结果文件 `single_obj_SUM1_best.csv` 和 `plot_payload_SUM1.pkl` 的数值作为正式结果。

当前 Python 转换版本只实现了 `SUM1` 目标；`FE`、`CON`、`JABS`、`SUM2`、`WSUM` 等目标在 `main.py` 中尚未实现完整优化路径。
