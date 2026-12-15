# 敏感性分析：DC/HCC 的治疗方案，SOF/VEL（现行方案）vs SOF/VEL + RBV（2026-11-26）

`scripts/scenarios_2026.R --regimen` 的生成结果。与 `output/scenarios_2026/` 使用同一后验、同一 2,000 个抽样（`--sample-seed 20261005`），J 治疗覆盖率 99.995%，运行到 2050 年。NC/CC 的 SVR 不变（0.979，不用 RBV）。

| 子目录 | DC 的 SVR | HCC 的 SVR | 药物费用 | 命令参数 |
| --- | --- | --- | --- | --- |
| 主分析（`output/scenarios_2026/`） | 0.549（无 RBV） | 0.882（有 RBV） | 只算 SOF/VEL | — |
| `norbv/`（SOF/VEL，现行方案） | 0.549 | 0.549 | 只算 SOF/VEL | `--regimen norbv --out-dir output/scenarios_2026_regimen/norbv` |
| `rbv/`（SOF/VEL + RBV） | 0.882 | 0.882 | SOF/VEL + 每个 DC/HCC 疗程 S$2,209.2 利巴韦林 | `--regimen rbv --out-dir output/scenarios_2026_regimen/rbv` |

- 用户决定（2026-11-25）：两组在 DC 和 HCC 用一致的方案（主分析不变）；RBV 组加利巴韦林费用。
- 利巴韦林价格：每片 200 mg S$5.26（新加坡网上零售药房 sgmeds.com，Rebetol，2026-11-25 访问；网站未注明币种，按新币计；未找到公立医院或卫生部价格），1,000 mg/日 × 12 周 = 420 片 = S$2,209.2（EASL 2020：SOF/VEL + RBV 12 周）。见 `output/scenarios_2026/cost_evidence.csv` 和配置 `ribavirin_course_sgd`。
- DC/HCC 开始治疗数由 `sim.cpp` 新增的事件列（494–497）计数，输出列 `advanced_stage_starts`。
- 每个子目录的文件与 `output/scenarios_2026/` 相同（不含图）。

## 主要结果（中位数）
- 方案对结果影响很小，各目标的达标情景与主分析完全相同（5 个有限情景达到发病目标；只有无上限筛查达到两个目标）。
- 2030 年肝病死亡降幅（无 RBV / 有 RBV）：J-only 22.1% / 22.2%；8000/年 F25% 43.5% / 46.1%（主分析 44.0%）；无上限筛查 72.0% / 71.0%。
- 无上限筛查在 2030 年有 RBV 反而略低：RBV 在 2026–2027 年多避免约 22 例死亡，被救活的人（已治愈，但肝病死亡风险仍为 ψ 倍，且仍可进展到 HCC）之后几年死亡，使 2030 年的年度死亡略高；2026–2050 累计仍是 RBV 避免更多（相对无治疗 3,091 vs 3,084）。已用一个让治疗中人群也进展的临时模型版本检验，这一现象仍存在，因此不是"治疗期间不进展"造成的。
- RBV 组预算更低（无上限筛查 2026–2050 S$530.2M vs 无 RBV S$545.9M），因为治愈率更高，需要再次治疗的人更少（疗程 11,032 vs 11,494）。
- 区间只反映后验参数不确定性。论文：S1 Text 第 18 节，表 V。
