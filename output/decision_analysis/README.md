# 策略选择（决策分析；2026-12-22 改版）

`scripts/decision_analysis.R` 的**生成结果**。输入是各监狱治疗史运行的逐抽样累计结局 `scenario_cumulative_draws.csv`（及同目录的 `scenario_definitions.csv`、`scenario_2030_draws.csv`、`scenario_annual_services_costs.csv`、`draw_validity.txt`）：主分析 `output/scenarios_2026/`（J 从 2026 年起），以及存在时的 `output/scenarios_2026_j2019/`、`output/scenarios_2026_jcov/{j000,j050,j090}/`。命令：`Rscript scripts/decision_analysis.R --root .`（约 25 秒）；`--out-dir` 改输出目录，`--runs label=dir,...` 指定其他运行（如新情景族的小规模试跑）；标签 `main@2100=<dir>` 把额外终止年份运行（截断检查）的新时间范围并入 `main`，不另成一个治疗史。`logs/redesign_20261223.sh` 用 `--runs` 列出全部治疗史、`main@2100=output/scenarios_2026_end2100` 及 `money=output/scenarios_2026_money`（金额预算模式作为单独一行“治疗史”报告）。脚本不删除本目录中的旧文件。

## 方法（依 `docs/structured_prompt.md` 第 8 项）

- **统一折现**：事件（新感染、肝病死亡）、F/X 抗体检测数和项目预算全部按 3%/年折现到 2026 年，所有规则用同一口径（旧版前沿和预算规则用未折现事件对折现成本，已改正）。折现事件优先取逐抽样列（`scenarios_2026.R` 写出的 `discounted_<事件>_vs_no_treatment_2026_<h>`，或 `<事件>_disc_2026_<h>`）；没有时由 `scenarios_2026.R` 的“每避免一例成本”（= 折现成本 ÷ 折现避免数）精确反推。
- **策略集**：从文件读取，不写死情景编号。`family`（与 `scenarios_2026.R` 一致：static、static_spill、two_phase、two_phase_rev、static_equal_slot、greedy；control = J-only；ideal = 无上限）取自抽样文件或 `scenario_definitions.csv`，缺省时由 `scenario_type` 推出（finite → static）。**池（pool）** = 年度检测容量（`<n> tests/yr`），或在金额预算模式（定义文件 `budget_mode = money`、`annual_budget_sgd`）下为年度 S$ 上限；无上限为 `uncapped`。
- **主规则 1：机会约束下最低成本**。WHO 2030 目标为机会约束：P(达标) ≥ 0.9（主），另报 0.8；在满足约束的策略中取期望折现项目预算最低者（平局取更多肝病死亡避免）。目标分别为双目标、发病、死亡；在每个池内及全部策略中各选一次。没有可行策略时报告 P(达标) 最高的策略及其概率。所选策略附每检测、每疗程、每 S$ 指标。
- **主规则 2：λ* 翻转表**。在同一池内，以 得分 = 肝病死亡避免 + 新感染避免/λ（λ = 每例死亡折合的新感染数）取最优；λ 不由分析者固定（**不再使用 w = 0.28**），而报告最优策略发生改变的 λ 值，按 池 × 时间范围（2030、2040、2050，若有 2100 也包括）× 监狱治疗史。策略集为全部及仅静态对照（static、static_spill、static_equal_slot）。每段给出 `to_strategy`（λ 低于 `lambda_star` 时改选的策略）及该段策略的每检测、每疗程、每 S$ 指标。另报 λ ∈ {1, 2, 5, 10, ∞} 下的最优策略和各抽样中同为最优的比例。
- **主规则 3：预算上限与成本效果前沿**（均为折现均值）。预算规则：期望成本 ≤ 上限，或 P(成本 ≤ 上限) ≥ 0.9/0.8，取效益最大者。前沿：强劣势、扩展劣势（Cantor 1994）及增量成本效果比。
- **指标**：后验均值（规则所用的期望值）、中位数及 95% UI；每 1,000 次折现 F/X 检测的避免数（相对 J-only）、每 100 个折现 F/X 疗程的避免数（相对 J-only；`fx_courses_disc`）、相对 J-only 的每避免一例增量成本、相对无治疗的每避免一例成本（均为均值之比）。疗程数只报告，**不再作为准则**（与药费重复计算）。
- **检测数、疗程数来源**（`tests_source`、`courses_source`）：逐抽样折现列（`fx_antibody_tests_disc_2026_<h>` 或 `discounted_fx_antibody_tests_2026_<h>`，疗程同理 `fx_treatment_courses`）优先；其次逐抽样未折现列 `fx_antibody_tests_2026_<h>`、`fx_treatment_courses_2026_<h>` × 折现比（年度服务文件覆盖到该年时用该策略中位年度序列的比，否则用等额年度序列的比，对分阶段或贪心规则为近似）；旧运行才用近似值（标注 `approximate:`）：年度服务文件中位数之和、名义容量 × 折现年数（仅检测数模式，金额模式和无上限为 NA）、相对 J-only 的全层增量疗程 × 等额折现比。
- **探索性 TOPSIS**（仅补充材料）：准则 = 折现新感染避免、折现肝病死亡避免、P(双目标达标)、折现预算；Pareto 有效集内等权 TOPSIS，逐抽样重复及 1,000 组单纯形随机权重（种子 20261112）。排名依赖所比较的策略集（存在秩反转），不作为决策规则。

## 文件

- `decision_criteria_summary.csv`：监狱治疗史 × 时间范围 × 策略的指标（均值、`_median`、`_lo`、`_hi`）、P(双目标/发病/死亡达标)、每检测/每疗程/每 S$ 指标、`family`、`pool`、`tests_source`。
- `chance_constrained_choice.csv`：机会约束最低成本选择（`target` × `p_required` × `pool`；`p_chosen_cheapest_feasible` = 所选策略在各抽样中为可行集最便宜的比例）。
- `lambda_flip_table.csv`：λ 翻转表（每段：策略在 λ ∈ (`lambda_min`, `lambda_max`] 时最优；`lambda_star` = 翻转点）。
- `lambda_grid_choice.csv`：λ 网格上的最优策略及抽样一致比例。
- `budget_rule.csv`：预算上限规则（`rule` = expected、p0.9、p0.8）。
- `efficiency_frontier.csv`：折现成本对折现效益的前沿。
- `exploratory_topsis_summary.csv`、`exploratory_topsis_weight_sensitivity.csv`：探索性 TOPSIS（集合 `main`；以及 `jgrid` = 主分析 × J 覆盖率）。旧的 `topsis_weight_sensitivity.csv` 不由脚本删除；`scripts/figures.py`、`docs/result/build.py`、`scripts/paper/facts.py` 改读新列名（`history` 代替 `set`、`*_disc` 效益、TOPSIS 移到 exploratory_ 文件）之前，重跑本目录会使它们失配（阻塞依赖）。
- `decision_source.txt`：输入目录、抽样数、时间范围、折现与约束设定。
- `decision_frontier.png/.svg`、`decision_topsis.png/.svg`：由 `scripts/figures.py` 生成（读取旧列名，需随本版更新）。

## 主要结果

本目录中的 CSV 仍是 2026-11-12 旧方法的结果（未折现事件、含疗程准则、TOPSIS 为主规则），须按上述命令重跑后更新本节。

局限：项目预算不含 DC/HCC 后续照护及其节省；不使用 QALY；机会约束的概率只反映后验参数不确定性。
