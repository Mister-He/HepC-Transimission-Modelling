# 2026–2030 HCV 筛查容量政策分析

> **说明（2026-12-31 更新）**：本目录是 2026-12-23 设计（拟合 `r_20261223_dfx11000`，`logs/dfx11000_20261223.sh`，含 `static_spill` 等全部策略族）的输出。2026 年 11 月旧设计（D + F = 11,000、柬埔寨注射比例、合计 105、`r_20261103_agepop`）的描述和结果表已删除（技术审计 SCN-09）；“费用证据与记账”及之后各节的设计说明仍适用，但其中的数字来自旧设计。当前数字以 `docs/result/Supplementary Information.md`（S1–S7）、`docs/result/results-ledger.tsv` 和 `MANUAL.md` §6、§10.5 为准。2026-12-31 技术审计的新增运行（`output/scenarios_2026_audit/` 及各结构变体文件夹）见 `output/README.md`。

这里是 `scripts/scenarios_2026.R` 的**生成结果**（主分析），不是新加坡实测人数或已公布政策。输入是 `data/scenario_policy_config.json`、Nelder–Mead 后验众数 `output/calibration/r_20261223_dfx11000/fit.rds` 和参考 MCMC 后验 `output/calibration/mcmc_reference/mcmc_draws.csv`。13 个校准参数：6 个接触尺度（对数先验 N(0, 1.5)）、6 个进入尺度（对数半正态 SD 2.5，尺度 1–100）和首次逮捕倍数 `c`（首次逮捕率 = `c` × 再逮捕率，对数先验 N(0, 0.5)，`c` 0.5–100）；先验固定，不依赖数据。进入 D = 进入尺度 × CNB 2015 年新吸毒者数 × 注射比例 8.22%（香港 CRDA 2015 各毒品注射比例按新加坡 2015 年新吸毒者主要毒品加权，各年龄相同），保持 2015 年水平。拟合目标：年龄别监狱血清阳性率 Beta(p·φ, (1−p)·φ)，φ = 100；首次逮捕代理数（CNB 2015 × 8.22% 取整，合计 108）的年龄构成（多项分布）和总数（负二项，size 5）；Teo 等 2019 年社区注射吸毒者估计 11,000（95% CI 6,500–17,000）对模型 D + F + X，对数正态 SD 0.2453。Quaye 2023 的 3,470 是变体 `quaye3470`，柬埔寨注射比例是变体 `share_cambodia`。非肝病死亡 = 2015 年一般人口死亡率 × 4.73（u、r），病毒血症者（a、c、t）× 4.73 × 1.47；肝病死亡只来自 DC/HCC，不乘 SMR；ψ 只作用于已治愈者（r）的肝病死亡。每个数字是 2,000 个后验抽样的中位数及 95% UI，只反映后验参数不确定性。主分析 2026 年前没有治疗，J 治疗与 F/X 筛查同时从 2026 年开始（2019 年起的 J 历史见 `output/scenarios_2026_j2019/`）。

另有两组运行（同一后验、同一抽样种子）：
- `output/scenarios_2026_jcov/`：J 年启动概率 0%（`j000`）、50%（`j050`）、90%（`j090`）× 17 个情景，与本目录（99.995%）合成 68 个组合；热图 `jcov_heatmap.png`。
- `output/scenarios_2026_j2019/`：敏感性分析，J 治疗从 2019 年开始（原设计），F/X 筛查仍从 2026 年开始。

## 情景与口径

所有情景覆盖全龄，2026 年起（敏感性分析为 2019 年起）J 的慢性感染 `c→t` 启动率相同、无年度容量约束；F/X 新增筛查和治疗从 2026 年开始，所有政策从同一 2026 年初状态分支。D 治疗设定保持原样。J 无竞争事件时一年启动概率假设为 99.995%，F/X 为 99%；连续时间启动率有限，死亡、释放及其他转移会影响真实启动。已在治 `t` 按原模型继续完成；再治疗消耗新的名额。输出是**预期疗程启动次数**，可能含同一个人多次启动。

有限情景为每年 F/X 合计筛查 **600、1000、2000、5000、8000** 人，F 获得 25%、50% 或 75%，共 15 项。各层未用名额不互转。另有 J-only 对照及无筛查资源上限的理想情景。600 人量级参照 [MOH 2025 年 HCSA–ETT 讲话](https://www.moh.gov.sg/newsroom/speech-by-mdm-rahayu-mahzam--minister-of-state--mddi--and-moh--at-the--educate--test--treat-----mou-signing-ceremony-between-hcsa-highpoint-and-ttsh/)；上述年度容量与 F/X 分配均为**本研究政策假设**，不是 HCSA 已公布的分层计划。

每年年初对 F/X 各取 `N=u+a+c+r`，排除正在治疗者；实际抗体筛查 `S=min(年度名额,N)`，RNA 确证次数为 `S(a+c+r)/N`，RNA 阳性期望数为 `S(a+c)/N`，仅慢性者的年度启动配额为 `K=S c/N`。零分母的这些量均为零。年度配额只在年初生成一次，求解器严格控制全年 `c→t` 启动总数不超过 K；另一层及 J 不受影响。`Inf` 只表示筛查资源不限制，每年年初符合条件者最多筛查一次，实际服务数和费用保持有限。

这是一种**聚合容量近似**：`a+c+r` 近似抗体阳性，不代表真实抗体检测结果；模型未追踪个人筛查史、确诊后队列或逐人治疗联接，同一人在不同年份可能再次被估算筛查。模型只对慢性 `c` 启动治疗，急性 `a` 不计入治疗容量。RNA 检测人数和 RNA 阳性人数不能混同。F/X 未用名额不自动转移。

2030 年目标沿用原模型的 WHO 式相对影响门槛：**模型总体**年度新感染事件流量较 2015 年下降至少 80%，HCV 相关死亡事件流量下降至少 65%，两者均通过才标为 PASS。新感染含再感染；HCV 死亡 = DC/HCC 的肝病死亡（WHO 目标所计的 HCV 相关肝硬化和肝癌死亡；2026-11-03 起为主结局）；单位是**每个日历年内的例数**（对每日求解输出按梯形法则累加；2015 年为校准平衡点上一年的例数），不是每人年发生率。F/X 子群另列，不能等同新加坡全国。缺少可算指标时标为 Unknown。国家消除验证仍须其他全国指标，见 [WHO 验证指南](https://www.who.int/publications/i/item/9789240078635)。

## 结果摘要

旧设计的结果表和结果段落已删除（技术审计 SCN-09）。当前结果见 `scenario_2030_summary.csv`、`scenario_cumulative_summary.csv` 和 `MANUAL.md` §6、§10.5。

**ψ 更新（2026-11-04，作者决定）**：治愈后肝病死亡比 ψ 只作用于已治愈者（r），治疗中（t）保持未治疗死亡率；ψ_DC = 0.40（0.17–0.96，Pageaux 2022，肝病相关死亡 HR），ψ_HCC = 0.34（0.13–0.88，Dang 2020 肝病相关死亡 HR）。2015 年前无人治疗，校准不受影响（当时的 Nelder–Mead 重跑结果完全相同）。

无容量上限是理想压力测试，不是已证实可交付的服务规模。没有一般人口模块，不能从模型总体推断全国。

**为什么低容量情景后期只启动几十次？**（以下数字来自更早模型版本的单一参数点，仅作机制说明。）以 600/年、F/X 各 300 为例，2030 年初 F 仍有慢性感染约 34.8 人，X 约 1122.8 人；但非在治可筛查基数分别约 1550.1 和 14515.6。因此年初生成的启动配额仅 `300×34.8/1550.1=6.74` 与 `300×1122.8/14515.6=23.21`，合计约 **29.94 次**。病例没有消失，而是只有一小部分筛查名额预计落在慢性感染者身上。`scenario_treatment_starts.png` 用分面标题表示筛查名额、虚线表示推导出的治疗配额、实线表示真实启动；两线重合表示配额用满。更大筛查能力可显著提高启动，但 2030 年后仍留有慢性感染者，且现实诊断联接并非完美。

## 费用证据与记账

仅计 **2026–2030 完整日历年** F、J、X 的检测、会诊及治疗。主分析 2026 年前无治疗；敏感性分析中 2019–2025 的 J 治疗仍影响传染病状态，但**历史费用不纳入任何成本图或累计表**。每年费用以 2026 年为基准折现 3%：`C_y/(1.03)^(y-2026)`；服务次数不折现。图及累计汇总均为折现 **2026 SGD**。为满足用户给定药价，模型将 2019 年文献的美元周价以及 2025/2026 年公开服务收费原值平移到 2026 年，没有做 CPI 上调；这是统一的**模型价格假设**，不代表真实 2026 年 payer 净成本。

[Wong 等 2019 年新加坡 GT3 经济评价](https://onlinelibrary.wiley.com/doi/full/10.1002/jgh3.12139)（DOI: 10.1002/jgh3.12139）在 **SOF+VEL 替代情景**使用折扣价格 **USD 2,577/周**；其基准方案是 SOF+DAC+RBV，不能混写。按本分析指定的 12 周，纯药费 `2577×12=USD 30,924/疗程`。用[新加坡统计局 2025 年平均汇率](https://data.gov.sg/datasets/d_b09aeaf8eb591c4bfe347b66148c6b53/view) `1 USD=1.3066 SGD`，得 **S$40,405.2984/疗程**。该文摘要另写 USD 32,325/12 周，与全文周价乘 12 不一致；本文明确使用用户指定的**全文周价**，也不把文中的 USD 35,668“达到 SVR 的总治疗成本”当作纯药价。发表年份 2019 用作价格年份代理，文中未提供可核实的净采购价。SOF/VEL 为 400/100 mg 每日一次；模型按 12 周单药、RBV-free DC 效果分支计算。如果实际分期需 RBV 或不同疗程，成本和疗效均需重算。[Singapore ACE](https://www.ace-hta.gov.sg/healthcare-professionals/ace-technology-guidance/drug-guidance/direct-acting-antiviral-agents-for-treating-chronic-hepatitis-c/)公布药物指导与补贴信息，但未公开本分析可用的协商净价；本单价**不是新加坡政府采购价**。

其他单价：抗体检测 S$25.31/次与会诊 S$25/次，取自 [NHG DSC 公开收费](https://www.nhghealth.com.sg/nsc/about-dsc-clinic/dsc-patient-information/dsc-services/clinic-charges/)；RNA 检测 S$307/次，取自 [Parkway 2025 年送检价](https://www.parkwaylabs.com.sg/docs/parkwaylablibraries/test-catalogues/send-out-test-price.pdf)。这些收费代理未验证为 healthcare payer 实际资源成本。`cost_evidence.csv` 记录单位、币种、年份、换算、DOI、来源与 0.5–1.5 倍示例范围。没有额外随访、SVR12、纤维化评估、导航、人力扩容或 GST 成本，因而总额并非完整项目预算。

F/X：实际筛查一次计一次抗体检测，抗体阳性期望数计 RNA 检测；每次**真实治疗启动**计一次治疗前会诊与完整 SOF/VEL 疗程，按启动所在年份及 stratum 一次性入账。J：与 F/X 筛查同一规则，2026–2030 每年对所有非在治入狱者（u、a、c、r）计一次抗体检测，对其中抗体阳性者（a、c、r）计一次 RNA；每次真实 J `c→t` 启动计一次会诊及完整疗程。这是简化核算假设，不代表同一个人一定完成串联检测；重复入狱可能再次计费。在 J 启动后转至 F/X 的同一疗程不重复计启动或药费。治疗失败或再感染后新启疗程则重新计费。J-only 对照同样包含 **2026–2030 J 的费用**；增量费用定义为政策折现总额减去 J-only 折现总额。

## 长期结局（2026–2050）与每避免一例结局的成本（2026-11-12 新增）

同一次运行把全部 17 个情景和无治疗反事实延长到 `end_year` = **2050**（`data/scenario_policy_config.json`）；WHO 达标判断仍在 **2030** 年（`WHO_YEAR`），2030 年的所有结果与延长前逐字节相同。进入 D 的人数到 2050 年仍保持 2015 年水平（观测进入敏感性分析保持 2025 年水平，但该敏感性分析未重跑，仍只到 2030）。

- **累计结局**（每个抽样先算，再取中位数与 95% UI）：2026–2030、2026–2040、2026–2050 的新感染与肝病（DC/HCC）死亡总数，以及相对**无治疗**和相对 **J-only（现状对照）** 的避免数。避免数**不折现**。
- **项目预算**：只含检测、会诊和 DAA 药费（折现 3% 至 2026 年），**不含** DC/HCC 的后续照护费用，也不含避免疾病带来的节省。
- **每避免一例的成本**：相对 J-only 的增量项目预算 ÷ 相对 J-only 避免的结局数（结局按同一折现率折现）；某抽样避免数 < 1 时记为 NA。
- 主要结果（2026–2050，中位数）：J-only 相对无治疗避免新感染 11,751、肝病死亡 1,974（其中 93% 发生在 2030 年后）。相对 J-only，8000/年 F75% 多避免肝病死亡 596，增量预算 S$54.8 百万，每避免一例肝病死亡约 S$134,000；8000/年 F25% 多避免 1,034，约 S$229,000/例；无上限筛查多避免 1,593，约 S$267,000/例。600–2000/年 F75% 的增量预算 95% UI 跨 0（预防的感染减少了以后的疗程）。
- 肝病死亡中位数降到 2015 年 35% 的年份：无上限 2028、8000/年 F25% 2035、8000/年 F75% 2040、J-only 2047。

## 政策族与新增输出（2026-12-22 改版；已由 `logs/dfx11000_20261223.sh` 重跑）

- **政策族**（`family` 列，`scenario_definitions.csv` 新增 `family`、`phase1_f_share`、`phase2_f_share`、`phase_years`、`spillover`、`cell_mode`、`lambda`、`equal_slot_of`、`budget_mode`、`annual_budget_sgd`）：`control`、`static`（原 15 个，未用名额不互转；`relapse_rate` 0 时逐抽样结果与旧版完全相同）、`ideal`、`static_spill`（`S{K}_F{pp}_sp`）、`two_phase`（`S{K}_TP…`）、`two_phase_rev`（`S{K}_TR…`，X 优先对照）、`static_equal_slot`（`S{K}_EQ…`，与正向两阶段规则名义 F 名额相同）、`greedy`（`S{K}_GL{λ}`）。容量 600、1000、2000、5000、8000 及无上限。
- `cell_values.csv`、`cell_values_draws.csv`：贪心规则的样本外输入（`scripts/cell_values.R`；训练抽样不含评估抽样）：每疗程价值（仅 J 治疗路径上的脉冲实验，与容量无关）和规则自身路径上的预期每次检测疗程数 `yield_<视野>_L<λ>`（同一规则在全部训练抽样上同步运行的后验均值）；贪心排序 = 每疗程价值 × 该产出，记录 `variant`、`exclude_seed`、`exclude_draws`、`posterior_files`、`j_start_year`、`j_probability`，与本次运行不符时 `scenarios_2026.R` 拒绝使用。`greedy_cell_allocation.csv`：贪心规则逐年逐细胞的检测与启动。
- `scenario_cumulative_draws.csv` 在原列之后按时间范围 `<h>` 追加：`fx_antibody_tests`、`fx_treatment_courses`、`discounted_fx_antibody_tests`、`discounted_fx_treatment_courses`、`discounted_{infections,liver_deaths}_averted_vs_{no_treatment,j_only}`、每 1,000 次检测及每疗程避免数、`f_test_share`（实际 F/X 抗体检测中 F 的比例）；`family` 为最后一列。
- `draw_validity.txt` 每行一个“键 值”：另含 `variant`、`fit_relapse_rate`、`budget_mode`、`families`、`cell_values`（相对仓库路径，空格写作 %20）、`greedy_horizon`、`greedy_value`（`plan` 主分析；`lagged` 敏感性：上一年观察到的每次检测疗程数）、`greedy_discounted`。

## 文件与限制

- `scenario_cumulative_draws.csv`：逐抽样累计结局（2026–2030/2040/2050，相对无治疗及 J-only 的避免数、项目预算、增量预算、疗程数、每避免一例成本）；`scenario_cumulative_summary.csv`：其中位数、`_lo`、`_hi`；`scenario_trajectories_long.csv`：2015–2050 年度发病/死亡及相对 2015 比值（含无治疗）；`long_horizon_trajectories.png/.svg`：论文图 6。
- `scenario_definitions.csv`：17 个情景、顺序和配额；`scenario_trajectories.csv`：2015–2030 年每个日历年内的发病/死亡例数与目标轨迹；`scenario_2030_summary.csv`：目标、服务量、折现费用及敏感性值（`scenario_2030_draws.csv` 为逐抽样关键结果，`draw_validity.txt` 为有效抽样数），每个指标含中位数、`_lo`、`_hi`（95% UI）及 `*_text` 格式化文本和 `joint_pass_probability`。
- `scenario_annual_services_costs.csv`：仅 2026–2030 年 F/J/X 的服务、年度名义审计费用、折现费用及逐年累计折现费用；`scenario_treatment_summary.csv`：未折现启动、完成与治愈；`target_scenario_treatment_summary.csv`：达标子集。`scenario_results.xlsx` 汇总主要表。
- `no_treatment_trajectory.csv`：无任何治疗反事实（2015–2030）的发病／死亡年度事件及相对 2015 比值（中位数及 95% UI），作为参照。`paper_fig1_schematic.png`–`paper_fig4_f_pool.png`：论文图，由 `scripts/figures.py` 从本目录 CSV 生成。
- `scenario_target_trajectories.png`：参照 `old_trajectory.png` 的左右组合图；左侧为 2015–2030 发病／死亡年度事件相对 2015 年的轨迹，右侧为 17 个情景的 2030 年降幅及门槛。`scenario_target_heatmap.png`：17 个情景的分项目标。
- `scenario_cost_composition_pies.png`：J-only status quo 参照及所有死亡目标中位数达标情景的成本组成（2×3 网格，共用图例），单行排列；大扇区内部、窄扇区外部用引线标注百分比。`scenario_cumulative_costs.png`：折现费用与未折现启动左右图；`scenario_treatment_starts.png`：年度 F/X 启动与配额。其余图展示累计疗程、容量利用、筛查级联和年度成本。当前生成图均已去掉底部说明小字，完整方法口径保留在本文件。

本结果的不确定区间只来自参考 MCMC 后验，未传播筛查接受率、诊断联接、药价或服务容量的不确定性。模型把筛查接受和确证、治疗联接视为理想，未验证年筛查 5000–8000 人或更多的相应药品、会诊、监狱释放转介的真实可行性。决策前需取得实际 F/J/X 入组和复检人数、RNA 确诊、转介与疗程完成数据，以及新加坡支付方净采购和服务资源成本；当前 PASS 是模型条件结果。成本图中堆叠分段为各 stratum 的中位数，标注的总额为总成本中位数，二者可能略有差异；饼图份额由各费用项中位数归一化。
