# 三人共发明的单纯形与技术重组

**Beyond pairwise ties: Inventor simplicial closure and technological recombination in U.S. patents**

## 运行

Notebook 已内嵌四张论文图和回归汇总，打开即可查看。

1. 在 Python 3.14 环境中运行 `python -m pip install -r requirements.txt`。
2. 在 R 中运行 `install.packages(c("fixest", "data.table"))`，并确保终端可调用 `Rscript`。也可在 Notebook 中设置 `R_SCRIPT`。
3. 在项目目录启动 JupyterLab，打开 `USPTO_Simplicial_Closure.ipynb`。默认从项目下的 `data/` 读取原始表。若数据存放在其他位置，可设置环境变量 `USPTO_DATA_ROOT` 或修改 Notebook 第一段代码中的 `DATA_ROOT`，随后运行全部单元。

默认从原始表运行。已有回归结果时，可在第一格将 `EXISTING_RUN` 设为 `"latest"`，或填写 `results/` 中指定的运行目录名。

只重绘图表时，将原运行目录的 `model_inputs/main.csv`、`tables/coefficients.csv` 和 `tables/model_stats.csv` 一起放回 `results/<run>/`，在 Notebook 第一格指定该运行目录名，然后运行绘图单元。用同一次运行的三个文件，绘图会核对图表样本与主模型 B2 的样本量。已有这三个文件时，绘图只需要 R 和 `data.table`。

数据准备、回归和绘图在独立进程中运行。Notebook 中的 `DATA_THREADS` 和 `R_THREADS` 分别控制 Arrow 线程及 R 的计算线程，默认分别为 4 和 8。

| 本地输入相对于 DATA_ROOT | 字段 |
|---|---|
| `02_core/patent.parquet` | `patent_id`。若含 `patent_type`，仅取 `utility`。没有类型列时，此表须已限定为美国实用专利。 |
| `02_core/patent_dates.parquet` | `patent_id`、`patent_date` 或 `grant_date`、可选的 `filing_date` 或 `application_date`。 |
| `02_core/patent_inventor.parquet` | `patent_id`、`inventor_id`、可选的 `inventor_sequence`。 |
| `02_core/patent_cpc.parquet` | `patent_id`、`cpc_subclass`、可选的 `cpc_sequence`。可用 `01_stage_parquet/cpc_current.parquet`。 |
| `patent_metric_panel.parquet` | 可选。读取 `patent_id` 和 `num_claims`。 |
| `at_issue_cpc` | 可选。授权时 CPC 文件，支持 Parquet 或单个 TSV、TSV.ZIP、TSV.GZ。 |

## 研究方法

**样本与时间。** 母样本和所有专利历史均使用 1976–2025 年授权的美国实用专利，首尾年度均须有记录。同年授权不进入彼此的历史。三人焦点专利保留在专利级数据中。需要完整历史而历史不足时，相应窗口不进入该项分析。若数据从 1976 年完整覆盖，5 年发明人窗口最早从 1981 年起，10 年 CPC 指标最早从 1986 年起。某年无法在关系表中观察到有效关系时，依赖该年的窗口不可用。

**单纯形。** 每件历史授权的发明人集合及其子集构成低阶面。焦点三人团队的三条历史合作边均存在时，三人从未在五年窗口内共同授权则为开放，曾共同授权则为已填充。可从较大团队中观察到三人面。基准纳入最多 15 位发明人的历史团队构造合作面，并以 25 人上限复核。个人经历使用所有规模的历史团队。开放状态指当前窗口，窗口外可以有三人合作记录。

**高阶协作强度。** 令 `T` 为五年内三人共同授权次数，`E1 ≤ E2 ≤ E3` 为排序后的两两合作授权次数。`T/E1` 是共同授权相对于最弱边的比例，`3T/(E1+E2+E3)` 是三人共同授权贡献的配对事件比例。`Ej−T` 只计包含该配对而未同时包含第三人的历史授权，其三元构成在总和为正时定义。另记录 3、5、10 年嵌套窗口中最短可观测共同授权窗口。高阶比例及其与技术新颖性的关系用于描述性比较。

**技术结果。** 对焦点专利的去重四字符 CPC 小类集合，计算其中未在此前十个完整授权年共现的无序小类对比例。有效小类少于两个时结果缺失。主小类取 CPC 序号最小的有效小类，序号并列或缺失时按字典序决定。当前版 CPC 是回溯分类。若提供授权时分类，可从 2013 年开始另建历史，并在相同候选样本上比较两个口径。

**回归。** 主模型 B2 以专利为单位，比较三条历史边齐全的开放与已填充团队。B0–B2 使用相同的样本，纳入主 CPC 小类 × 授权年及 CPC 小类数量固定效应。B1 纳入排序后的三条边共授次数的 log(1+x)，B2 再纳入分别排序的最近共授间隔及团队成员近五年授权数的均值和最小值。按无序三人团队聚类，报告双侧 95% 区间。比例系数乘 100 即为百分点。估计描述授权专利中的条件关联，可能受团队选择、专利族结构或分类变更影响。

稳健性规格包括 3 年及 10 年发明人窗口、截止到 2024 年的授权样本、申请年之前的五年历史、5 年 CPC 指标、按领域年和配对强度分层、团队固定效应、第一发明人聚类及更大的历史团队上限。次要结果包括至少一个新 CPC 对及授权权利要求数。

## 输出

- `model_inputs/` 保存进入各规格的专利级数据。
- `tables/coefficients.csv` 与 `tables/model_stats.csv` 保存模型结果。
- `tables/figure_data/atlas/` 保存逐面板绘图数据。
- `figures/atlas/` 保存四张 183 × 118 mm 的 2 × 3 六联图及独立图注，含矢量 PDF、450 dpi PNG 和 TIFF，以及 R 支持 Cairo 时的 SVG。图内保留 a–f 面板标签及短标题，总标题置于图注。

所有文件写入项目目录的 `results/<run>/`。图注和绘图源表记录各面板的抽样规则及分母。

| 图 | 内容 |
|---|---|
| 1 | 网络状态、分尺度年度趋势、UpSet 交集、Alluvial 窗口重分类、CPC 队列热图。 |
| 2 | 新颖性发生率、条件经验 CCDF、按时代的事件数、分 CPC 广度的分位数、Hexbin 共同支持、协变量差异。 |
| 3 | 共用系数尺度的森林图、次要结果、领域年共同支持二维密度、门槛保留率曲线。 |
| 4 | 三人合作强度的 ECDF、排序后的 Ternary 频数、合作窗口分布、分层新颖性比较、条件经验分位带。 |

## 参考文献

- Benson et al. (2018), *Simplicial closure and higher-order link prediction*. [DOI](https://doi.org/10.1073/pnas.1800683115)
- Youn et al. (2015), *Invention as a combinatorial process*. [DOI](https://doi.org/10.1098/rsif.2015.0272)
- Guo et al. (2026), *Historical higher-order collaboration topology and inventor-level patent outcomes*. [DOI](https://doi.org/10.1140/epjds/s13688-026-00718-2)
- Nan, Markus & Oerlemans (2025), *Draw to a close*. [DOI](https://doi.org/10.1080/13662716.2024.2378902)
