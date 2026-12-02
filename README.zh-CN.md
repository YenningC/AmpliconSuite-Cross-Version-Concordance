# AmpliconSuite Cross-Version Concordance

让不同版本的 AmpliconClassifier（AC）对**同一份已有的 AmpliconArchitect（AA）重建**重新分类。打开本地 HTML 报告，就能查看哪些扩增子的标签变了、哪些基因组区段发生了变化，以及每一版单独覆盖了多少碱基。程序还会导出全队列按同一参考 AC 得到的分类表。

**0.6.0.dev0** 支持从 **1.1.2 到 2.0.1** 的 9 个锁定 AC 版本，默认参考为 **AC 2.0.1**。输入是已有的 graph 和 cycles 文件，无需 BAM，运行时只执行 AC。

如果研究目的只是统一分类，可以直接用同一稳定版官方 AC 和相同设置处理全队列可比较的 AA 重建。如果还想了解更换 AC 后具体改变了什么，可以使用本工具生成描述性报告。本项目为独立开发的科研工具，使用了 AI 辅助开发。

[English](README.md) · [示例清单](examples/cohort.ac.json) · [样本表](examples/cohort.samples.tsv) · [配套运行环境](https://github.com/YenningC/AmpliconSuite-Cross-Version-Concordance-Environments)

## 安装与运行

在 Python 3.10 或更新版本的 Linux/macOS 环境中，从本仓库根目录执行：

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
asconcordance ac-versions
asconcordance demo --out demo_output
asconcordance prepare-ac --versions 1.5.2 2.0.0 2.0.1 --out sources
```

`prepare-ac` 下载锁定的官方 AC 源码及对应的 BFBArchitect 源码，生成 `sources/ac_sources.json`。程序自身的环境只运行比较工具。为各 AC 配置能够运行该版本的 Python 环境、官方参考资源及其所需的依赖。AC 2.0.0 和 2.0.1 分别使用 BFBArchitect 1.0.1 和 1.0.2。已有本地运行环境可直接复用。将各解释器与上一步得到的 `ac_script` 路径填入 JSON。虚拟环境的解释器请填环境内的 `bin/python`。[AC 安装与输入说明](https://github.com/AmpliconSuite/AmpliconClassifier)

把示例 JSON 与 TSV 复制到本地，修改其中的输入和环境路径，再执行：

```sh
asconcordance check --manifest examples/cohort.ac.json --out runs/my_cohort
asconcordance run --manifest examples/cohort.ac.json --out runs/my_cohort
asconcordance report --from-run runs/my_cohort --out reports/my_cohort
```

相同清单和输出目录可续跑。缓存命中时校验环境、输入和原生输出。修改研究设计后请用新的输出目录。只需要产生统一分类时，将 `ac_versions` 设为只含 `reference_ac` 的列表。退出码 0 代表所请求的记录均可处理，2 表示有缺失、失败或配置错误。对已完成但有失败记录的批次，程序仍保存可用结果。

## 输入

| 字段 | 含义 |
|---|---|
| `sample_id`、`aa_dir` | 唯一样本编号，以及只含该样本一套 AA 输出的目录。保留原始 `*_ampliconN_graph.txt`、配对的 `*_cycles.txt` 和可获得的 `*_summary.txt`。 |
| `reference_build`、`reference.aa_data_repo` | 产生 AA 重建时的参考基因组，以及含相应 build 子目录的本地资源库。可在 `reference.build` 设置公共 build。 |
| `patient_id`、`cancer_type` | 患者编号和癌种。同一患者的多个样本使用相同编号。缺患者编号时仍报告样本描述，按患者汇总需要可确认的对应关系。 |
| `aa_version`、`reconstruction_scope` | 已知的 AA 版本；范围取 `whole_sample`（完整原分析）、`selected_regions`（选定位点）或 `unknown`（默认）。只有明确完整且文件与原生清单匹配的样本进入整例阳性比例的主分母。 |
| `stages_json` | 可选，历史阶段完成记录。零扩增子须有原生零计数和 AA 成功完成的证据。空目录按缺失处理。 |
| `ac_dir`、`source_ac` | 可选，同时提供时导入历史分类。来源声明与本次重新执行分别记录。 |
| `ac_versions`、`reference_ac` | 要实际运行的 AC 版本和报告参考。参考必须在所选列表中。两组样本比较时固定同一参考。 |

样本可以直接写在 JSON 的 `samples` 数组中，也可用 `samples_tsv` 读一张制表符分隔表。TSV 内的相对路径以 TSV 所在目录解析，JSON 内的相对路径以 JSON 所在目录解析。请将输出置于输入、源码、环境和参考目录之外。

## 阅读结果

双击 `cohort_report.html` 可在浏览器本地阅读，也可打开 `cohort_report.md`。分类运行状态、扩增子明细、统一参考分类、与参考版的配对变化、队列统计分别保存在 UTF-8 TSV 中；第一行是列名。文件名采用英文下划线，图名包含固定参考版。图索引使用相对路径。各 AC 的原生输出和日志保存在 `jobs/<sample_id>/<AC版本>/attempt_*/`，保留官方命名。输入文件校验值和版本来源可追溯到 `imports/` 与运行记录。

比较使用同一份 AA 图和循环路径。新增分类如 FAN 只在支持该类的版本间进行同类比较。对无原生 summary 的完整文件对，仍可输出逐扩增子结果，报告注明仅代表已交付的文件。分类失败、不可判读、历史零重建和未检出分别列出。

队列报告同时列出样本数、独立患者数、ecDNA 阴转阳及阳转阴的例数。差值按“参考 AC 减去比较 AC”计算，以百分点表示；每位患者在组内等权。同时列出分类标签一致的数量、分类区段变化的扩增子数，以及每个方向独有的碱基数。所有结果均为描述性汇总。旧版未发现或未重建的结构超出本工具的评价范围。

## 更新日志

| 版本 | 更新 |
|---|---|
| 0.6.0.dev0 | 固定存档 AA 运行一个或多个真实 AC。新增统一分类、逐扩增子变化、样本分类图和患者分组汇总。当前运行入口只接受已有重建。 |
| 0.5.0.dev2 及更早 | 历史 Suite 版本、CNVkit 和 AA 重跑方式、以往更新见[旧版说明](README.legacy.zh-CN.md#更新日志)。 |
