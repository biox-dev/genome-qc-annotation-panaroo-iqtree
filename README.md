# 多基因组组装质控与注释流程（QUAST → CheckM2 → FastANI → Prokka → Panaroo → IQ-TREE3 → 树可视化）

对基因组核酸 FASTA 一次跑完组装评估与注释步骤，前四个节点**并行**执行、共享同一次输入，之后依次进入泛基因组、建树与树可视化：

| 顺序 | 节点 | 脚本 | 作用 | 主要产物 |
| --- | --- | --- | --- | --- |
| 1 | QUAST 组装质控 | `QUAST组装质控评估` | 无参考组装统计（contig 数、总长、N50/N90、GC） | `quast_summary.tsv` / `quast_report.tsv` / `quast_transposed_report.tsv` |
| 2 | CheckM2 | `基因组统计与CheckM2完整度评估` | 基础统计 + 完整度 / 污染度 | `genome_stats.tsv` / `contig_stats.tsv` / `checkm2_quality_report.tsv` |
| 3 | FastANI | `多基因组ANI矩阵-fastANI` | 样本 + 参考基因组全对全 ANI | `<analysis_name>_ani_matrix.tsv` / `_af_matrix.tsv` / `_ani_pairs.tsv` |
| 4 | Prokka | `Prokka基因组注释-bash` | 基因预测 + 功能注释 | `<prefix>.gff/.gbk/.faa/.fna/.ffn/.tsv/.txt` |
| 5 | Panaroo 泛基因组 | `Panaroo泛基因组分析-bash` | 汇聚全部 Prokka GFF 做基因家族聚类（strict 过滤）+ 核心基因比对 | `gene_presence_absence.csv` / `gene_presence_absence_roary.csv` / `summary_statistics.txt` / `core_gene_alignment.aln` / `core_gene_alignment_filtered.aln` / `final_graph.gml` |
| 6 | IQ-TREE3 建树 | `IQ-TREE3系统发育树构建` | 用 Panaroo 的 `core_gene_alignment_filtered.aln`（熵过滤后，推荐用于建树）做最大似然系统发育树（ModelFinder 自动选模型 + UFBoot + SH-aLRT） | `<prefix>.treefile` / `<prefix>.iqtree` |
| 7 | 树可视化 | `系统发育树可视化-可指定外群` | 消费 IQ-TREE3 的 `tree`，按外群重新定根并绘制发表级树图 | `tree_rooted.nwk` / `tip_table.tsv` / `internal_node_table.tsv` / `tree_plot.png\|pdf\|svg` |

## 为什么是并行而不是串行

QUAST / CheckM2 / FastANI / Prokka 都只消费同一个基因组 FASTA，彼此之间没有数据依赖
（QUAST 不产出下游输入、Prokka 也不需要 ANI 结果），所以 DAG 里没有边，四个节点同层并行。

Panaroo 是第一条串行链：它消费 Prokka 每个样本实例产出的 `prokka_gff`，通过
`gather: "list"` 把散列的所有 GFF 收成一次多文件输入，只运行一次（至少需要 2 个基因组才会真正开始聚类）。
之后 Panaroo 的 `core_gene_alignment_filtered` 喂给 IQ-TREE3，IQ-TREE3 的 `tree` 再喂给树可视化节点。
FastANI / QUAST / CheckM2 的产物不进入这条链。
Panaroo 的 `clean_mode` / `aligner` / `alignment` / `cpus` / `extra_args` 未被边连接，会作为工作流级表单字段填写。

## 输入

| 参数 | 说明 |
| --- | --- |
| `genome` | 待评估基因组 FASTA，QUAST 与 CheckM2 共用 |
| `genome_list` | FastANI 多选：待比较的全部基因组（样本 + 参考，至少 2 个） |
| `genome_file` | Prokka 注释用的基因组 FASTA（通常与 `genome` 相同） |
| `checkm2_db` | 已登记为 DATABASE 的 CheckM2 库目录 |
| `threads` | QUAST / CheckM2 / FastANI 线程数 |
| `min_contig` | QUAST 最小 contig 长度 |
| `frag_len` / `kmer_size` / `min_fraction` / `analysis_name` | FastANI 参数与产物前缀 |
| `kingdom` / `gcode` / `cpus` / `prefix` / `locustag` | Prokka 参数 |
| `clean_mode` / `aligner` / `alignment` | Panaroo 参数：污染过滤强度（strict / moderate / sensitive）、比对工具（clustal / mafft / prank / none）、比对范围（core / pan / none） |
| `extra_args` | 追加给 panaroo 的额外参数，留空即可；`gff_files` 由 Prokka 节点自动 gather，无需填写 |
| `model` / `ufboot` / `alrt` | IQ-TREE3 参数（未连边，工作流级表单）：`model` 默认 `MFP` 自动选模型，`ufboot` / `alrt` 自举与 SH-aLRT 次数默认 1000，填 0 关闭。`alignment` 由 Panaroo 的 `core_gene_alignment_filtered` 自动喂入，无需填写 |
| `prefix`（IQ-TREE3 输出前缀） | 与 Prokka 的 `prefix` 同名，若面板里只出现一个 `prefix` 字段，会同时作用于 Prokka 与 IQ-TREE3 的产物文件名前缀；需要各自不同前缀时请单独跑 IQ-TREE3 节点 |
| `outgroup` | 树可视化的外群末端名（逗号分隔），用于重新定根；留空保持 IQ-TREE 原根。名字必须与 `core_gene_alignment_filtered.aln` 里的序列名一致（即 Prokka 输出的基因组名） |
| `support_style` | 支持值展示：`dots`（默认，按 UFBoot 分档的圆点 + 图例）/ `text` / `both` / `none` |
| `highlight_tips` / `highlight_label` | 可选，高亮一个类群（末端名逗号分隔）+ 该类群标签文字 |
| `font_size` / `fig_width` / `fig_height` / `line_width` / `dpi` / `font_family` / `title` | 树图排版参数，默认 8 pt / 8.5 in 宽 / 自动高 / 0.9 pt / 600 dpi / 自动字体 / 无标题。`tree` 由 IQ-TREE3 自动喂入，无需填写 |

## 运行示例

```
create_analysis_workflow(
  workflow_id: "<本工作流 ID>",
  request_param: {
    "genome": {"file": "2131202382988578816"},
    "genome_file": {"file": "2131202382988578816"},
    "genome_list": {"file": ["<样本ID>", "<参考ID1>", "<参考ID2>"]},
    "checkm2_db": {"file": "2131236044585046016"},
    "threads": 8,
    "min_contig": 500,
    "frag_len": 3000,
    "kmer_size": 16,
    "min_fraction": 0.2,
    "analysis_name": "SS_genome_vs_refs_ANI",
    "kingdom": "Bacteria",
    "gcode": 11,
    "cpus": 8,
    "prefix": "SS_genome",
    "locustag": "SS",
    "clean_mode": "strict",
    "aligner": "clustal",
    "alignment": "core",
    "outgroup": "GCF_900636445.1_41965_G01_genomic_Streptococcus_vestibularis",
    "support_style": "dots",
    "highlight_tips": "",
    "highlight_label": "",
    "font_size": 8,
    "fig_width": 8.5,
    "fig_height": 0,
    "dpi": 600
  }
)
```

## 注意事项

- 依赖容器内的 conda 环境：`quast`、`checkm2`、`fastani`、`prokka`、`panaroo`、`iqtree3`（脚本用 `mamba run -n <env>` 调用）；树可视化节点是纯 Python + matplotlib，无额外软件依赖。
- Panaroo 的 `aligner=clustal` 需要 panaroo 环境里装了 `clustalo`（`mamba install -y -n panaroo -c conda-forge -c bioconda clustalo`）；缺少会报 `Need specified aligner to be installed`。
- FastANI 是全对全比较，耗时随基因组数平方增长（23 个基因组 ≈ 529 个方向对），基因组多时调大 `threads`。
- CheckM2 只对细菌 / 古菌有意义。
- `prefix` 留空时 Prokka 自动取文件名去扩展名；显式给出可固定产物名，便于下游引用。
- 树可视化的外群名字写错会直接报错并在日志里列出树中全部可用末端名，照抄一个即可。
