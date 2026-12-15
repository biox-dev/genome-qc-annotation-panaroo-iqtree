# 多基因组组装质控与注释流程（QUAST → CheckM2 → FastANI → Prokka）

对基因组核酸 FASTA 一次跑完四个标准步骤，四个节点**并行**执行、共享同一次输入：

| 顺序 | 节点 | 脚本 | 作用 | 主要产物 |
| --- | --- | --- | --- | --- |
| 1 | QUAST 组装质控 | `QUAST组装质控评估` | 无参考组装统计（contig 数、总长、N50/N90、GC） | `quast_summary.tsv` / `quast_report.tsv` / `quast_transposed_report.tsv` |
| 2 | CheckM2 | `基因组统计与CheckM2完整度评估` | 基础统计 + 完整度 / 污染度 | `genome_stats.tsv` / `contig_stats.tsv` / `checkm2_quality_report.tsv` |
| 3 | FastANI | `多基因组ANI矩阵-fastANI` | 样本 + 参考基因组全对全 ANI | `<analysis_name>_ani_matrix.tsv` / `_af_matrix.tsv` / `_ani_pairs.tsv` |
| 4 | Prokka | `Prokka基因组注释-bash` | 基因预测 + 功能注释 | `<prefix>.gff/.gbk/.faa/.fna/.ffn/.tsv/.txt` |

## 为什么是并行而不是串行

QUAST / CheckM2 / FastANI / Prokka 都只消费同一个基因组 FASTA，彼此之间没有数据依赖
（QUAST 不产出下游输入、Prokka 也不需要 ANI 结果），所以 DAG 里没有边，四个节点同层并行。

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
    "locustag": "SS"
  }
)
```

## 注意事项

- 依赖容器内的 conda 环境：`quast`、`checkm2`、`fastani`、`prokka`（脚本用 `mamba run -n <env>` 调用）。
- FastANI 是全对全比较，耗时随基因组数平方增长（23 个基因组 ≈ 529 个方向对），基因组多时调大 `threads`。
- CheckM2 只对细菌 / 古菌有意义。
- `prefix` 留空时 Prokka 自动取文件名去扩展名；显式给出可固定产物名，便于下游引用。