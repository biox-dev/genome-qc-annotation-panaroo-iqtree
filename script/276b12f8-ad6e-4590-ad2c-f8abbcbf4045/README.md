# QUAST组装质控评估：用 QUAST 对组装基因组做质控评估

输入一条组装基因组核酸 FASTA，调用 QUAST 5.2.0（conda 环境 `quast`，命令 `mamba run -n quast quast.py`）
做无参考组装评估：contig 数（分长度阈值）、总长、最长 contig、GC 含量、N50 / N90 / L50 / L90 / auN、
每 100 kbp 的 N 碱基数，并输出关键指标汇总表与 QUAST 原始报表。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `genome`（基因组序列） | FASTA（`.fasta` / `.fa` / `.fna`） | 标准 FASTA，可多 contig；三代或二代组装结果均可。可传多个文件（QUAST 支持多样本比较），本脚本按单文件使用。 |

示例（本项目 `SS_genome.fasta`）：1 条 contig，2,154,785 bp，GC 40.02%，N50 = 2,154,785 bp。

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `genome` | 对象（FileSelect） | 值为 `{"file": "<文件 ID>"}`；脚本从 `params["genome"]["path"]` 读路径。 |
| `min_contig` | 数字 | 只统计长度 ≥ 该值的 contig（QUAST `--min-contig`），默认 500。 |
| `threads` | 数字 | QUAST 线程数，默认 8。 |

### 参数示例（可直接复制运行）

```json
{
  "genome": { "file": "2131202382988578816" },
  "min_contig": 500,
  "threads": 8
}
```

> 关键提醒：`genome` 只填 `file`（文件 ID 字符串，不是路径）；`min_contig` / `threads` 必须是 JSON 数字。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `quast_summary.tsv` | `quast_summary` | 两列 `metric` / `value`，含 assembly、num_contigs、按长度阈值的 contig 数、total_length_bp、largest_contig_bp、GC_percent、N50_bp、N90_bp、auN、L50、L90、N_per_100kbp。 |
| `quast_report.tsv` | `quast_report` | QUAST 原始 `report.tsv`（指标为行、assembly 为列，全量指标）。 |
| `quast_transposed_report.tsv` | `quast_transposed` | QUAST `transposed_report.tsv`（每个 assembly 一行）。 |
| `outputs.json` | — | 上述三张表的登记信息，供下游按契约名引用。 |

QUAST 的 HTML / PDF 报告、Icarus 浏览器与中间文件在 `output/tmp/quast/`，不属于登记的表格产物。

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

选本脚本建分析节点，选择基因组 FASTA，按需改最小 contig 长度与线程数后运行。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "2131306456513777664",
  name: "SS基因组QUAST组装质控",
  request_param: {"genome": {"file": "2131202382988578816"}, "min_contig": 500, "threads": 8},
  run: true
)
```

## 五、注意事项

- QUAST 走 `mamba run -n quast quast.py` 调用（环境内为 QUAST 5.2.0）；容器网络需代理时不影响运行，QUAST 无需联网。
- 无参考基因组时只做统计型质控（不计算基因组覆盖度、misassembly、NA50 等需要参考的指标）；需要这些指标时用 QUAST 的 `-r <reference.fasta>`，本脚本未开放该参数。
- `--min-contig` 会影响 contig 计数与总长统计，但 QUAST 的 `# contigs (>= 0 bp)` 与 `Total length` 行仍按全部序列统计。
- 输入为多个文件时 QUAST 会做多样本比较表，本脚本只汇总第一列（单个 assembly）。
