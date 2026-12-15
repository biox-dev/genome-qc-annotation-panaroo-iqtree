# 基因组统计与CheckM2完整度评估：三代组装基因组的基础统计 + 完整度/污染度评估

输入一条基因组核酸 FASTA（三代组装结果），计算 contig 数、总长、N10/N50/N90 与对应 L 值、最长 / 最短 contig、
平均长度、GC 含量、N 碱基数量与占比、不同长度阈值（≥1 kb / 10 kb / 100 kb）的 contig 数量，并调用 CheckM2
（DIAMOND + 机器学习模型）评估基因组完整度（completeness）与污染度（contamination），最后把 CheckM2 指标
并入同一张汇总表。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `genome`（基因组序列） | FASTA（`.fasta` / `.fa` / `.fna`，可 gz 前请先解压） | 标准 FASTA，`>` 开头的 header + 多行序列；建议为三代（PacBio / Nanopore）组装后的 contig 级序列。脚本按 `>` 切分 contig，header 取第一个空格前的名字。 |
| `checkm2_db`（CheckM2 参考数据库） | 已按 DATABASE 角色登记的目录 | 目录内需含 `uniref100.KO.1.dmnd` 与 `CheckM2` 模型文件（即 `checkm2_database` 解压目录）。本项目共享数据库数据集下已登记，见参数示例。 |

示例（本项目 `SS_genome.fasta`）：多 contig，header 形如 `>Contig00001`。

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `genome` | 对象（FileSelect） | 值为 `{"file": "<文件 ID>"}`；脚本从 `params["genome"]["path"]` 读路径，从 `file_name` 取基因组名。 |
| `checkm2_db` | 对象（FileSelect） | 值为 `{"file": "<DATABASE 文件 ID>"}`；脚本从 `params["checkm2_db"]["path"]` 读路径。传数据库目录（`.../checkm2`）或 `uniref100.KO.1.dmnd` 文件路径均可，脚本会自动定位目录内的 `uniref100.KO.1.dmnd`（CheckM2 1.1.0 的 `--database_path` 指向该 dmnd 文件）。 |
| `threads` | 数字 | CheckM2 线程数，默认 8。 |

### 参数示例（可直接复制运行）

```json
{
  "genome": { "file": "2131202382988578816" },
  "threads": 8,
  "checkm2_db": { "file": "2131236044585046016" }
}
```

> 关键提醒：两个 FileSelect 只填 `file`（文件 ID 字符串，不是路径）；`threads` 必须是 JSON 数字。
> `checkm2_db` 的文件 ID 请用 `list_file(dataset_id="<共享数据库数据集>", roles=["DATABASE"])` 找到
> 名为 `checkm2-database` 的那条记录（路径指向 `.../checkm2/checkm2_database`）。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `genome_stats.tsv` | `genome_stats` | 两列 `metric` / `value`：genome、contig_num、genome_size_bp、genome_size_mb、longest_contig_bp、shortest_contig_bp、mean_contig_length_bp、N10_bp/L10、N50_bp/L50、N90_bp/L90、GC_content_percent、N_bases、N_percent、contigs_ge_1kb/10kb/100kb，以及 CheckM2 的 checkm2_completeness_percent、checkm2_contamination_percent、checkm2_genome_size_bp、checkm2_coding_density、checkm2_total_coding_sequences、checkm2_contig_N50、checkm2_gc_content、checkm2_model。 |
| `contig_stats.tsv` | `contig_stats` | 逐 contig 表：contig_id、length_bp、GC_percent、N_bases。 |
| `checkm2_quality_report.tsv` | `checkm2_quality` | CheckM2 原始 `quality_report.tsv`（Name、Completeness、Contamination、Coding_Density、Total_Codes、Genome_Size、Contig_N50 等）。 |
| `outputs.json` | — | 上述三份表格的登记信息，供下游节点按契约名引用。 |

CheckM2 运行中间文件放在 `output/tmp/checkm2/`，不属于交付产物。

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

选本脚本建分析节点，选择基因组 FASTA、填线程数、选择 CheckM2 数据库后运行。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "2131224881302343680",
  name: "SS基因组统计与CheckM2完整度评估",
  request_param: {"genome": {"file": "2131202382988578816"}, "threads": 8,
                  "checkm2_db": {"file": "<checkm2 DATABASE 文件 ID>"}},
  run: true
)
```

## 五、注意事项

- CheckM2 通过 `mamba run -n checkm2 checkm2 predict` 调用，环境中已装 checkm2 1.1.0；首次运行需 `checkm2_db` 目录完整（含 `.dmnd` 与模型文件），缺库会直接报错退出。
- 数据库只对细菌 / 古菌基因组有意义；真核基因组不做 CheckM2 评估时会报错或结果无意义。
- 序列中的非 ATCGN 简并碱基按 N 统计；GC 含量按 (G+C)/(A+C+G+T) 计算（分母不含 N）。
- 若 FASTA header 中带空格，仅取第一个字段作为 contig 名。
- 汇总表中 CheckM2 指标行只有在该步成功执行后才会出现。
