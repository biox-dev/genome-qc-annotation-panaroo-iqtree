# Panaroo泛基因组分析：输入多个 Prokka GFF3，做基因家族聚类与泛基因组统计

对 2 个及以上细菌基因组的 **Prokka GFF3 注释文件**调用 Panaroo 做泛基因组分析：先按序列相似度把基因
聚成同源基因家族，再用 `--clean-mode` 过滤污染 / 错误注释基因，最后输出基因存在缺失矩阵（Panaroo 与 Roary
两种格式）、核心基因多序列比对、泛基因组统计与基因家族图。panaroo 装在名为 `panaroo` 的 conda 环境里，
脚本用 `mamba run -n panaroo panaroo ...`（无 mamba 时退化为 `conda run -n panaroo --no-capture-output`）
调用，不写死任何安装路径。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `gff_files`（基因组 GFF，可多选） | Prokka GFF3（`.gff`） | 一次可选多个文件（**至少 2 个**）；每个都必须是 **Prokka 产出的 GFF3**，含 `##FASTA` 段（Panaroo 从 GFF 里取 contig 序列建库）；`ID=` / `locus_tag=` 属性完整。 |

示例（本项目 GCF_000253315.1 GFF 前几行）：

```
##gff-version 3
##sequence-region NC_017595.1 1 2210574
NC_017595.1	Prodigal:v2.6	CDS	104	1468	.	+	0	ID=GCF_000253315_1__00001;Name=dnaA;gene=dnaA;...
```

> 样本名（Isolate name）取 GFF 的**文件名**（去扩展名）；两个输入文件重名时脚本会自动加序号前缀区分。

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `gff_files` | 对象（FileSelect，多选） | GFF 文件的**文件 ID 列表**（不是路径）：`{"file": ["<id1>", "<id2>", ...]}`，id 填 `@file:<id>` 冒号后的数字，**至少 2 个**；脚本从 `params.json` 的 `.gff_files[].path` 读真实路径（只选 1 个时是单个对象，脚本两种形态都兼容）。 |
| `clean_mode` | 字符串 | `panaroo --clean-mode`：`strict` / `moderate` / `sensitive`，默认 `strict`。 |
| `aligner` | 字符串 | `panaroo --aligner`：`clustal`（默认）/ `mafft` / `prank` / `muscle` / `none`；`none` 时不做比对、无 `core_gene_alignment.aln`。 |
| `alignment` | 字符串 | `panaroo --alignment`：`core`（默认，核心基因比对）/ `pan`（全部基因比对）/ `none`；只有 `aligner` 与 `alignment` 都不是 `none` 时才会生成比对文件。 |
| `cpus` | 数字 | `panaroo -t` 线程数，默认 8。 |
| `extra_args` | 字符串 | 追加给 panaroo 的额外参数（如 `--merge_paralogs`）；留空则不追加。 |

### 参数示例（可直接复制运行）

```json
{
  "gff_files": { "file": ["2132409157888774144", "2132408893660205056"] },
  "clean_mode": "strict",
  "aligner": "clustal",
  "alignment": "core",
  "cpus": 8
}
```

> 关键提醒：`gff_files` 必须给**对象**且带 `file` 键，值是**文件 ID 的字符串数组**（多选），只给路径或文件名
> 后端解析不出 `path`；`cpus` 给原生数字，不要写成字符串；数组里至少要有 2 个文件，否则脚本直接报错退出。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `gene_presence_absence.csv` | `gene_presence_absence_csv` | 基因家族 × 基因组的基因存在缺失矩阵（Panaroo 版，含每个基因的 locus_tag、注释、长度、序列等），role=TABLE |
| `gene_presence_absence_roary.csv` | `gene_presence_absence_roary_csv` | 同上但兼容 Roary 列格式，role=TABLE，可接 Roary 下游脚本 |
| `summary_statistics.txt` | `summary_statistics_txt` | 泛基因组统计（core / soft-core / shell / cloud / total 基因家族数） |
| `core_gene_alignment.aln` | `core_gene_alignment` | 核心基因拼接多序列比对（FASTA 格式，全部核心基因） |
| `core_gene_alignment_filtered.aln` | `core_gene_alignment_filtered` | 同上但按基因熵阈值（Panaroo 自动 q75+1.5×IQR）剔除高熵 / 疑似重组基因，**建树（IQ-TREE 等）请用这一份** |
| `final_graph.gml` | `final_graph_gml` | 泛基因组基因家族图（GML，可用 Cytoscape 打开） |
| `combined_protein_CDS.fasta` | `combined_protein_fasta` | 所有基因组的合并蛋白序列 |
| `outputs.json` | — | 上述产物的登记信息，供下游节点按契约名引用 |

> `core_gene_alignment` / `final_graph_gml` / `combined_protein_fasta` 在 `aligner=none` 等情况下可能不产出，
> 脚本按实际存在情况登记，缺失不报错。

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

项目里选本脚本建分析节点，在 GFF files 里**多选**所有要比较的基因组 GFF，选 clean mode 与 aligner，运行即可。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "2132412670987472896",
  name: "<有意义的中文或英文节点名，如 GCF000253315_vs_GCF001543085_Panaroo泛基因组>",
  request_param: <上面的参数示例>,
  run: true
)
```

追加基因组时只要往 `gff_files.file` 数组里再加文件 ID；换一批基因组另建节点即可，产物互不覆盖。

## 五、注意事项

- 输入必须是 Prokka 产出的 GFF3 且带 `##FASTA` 段；只用 GFF 注释行、缺序列时 Panaroo 会报缺序列错误。
  需要重新生成可参考本项目的「Prokka基因组注释-bash」脚本。
- 2 个 2 Mb 细菌基因组、clustal 比对，通常几分钟内完成；基因组多时调大 `cpus` 或换 `aligner=mafft`。
- `clean_mode=strict` 会过滤掉较多可疑基因家族；若下游关心可变表面蛋白 / 噬菌体区，可试 `moderate` 或 `sensitive`。
- 报错 `invalid choice: 'clustal' (choose from 'core', 'pan')` → 用错参数了：比对工具是 `--aligner`，`-a` 是 `--alignment`（核心 / 泛基因组比对范围）。
- Panaroo 1.8 只有显式给出 `--alignment core/pan` 才会做多序列比对并输出 `core_gene_alignment.aln`，本脚本已按
  `aligner` + `alignment` 自动拼接。
- 报错 `Need specified aligner to be installed` → panaroo 环境里缺对应比对器（`aligner=clustal` 需要 `clustalo`，
  `mafft` / `prank` 同样按需）。可在同一环境补装：
  `mamba install -y -n panaroo -c conda-forge -c bioconda clustalo`。
- 2 个基因组时 `Cloud genes` 为 0（Panaroo 的定义下 2 个菌不会出现 <15% 的家族），核心基因数看 `Core genes` 那一行。
- 报错 `panaroo: command not found` / `run 失败` → 容器里没有名为 `panaroo` 的 conda 环境，需先装：
  `mamba install -y -n panaroo -c conda-forge -c bioconda panaroo`。
- 报错 `mamba: command not found` 且 `conda: command not found` → 容器里没有 conda，换带 conda 的容器模板。
- 报错 `jq: command not found` → 容器缺 jq，换容器模板或装 jq。
