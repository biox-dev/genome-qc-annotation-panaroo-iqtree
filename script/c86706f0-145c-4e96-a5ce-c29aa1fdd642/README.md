# 多基因组 ANI 矩阵-fastANI（n 个基因组两两比较，输出对称矩阵）

直接调用 [FastANI](https://github.com/ParBLiSS/FastANI) 1.34（bioconda，容器 conda 环境 `fastani`，命令名 `fastANI`）：把全部基因组同时写成 query 列表与 reference 列表，**一次调用**完成 n×n 全部两两比较（5 个基因组 = 25 个方向对，含自身），再组装成 n×n 的 ANI 矩阵、AF（比对率）矩阵与两两明细表。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `genome_list` | FileSelect **多选**（一次选多个 fasta 文件） | 至少选 2 个核酸 fasta（`.fasta/.fa/.fna/.fsa/.fas`，支持 `.gz`）。基因组名取 fasta 文件名去扩展名（`G1_anc.fasta` → `G1_anc`）。 |

示例（本项目 5 个模拟基因组，由 Agent 节点「模拟5基因组fasta生成_分化梯度1-10pct」产出）：

| 基因组 | file id |
| --- | --- |
| `G1_anc.fasta` | `2127522690439843840` |
| `G2_div1pct.fasta` | `2127522690452426752` |
| `G3_div3pct.fasta` | `2127522690460815360` |
| `G4_div5pct.fasta` | `2127522690469203968` |
| `G5_div10pct.fasta` | `2127522690477592576` |

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `genome_list` | 对象（FileSelect 多选） | **必填**，格式 `{"file": ["<file id 1>", "<file id 2>", ...]}`；后端解析成文件记录数组，脚本从每项 `path` 取 fasta 路径。 |
| `frag_len` | 数字 | fastANI `--fragLen`，默认 `3000`（官方默认）。基因组很小可调小到 1000。 |
| `kmer_size` | 数字 | fastANI `-k`，默认 `16`。高分化（<85%）可降到 12~14。 |
| `min_fraction` | 数字 | fastANI `--minFraction`，默认 `0.2`；过低则部分过远的分对无结果。 |
| `threads` | 数字 | fastANI `-t` 线程数，默认 `4`。 |

### 参数示例（可直接复制运行）

```json
{
  "genome_list": {
    "file": [
      "2127522690439843840",
      "2127522690452426752",
      "2127522690460815360",
      "2127522690469203968",
      "2127522690477592576"
    ]
  },
  "frag_len": 3000,
  "kmer_size": 16,
  "min_fraction": 0.2,
  "threads": 4
}
```

> 关键提醒：`genome_list` 是**对象**，文件 ID 放在 `file` 键里、多个 ID 用**数组**；不要传路径。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<节点名>_ani_matrix.tsv` | `ani_matrix` | n×n 对称矩阵，首行首列为基因组名，单元格 ANI(%)，对角线 100.00，无结果的配对为 `NA` |
| `<节点名>_af_matrix.tsv` | `af_matrix` | n×n 矩阵，单元格比对率 AF(%)，对角线 100.00 |
| `<节点名>_ani_pairs.tsv` | `ani_pairs` | 每对一行：`genome_a`、`genome_b`、`ani_percent`、`af_percent`、`mapped_fragments_ab`、`total_fragments_ab`、`mapped_fragments_ba`、`total_fragments_ba` |
| `outputs.json` | — | 三个表格的登记信息（role=TABLE），供下游节点引用 |

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

选本脚本建分析节点，在「Genome FASTA list」里多选全部参与比较的 fasta 文件，其余参数默认即可。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "2127522819804762112",
  name: "5基因组ANI矩阵_fastANI_G1至G5",
  request_param: {
    "genome_list": { "file": ["2127522690439843840", "2127522690452426752",
                              "2127522690460815360", "2127522690469203968",
                              "2127522690477592576"] },
    "frag_len": 3000,
    "kmer_size": 16,
    "min_fraction": 0.2,
    "threads": 4
  },
  run: true
)
```

## 五、注意事项

- 依赖：容器 conda 环境 `fastani`（命令名大写 `fastANI`），脚本用 `conda run -n fastani --no-capture-output fastANI --ql ... --rl ...` 调用，不写死 bin 路径。
- 基因组名取自 **fasta 文件名**（去扩展名）；矩阵行列顺序 = 你选择文件的顺序。
- 一次调用即完成 n×n 全部方向对（含自身）；矩阵每格取两个方向的均值（两方向都在时），对角线固定 100。
- 单元格为 `NA` 表示 fastANI 判定该对过于分歧（低于 `--minFraction`），可尝试降低 `kmer_size` 或 `min_fraction`，或用更小的 `frag_len`。
- 片段数 ≈ `基因组长度 / frag_len`：100 kb + 默认 3000 → 33 个片段，ANI 有一定抖动；真实细菌基因组（Mb 级）片段数上千，结果稳定。
- 常见报错：`基因组数量不足 2 个` → 少选了文件；`fastANI: command not found` → conda 环境 `fastani` 未安装；`KeyError: 'path'` → io_schema 的 FileSelect 条目缺 `db: true` / `input_type: "file"`。
