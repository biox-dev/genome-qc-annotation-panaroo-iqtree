# 通用热图可视化（R / pheatmap）

一句话：读任意「第一列是行名、其余列是数值」的矩阵表（ANI 矩阵、相关性矩阵、丰度矩阵、DEG logFC 矩阵…），画层次聚类热图，输出矢量 PDF + 高清 PNG + 聚类排序表。

依赖 R 包：`pheatmap`（1.0.13）、`grid`、`jsonlite`，均为容器内已有包；配色由本脚本内置十六进制色板定义，**不依赖 RColorBrewer / viridisLite / ComplexHeatmap**。

## 一、输入数据要求

- 制表符分隔（`.tsv` / `.txt`）或逗号分隔（`.csv`）的数值矩阵；
- **第 1 列是行名**（字符串），第 2 列起全是数值，表头即列名；
- 允许空值 / `NA`（当作缺失画白色，聚类时用行内均值临时填补）；
- 行列数可以不等（非对称矩阵）；对称矩阵（如 ANI、相关性）会自动识别。

示例（fastANI 的 ANI 矩阵）：

```
genome	GCF_900636435.1_42197_C01_genomic	GCF_900475225.1_42685_C01_genomic	...
GCF_900636435.1_42197_C01_genomic	100.00	95.62	...
GCF_900475225.1_42685_C01_genomic	95.62	100.00	...
```

## 二、参数表

| 键 | 类型 | 默认 | 说明 |
| --- | --- | --- | --- |
| `matrix_file` | FileSelect（对象） | 必填 | 数值矩阵文件，`request_param` 里必须给 `file`（文件主键 id） |
| `cluster_rows` / `cluster_cols` | BaseSwitch | true | 是否对行 / 列做层次聚类（关闭则不画对应树，保持文件原始顺序） |
| `cluster_method` | BaseSelect | average | `average` / `complete` / `ward.D2` / `single` / `mcquitty` |
| `cluster_distance` | BaseSelect | euclidean | `euclidean` / `manhattan` / `correlation`（1 - Pearson 相关，等价于按样本相关性聚类） |
| `scale_method` | BaseSelect | none | `none` / `row`（按行 z-score）/ `column`（按列 z-score）；标准化只影响显示与聚类，排序表仍给原始标签 |
| `color_palette` | BaseSelect | blue_white_red | `blue_white_red` / `white_red` / `spectral` / `blue_yellow_red` / `viridis` / `magma` |
| `mask_diagonal` | BaseSelect | auto | `auto`（矩阵对称时把对角线置为空白）/ `yes` / `no` |
| `show_values` | BaseSwitch | false | 是否在格子里标数值（开启后单元格会自动放大以保证数字可读） |
| `value_digits` | BaseInputNumber | 2 | 标注数值的小数位数 |
| `number_color` | BaseSelect | auto | `auto`（按配色明暗自动选深色 / 白色）/ `dark` / `light` |
| `value_min` / `value_max` | BaseInputNumber | 0 | 色标范围，**0 表示自动按数据 min / max** |
| `cluster_k_rows` / `cluster_k_cols` | BaseInputNumber | 1 | >1 时把行 / 列聚类切成 k 簇，热图上加 Cluster 色条，排序表里给出簇号 |
| `shorten_labels` | BaseSwitch | true | 去掉标签里 `_genomic` 及其后的后缀（如 `..._genomic_Streptococcus_vestibularis` → `...`) |
| `max_label_length` | BaseInputNumber | 30 | 标签超过该长度则截断成 `前 N-2 字符..` |
| `cell_border` | BaseSwitch | false | 是否画细单元格边框（默认无边框，更干净） |
| `font_size` | BaseInputNumber | 9 | 基础字号（pt）；行 / 列名过多时自动缩小 |
| `show_rownames` / `show_colnames` | BaseSwitch | true | 是否显示行名 / 列名 |
| `col_angle` | BaseSelect | auto | 列名（横轴标签）旋转角度：`auto`（按列名长度自动选 0 / 45）、`0`（水平不旋转）、`45`、`90`、`270`、`315`；水平时标签过宽会自动缩小列名字号 |
| `plot_title` | BaseInput | 空 | 图标题 |
| `legend_title` | BaseInput | 空 | 指标名 / 单位，会接在标题后（`pheatmap 1.0.13` 无图例标题参数，故用标题承载） |

图幅自动计算：单元格尺寸按行列数与数值字符长度推算，PDF 为矢量、PNG 为 300 dpi，长宽按实际行列数伸缩（4–30 英寸）。

## 三、可直接复制的示例 request_param

**A. ANI 矩阵的发表级热图（标数值、遮蔽对角线、UPGMA 聚类）**：

```json
{
  "matrix_file": { "file": "2132409073977528320" },
  "cluster_rows": true,
  "cluster_cols": true,
  "cluster_method": "average",
  "cluster_distance": "euclidean",
  "scale_method": "none",
  "color_palette": "blue_white_red",
  "mask_diagonal": "auto",
  "show_values": true,
  "value_digits": 1,
  "plot_title": "Pairwise ANI heatmap (FastANI)",
  "legend_title": "ANI (%)",
  "col_angle": "0"
}
```

**B. 表达矩阵（按行 z-score + 相关性聚类 + 切 4 簇）**：

```json
{
  "matrix_file": { "file": "<文件 id>" },
  "scale_method": "row",
  "cluster_distance": "correlation",
  "cluster_k_rows": 4,
  "color_palette": "blue_white_red",
  "show_values": false,
  "plot_title": "Row z-score heatmap"
}
```

调用方式：

```text
create_analysis_node_script(script_id = <本脚本 id>, name = "ANI矩阵热图", request_param = {...}, run = true)
```

本脚本没有必须平铺的 `__xxx_*` 参数；`matrix_file` 一律是 `{"file": "<文件id>"}` 对象。

## 四、输出产物

| 契约名 | 文件 | 内容 |
| --- | --- | --- |
| `heatmap_pdf` | `output/heatmap.pdf` | 矢量热图，投稿 / 排版用 |
| `heatmap_png` | `output/heatmap.png` | 300 dpi 位图，预览 / PPT 用 |
| `heatmap_order_tsv` | `output/heatmap_order.tsv` | 聚类后的行 / 列顺序表：`dimension / plot_position / original_index / label / display_label / cluster` |
| `summary_txt` | `output/summary.txt` | 矩阵维度、数值范围、是否对称、聚类参数、图幅、字号、色标等汇总 |

## 五、运行方式

1. 分析节点表单里选矩阵文件，按需调开关，点运行；
2. 本地命令行：在含 `params.json` 的目录下 `Rscript main.R`（`params.json` 里 `matrix_file$path` 要是真实路径）。

## 六、注意事项与常见报错

- 报 `矩阵里有非数值内容: xxx` → 那一列混进了文字，检查第 1 列之外是否都是数字（第 1 列自动当行名）。
- 报 `输入矩阵文件不存在` → `matrix_file` 的 `file` 没填或填成了文件名 / 路径；必须填文件主键 id。
- 行 / 列名整列重复时会自动去重（`make.unique`），`summary.txt` 的 `row_names_duplicated` 会记下被改写的条数。
- 对称矩阵默认屏蔽对角线（否则对角线上的 100% 会把色标拉偏），需要显示就设 `mask_diagonal = "no"`。
- 数字挤在一起看不清 → 减少 `value_digits`（1 位较合适），或关掉 `show_values`；单元格尺寸随数值字符数自动放大。
- `pheatmap` 缺失时报 `there is no package called 'pheatmap'`，需在容器里装该包（不要写进脚本）。
- 图中中文会缺字体：标题 / 标签建议用英文。
