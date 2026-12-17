# 系统发育树可视化（可指定外群，发表级出图）

读取 Newick 格式的系统发育树（如 IQ-TREE 3 产出的 `iqtree.treefile`），按用户指定的外群重新定根，
绘制发表级矩形系统发育树图（PNG 600 dpi + PDF(TrueType 可编辑文字) + SVG），并输出去根化后的 Newick、
末端枝长表与内部节点支持值表。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `tree`（树文件） | Newick 文本（`.treefile` / `.nwk` / `.tree`），单行或多行，可带节点支持值（如 `100/100`）与枝长 | 必须是以 `;` 结尾的 Newick 树 |

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `tree` | 对象（FileSelect） | 树文件的**文件 ID**，脚本读 `params["tree"]["path"]` |
| `outgroup` | 字符串（可选） | 外群末端名，多个用逗号分隔。给定后在「外群 LCA 与其父节点之间的枝」上重新定根；外群末端标红加粗并加淡红底带。留空保持原根 |
| `support_style` | 下拉（可选） | `dots`（默认，圆点按 UFBoot 分档：≥95 实心黑 / 75–95 灰 / <75 空心，附图例）/ `text`（原始支持值文字）/ `both` / `none` |
| `highlight_tips` | 字符串（可选） | 要突出的一个类群末端名，逗号分隔；加深蓝底带 + 加粗标签 |
| `highlight_label` | 字符串（可选） | 写在高亮底带旁的类群名（如 `S. vestibularis`） |
| `font_size` | 数字（可选） | 基础字号，默认 8 |
| `fig_width` | 数字（可选） | 图宽（英寸），默认 8.5 |
| `fig_height` | 数字（可选） | 图高（英寸），默认 0 = 自动（`max(3.2, 0.24×n+1.2)`） |
| `line_width` | 数字（可选） | 树枝与圆点边框粗细（pt），默认 0.9 |
| `dpi` | 数字（可选） | PNG 分辨率，默认 600 |
| `font_family` | 字符串（可选） | 如 `Arial`；留空自动 sans-serif（Arial > Helvetica > DejaVu Sans） |
| `title` | 字符串（可选） | 图标题，留空不绘制 |

### 参数示例（可直接复制运行）

```json
{
  "tree": { "file": "2132706246392811520" },
  "outgroup": "GCF_900636445.1_41965_G01_genomic_Streptococcus_vestibularis",
  "support_style": "dots",
  "highlight_tips": "SS_genome,GCF_002094975.1_ASM209497v1_genomic,GCF_900475225.1_42685_C01_genomic,GCF_000305335.2_ASM30533v2_genomic",
  "highlight_label": "target clade",
  "font_size": 8,
  "fig_width": 8.5,
  "fig_height": 0,
  "line_width": 0.9,
  "dpi": 600,
  "font_family": "",
  "title": ""
}
```

> 关键提醒：`tree` 必须写成对象形态 `{"file": "<文件 ID>"}`；`outgroup` / `highlight_tips` 的名字必须与树里末端名**完全一致**，写错会报错并列出可用末端名。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `tree_rooted.nwk` | `rooted_tree` | 定根后的 Newick 树 |
| `tip_table.tsv` | `tip_table` | 列：`tip_name` / `is_outgroup` / `is_highlight` / `distance_to_root` |
| `internal_node_table.tsv` | `internal_node_table` | 列：`node_id` / `support_label` / `SH_aLRT` / `UFBoot` / `branch_length` / `n_descendant_tips` / `clade_tips` |
| `tree_plot.png` / `tree_plot.pdf` / `tree_plot.svg` | — | 发表级树图（600 dpi PNG、矢量 PDF/SVG，文字可编辑） |

> 图片不属于可登记文本产物，未写进 `outputs.json`，但都在节点 `output/` 第一级。

## 四、发表级出图要点

- 节点支持值用圆点分档（≥95 实心黑、75–95 灰、<75 空心）+ 左上角图例，避免在密集枝条上堆数字；需要具体数值时用 `support_style=both`。
- 单色线条（0.9 pt）+ 无边框、`bbox_inches=tight`，可直接排版进单/双栏（宽 8.5 in）。
- PDF 用 `pdf.fonttype=42`（TrueType），文字可在 Illustrator 里编辑；SVG 文字保留为文本。
- 外群 / 目标类群用淡色底带 + 彩色加粗标签区分，配色为印刷友好的深红 `#c0392b` 与深蓝 `#1f4e79`。
- 比例尺自动取 1/2/5×10^k 的整数刻度，标注 `substitutions/site`。

## 五、注意事项

- 外群定根是在「外群 LCA 与其父节点之间那条枝」的中点切开建新根，两侧枝长各取原枝长一半（仅影响可视化布局，不改拓扑）。
- 外群已位于根分支时脚本提示并保持原根。
- 纯 Python 实现（`main.py`，固定读当前目录 `params.json`），只依赖 matplotlib。
- 字号请按最终排版宽度选：插入到 180 mm 双栏时约 6–8 pt，插入到 90 mm 单栏时用 5–6 pt。