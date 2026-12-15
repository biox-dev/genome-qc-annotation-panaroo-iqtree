# Prokka基因组注释（bash）：输入基因组核酸序列，预测基因并做功能注释

对用户输入的细菌 / 古菌 / 病毒基因组核酸 FASTA 调用 prokka 做基因预测 + 功能注释，
产出 GFF3、GenBank、蛋白序列（faa）、基因核酸序列（fna / ffn）、注释总表（tsv）与统计表（txt）。
prokka 装在名为 `prokka` 的 conda 环境里，脚本用 `mamba run -n prokka prokka ...`（无 mamba 时退化
为 `conda run -n prokka --no-capture-output prokka ...`）调用，不写死任何安装路径。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `genome_file`（基因组序列） | FASTA（`.fa` / `.fasta` / `.fna` / `.fsa` / `.fas`） | **核酸**序列（不是蛋白序列），可单条染色体也可多 contig，首行 `>chr` 或 `>contig_1` 均可。 |

示例（本项目 OCF-1-PACBIO-HIFI.fsa 前两行）：

```
>Chr [gcode=11] [organism=Ligilactobacillus species] [strain=strain]
GTGCTTGATCTTGAAACTTTATGGCAGTATATCCGCGATAAATTCGAAGCTGAATTTTCG
```

`prefix` / `locustag` 都可以不填：`prefix` 缺省取基因组文件名去扩展名；`locustag` 缺省由 `prefix`
去掉非字母数字字符得到（prokka 不指定 locustag 时会随机生成基因编号前缀，如 `FKIBEHHP_00001`，不可复现）。

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `genome_file` | 对象（FileSelect） | 基因组序列文件的**文件 ID**（不是路径），填 `@file:<id>` 冒号后的数字；脚本从 `params.json` 的 `.genome_file.path` 读真实路径。 |
| `kingdom` | 字符串 | `prokka --kingdom`，可选 `Bacteria` / `Archaea` / `Viruses` / `Mitochondria`，默认 `Bacteria`。 |
| `genus` | 字符串 | `prokka --genus`，如 `Ligilactobacillus`；留空则不传该参数。 |
| `species` | 字符串 | `prokka --species` 种加词，如 `crispatus`；留空则不传。 |
| `strain` | 字符串 | `prokka --strain`，菌株名；留空则不传。 |
| `gcode` | 数字 | `prokka --gcode` 遗传密码表编号，细菌常用 `11`。 |
| `prefix` | 字符串 | 输出文件前缀；留空时取基因组文件名去扩展名。 |
| `locustag` | 字符串 | `prokka --locustag` 基因编号前缀；留空时由 `prefix` 规整得到。 |
| `cpus` | 数字 | `prokka --cpus` 线程数，默认 8。 |
| `extra_args` | 字符串 | 追加给 prokka 的额外参数（如 `--rfam --addgenes`）；留空则不追加。 |

### 参数示例（可直接复制运行）

```json
{
  "genome_file": { "file": "2124701141664010240" },
  "kingdom": "Bacteria",
  "genus": "Ligilactobacillus",
  "gcode": 11,
  "cpus": 8,
  "prefix": "OCF-1-PACBIO-HIFI",
  "locustag": "OCF1"
}
```

> 关键提醒：`genome_file` 必须给**对象**且带 `file` 键（文件 ID 字符串），只给路径或文件名后端解析不出 `path`；
> `gcode` / `cpus` 给原生数字，不要写成字符串；`prefix` / `locustag` 建议显式给出，方便产物命名与后续复用。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<prefix>.gff` | `prokka_gff` | GFF3 注释（gene / CDS / tRNA / rRNA 全部特征） |
| `<prefix>.gbk` | `prokka_gbk` | GenBank 注释文件 |
| `<prefix>.faa` | `prokka_faa` | 预测基因的蛋白序列，可直接喂 eggNOG-mapper / dbCAN 等 |
| `<prefix>.fna` | `prokka_fna` | 预测基因的核酸序列 |
| `<prefix>.ffn` | `prokka_ffn` | 基因特征核酸序列（含 RNA 基因） |
| `<prefix>.tsv` | `prokka_tsv` | 注释总表（`locus_tag` / `ftype` / `length_bp` / `gene` / `EC_number` / `COG` / `product`），role=TABLE，下游 FileSelect 可选 |
| `<prefix>.txt` | `prokka_summary_txt` | 注释统计（contigs / bases / CDS / rRNA / tRNA / tmRNA） |
| `outputs.json` | — | 上述产物的登记信息，供下游节点按契约名引用 |

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

项目里选本脚本建分析节点，选择基因组 FASTA，填 kingdom / genus / gcode，运行即可。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "2125867319841263616",
  node_name: "<基因组文件名去扩展名>_prokka",
  request_param: <上面的参数示例>,
  run: true
)
```

同一基因组换参数再跑时，另建一个节点并给不同的 `prefix`，产物文件名互不覆盖。

## 五、注意事项

- 输入必须是**核酸**序列；传蛋白序列会报错（prokka 只接受 DNA）。
- 2 Mb 细菌基因组约 1 分钟；基因组更大或多 contig 多时调大 `cpus`。
- `prokka --listdb` 只有 `Enterococcus` / `Escherichia` / `Staphylococcus` 的属级库；其它属（如
  `Ligilactobacillus`）只用 kingdom 库，属名仍会写进注释结果但不额外提升注释精度。
- 报错 `prokka: command not found` / `run 失败` → 该容器里没有名为 `prokka` 的 conda 环境，需先装：
  `mamba install -y -n prokka -c conda-forge -c bioconda prokka`。
- 报错 `mamba: command not found` 且 `conda: command not found` → 容器里没有 conda，换带 conda 的容器模板。
- 报错 `jq: command not found` → 容器缺 jq，换容器模板或装 jq。
