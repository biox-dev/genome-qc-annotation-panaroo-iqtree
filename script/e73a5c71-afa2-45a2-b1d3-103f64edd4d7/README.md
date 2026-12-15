# IQ-TREE3 系统发育树构建

输入一份多序列比对（FASTA 格式，如 Panaroo 泛基因组分析产出的 `core_gene_alignment.aln`），用 IQ-TREE 3 通过最大似然法构建系统发育树：默认 `-m MFP` 调用 ModelFinder 自动挑选最优核苷酸替换模型，并同时给出超快自举（UFBoot）与 SH-aLRT 支持值。产出 Newick 树文件与 IQ-TREE 完整报告。


## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `alignment`（多序列比对） | FASTA 格式的多序列比对文本（`.aln` / `.fa` / `.fasta`，首行 `>序列名`） | 所有序列必须**已对齐且等长**，只含核苷酸字符（ACGTN-）；序列名不能含空格。核心基因串联比对（core_gene_alignment.aln）可直接使用。 |

本项目输入示例（`core_gene_alignment.aln`，23 条序列，约 34 MB）：

```
>GCF_009738225.1_ASM973822v1_genomic
ATGCAAGATAAGTTAGTGATTCATGGAGCAAGAGCTCACAATTTAAAAAA...
>GCF_009738245.1_ASM973824v1_genomic
...
```

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `alignment` | 对象（FileSelect） | 比对文件的**文件 ID**（填 `@file:<id>` 冒号后的数字），脚本从 `params["alignment"]["path"]` 读路径。 |
| `prefix` | 字符串 | 输出文件名前缀，默认 `iqtree`。产物命名为 `<prefix>.treefile` / `<prefix>.iqtree`。 |
| `model` | 字符串（下拉） | 替换模型，取值 `MFP`（默认，自动选模型并建树）/ `TEST`（仅模型选择）/ `GTR+F+I+G4` / `TVM+F+I+G4` / `HKY+F+G4` / `JC`。 |
| `ufboot` | 数字 | 超快自举次数（`-B`），默认 1000，填 0 关闭。 |
| `alrt` | 数字 | SH-aLRT 检验次数（`--alrt`），默认 1000，填 0 关闭。 |
| `threads` | 数字 | 线程数（`-T`），默认 4。 |
| `extra_args` | 字符串 | 可选，追加到 iqtree3 命令行的额外参数，如 `-o GCF_009738225.1_ASM973822v1_genomic --seed 123`。留空即不追加。 |

### 参数示例（可直接复制运行）

```json
{
  "alignment": { "file": "2132660578395623424" },
  "prefix": "core_gene_iqtree3",
  "model": "MFP",
  "ufboot": 1000,
  "alrt": 1000,
  "threads": 4,
  "extra_args": ""
}
```

> 关键提醒：`alignment` 必须写成对象形态 `{"file": "<文件 ID>"}`（不是文件路径字符串）；`model` 只能取下表列出的取值；`ufboot` / `alrt` 是 JSON 数字不是字符串。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<prefix>.treefile` | `tree` | 最大似然树，Newick 格式，节点上带 SH-aLRT / UFBoot 支持值 |
| `<prefix>.iqtree` | `iqtree_report` | IQ-TREE 完整报告：最优模型、似然值、树长、自举支持值、碱基频率等 |
| `outputs.json` | — | 上述产物的登记信息，供下游节点按契约名引用 |

> `output/work/` 下另有 IQ-TREE 的全部中间文件（`*.log`、`*.ckp.gz`、`*.contree`、`*.model.gz` 等），属临时文件，不作为交付产物。

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

在项目里选本脚本建分析节点，表单里选比对文件、填前缀与各项参数后运行。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "<脚本 ID>",
  name: "core_gene_alignment_IQ-TREE3系统发育树",
  request_param: <上面的参数示例>,
  run: true
)
```

## 五、注意事项

- 比对必须是已对齐的核苷酸比对；未对齐的原始序列请先做比对（如 MAFFT）再用本脚本。
- `-m MFP` + `-B 1000` + `--alrt 1000` 在大比对（>1 Mb）上可能运行较久，可先用 `threads` 提高并行度；只想要树不要自举时把 `ufboot` / `alrt` 设为 0。
- IQ-TREE 3 通过 conda 环境 `iqtree3` 调用（`mamba run -n iqtree3 iqtree3`，无 mamba 时退化 `conda run -n iqtree3 --no-capture-output iqtree3`），若日志报找不到 `iqtree3` 命令，说明容器里还没装该软件，需要先安装。
- 脚本主体是 Python（`main.py`，位置参数不依赖，固定读当前目录 `params.json`）；中间文件在 `output/work/`。
- IQ-TREE 要求 `-B`（ufboot）不少于 1000，且**序列数不少于 4 条**；脚本会先数比对里的序列数：
  < 4 条时自动关闭 UFBoot（保留 `--alrt`/模型选择，仍能出树）并在日志打印 WARNING，< 3 条直接报错退出（IQ-TREE 无法建树）。
- 报错 `Alignment has N sequences ...` 之类信息通常是输入文件不是有效比对，用 `head` 检查文件头即可确认。
