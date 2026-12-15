set -euo pipefail

OD=$(jq -r '.output_dir' params.json)
CLEAN_MODE=$(jq -r '.clean_mode // "strict"' params.json)
ALIGNER=$(jq -r '.aligner // "clustal"' params.json)
ALIGNMENT=$(jq -r '.alignment // "core"' params.json)
CPUS=$(jq -r '.cpus // 8' params.json)
EXTRA_ARGS=$(jq -r '.extra_args // ""' params.json)

mkdir -p "$OD/tmp/gff"

# gff_files 多选时是对象数组，单选时是单个对象，两种形态都兼容
if [ "$(jq -r '.gff_files | type' params.json)" = "array" ]; then
  mapfile -t RAWPATHS < <(jq -r '.gff_files[].path' params.json)
else
  RAWPATHS=("$(jq -r '.gff_files.path' params.json)")
fi

# 收集 GFF 到 tmp/gff：Panaroo 用文件名（去扩展名）作为样本名，重名时加序号前缀
INPUTS=()
NGEN=0
for GFF in "${RAWPATHS[@]}"; do
  [ -z "$GFF" ] && continue
  if [ ! -s "$GFF" ]; then
    echo "GFF 文件不存在或为空: $GFF" >&2
    exit 1
  fi
  NGEN=$((NGEN + 1))
  BASE=$(basename "$GFF")
  if [ -e "$OD/tmp/gff/$BASE" ]; then
    BASE="${NGEN}_${BASE}"
  fi
  cp "$GFF" "$OD/tmp/gff/$BASE"
  INPUTS+=("$OD/tmp/gff/$BASE")
done

if [ "$NGEN" -lt 2 ]; then
  echo "Panaroo 至少需要 2 个 GFF 文件，当前只有 $NGEN 个" >&2
  exit 1
fi

echo "参与分析的基因组（$NGEN 个）:"
printf '  %s\n' "${INPUTS[@]}"

# panaroo 装在名为 panaroo 的 conda 环境里，用命令调用，不写死安装路径
if command -v mamba >/dev/null 2>&1; then
  RUNNER="mamba run -n panaroo"
else
  RUNNER="conda run -n panaroo --no-capture-output"
fi

rm -rf "$OD/tmp/panaroo"

# panaroo 只有指定 --alignment core/pan 时才会做多序列比对并输出 core_gene_alignment.aln
ALN_OPT=""
if [ "$ALIGNER" != "none" ] && [ "$ALIGNMENT" != "none" ]; then
  ALN_OPT="--alignment $ALIGNMENT"
fi

echo "运行命令: $RUNNER panaroo -i ${INPUTS[*]} -o $OD/tmp/panaroo --clean-mode $CLEAN_MODE --aligner $ALIGNER $ALN_OPT -t $CPUS $EXTRA_ARGS"

# shellcheck disable=SC2086
$RUNNER panaroo -i "${INPUTS[@]}" -o "$OD/tmp/panaroo" \
  --clean-mode "$CLEAN_MODE" --aligner "$ALIGNER" $ALN_OPT -t "$CPUS" $EXTRA_ARGS

# 主要产物复制到 output 第一级
for F in gene_presence_absence.csv gene_presence_absence_roary.csv summary_statistics.txt core_gene_alignment.aln core_gene_alignment_filtered.aln final_graph.gml combined_protein_CDS.fasta; do
  if [ -s "$OD/tmp/panaroo/$F" ]; then
    cp "$OD/tmp/panaroo/$F" "$OD/$F"
  fi
done

echo "===== Panaroo 泛基因组统计 ====="
cat "$OD/summary_statistics.txt"

# 按实际存在情况登记产物（aligner=none 时没有 core_gene_alignment.aln）
rm -f "$OD/tmp/entries.txt"
for ENTRY in gene_presence_absence_csv:gene_presence_absence.csv gene_presence_absence_roary_csv:gene_presence_absence_roary.csv summary_statistics_txt:summary_statistics.txt core_gene_alignment:core_gene_alignment.aln core_gene_alignment_filtered:core_gene_alignment_filtered.aln final_graph_gml:final_graph.gml combined_protein_fasta:combined_protein_CDS.fasta; do
  KEY=$(echo "$ENTRY" | cut -d: -f1)
  FILE=$(echo "$ENTRY" | cut -d: -f2)
  if [ -s "$OD/$FILE" ]; then
    printf '  "%s": "%s"\n' "$KEY" "$OD/$FILE" >> "$OD/tmp/entries.txt"
  fi
done

{
  echo "{"
  paste -sd, "$OD/tmp/entries.txt"
  echo "}"
} > "$OD/outputs.json"

cat "$OD/outputs.json"
