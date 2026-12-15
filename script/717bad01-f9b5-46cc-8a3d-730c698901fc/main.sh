set -euo pipefail

# 节点会把参数写成当前目录下的 params.json，用 jq 读取
OD=$(jq -r '.output_dir' params.json)
GENOME=$(jq -r '.genome_file.path' params.json)
KINGDOM=$(jq -r '.kingdom // "Bacteria"' params.json)
GCODE=$(jq -r '.gcode // 11' params.json)
CPUS=$(jq -r '.cpus // 8' params.json)
GENUS=$(jq -r '.genus // ""' params.json)
SPECIES=$(jq -r '.species // ""' params.json)
STRAIN=$(jq -r '.strain // ""' params.json)
EXTRA=$(jq -r '.extra_args // ""' params.json)

mkdir -p "$OD/tmp"

# prefix 留空时用基因组文件名去扩展名
PREFIX=$(jq -r '.prefix // ""' params.json)
if [ -z "$PREFIX" ]; then
  PREFIX=$(basename "$GENOME")
  PREFIX="${PREFIX%.*}"
fi

# locustag 留空时由 prefix 规整得到，避免 prokka 随机生成基因编号前缀
LOCUSTAG=$(jq -r '.locustag // ""' params.json)
if [ -z "$LOCUSTAG" ]; then
  LOCUSTAG=$(echo "$PREFIX" | sed 's/[^A-Za-z0-9_]/_/g' | cut -c1-16)
  case "$LOCUSTAG" in
    [0-9]*) LOCUSTAG="TAG$LOCUSTAG" ;;
  esac
fi

# prokka 装在名为 prokka 的 conda 环境里，用命令调用，不写死安装路径
if command -v mamba >/dev/null 2>&1; then
  RUNNER="mamba run -n prokka"
else
  RUNNER="conda run -n prokka --no-capture-output"
fi

# 组装可选参数
OPT=""
[ -n "$GENUS" ] && OPT="$OPT --genus $GENUS"
[ -n "$SPECIES" ] && OPT="$OPT --species $SPECIES"
[ -n "$STRAIN" ] && OPT="$OPT --strain $STRAIN"
[ -n "$EXTRA" ] && OPT="$OPT $EXTRA"

echo "运行命令: $RUNNER prokka --outdir $OD/tmp/prokka --prefix $PREFIX --kingdom $KINGDOM --gcode $GCODE --cpus $CPUS --locustag $LOCUSTAG --force $OPT $GENOME"

# shellcheck disable=SC2086
$RUNNER prokka --outdir "$OD/tmp/prokka" --prefix "$PREFIX" \
  --kingdom "$KINGDOM" --gcode "$GCODE" --cpus "$CPUS" \
  --locustag "$LOCUSTAG" --force $OPT "$GENOME"

# 把 prokka 主要产物复制到 output 第一级
for EXT in gff gbk faa fna ffn tsv txt; do
  cp "$OD/tmp/prokka/$PREFIX.$EXT" "$OD/$PREFIX.$EXT"
done

echo "===== prokka 注释统计 ====="
cat "$OD/$PREFIX.txt"

cat > "$OD/outputs.json" <<EOF
{
  "prokka_gff": "$OD/$PREFIX.gff",
  "prokka_gbk": "$OD/$PREFIX.gbk",
  "prokka_faa": "$OD/$PREFIX.faa",
  "prokka_fna": "$OD/$PREFIX.fna",
  "prokka_ffn": "$OD/$PREFIX.ffn",
  "prokka_tsv": "$OD/$PREFIX.tsv",
  "prokka_summary_txt": "$OD/$PREFIX.txt"
}
EOF
