import json
import os
import shutil
import subprocess

with open("params.json", encoding="utf-8") as f:
    params = json.load(f)

output_dir = params["output_dir"]
os.makedirs(output_dir, exist_ok=True)

fasta_path = params["genome"]["path"]
genome_name = os.path.splitext(params["genome"]["file_name"])[0]
min_contig = str(int(params["min_contig"]))
threads = str(int(params["threads"]))

# QUAST 输出目录放 tmp，最终只把表格类产物拷到 output 第一级
quast_dir = os.path.join(output_dir, "tmp", "quast")
if os.path.isdir(quast_dir):
    shutil.rmtree(quast_dir)
os.makedirs(quast_dir, exist_ok=True)

quast_cmd = ["mamba", "run", "-n", "quast", "quast.py",
             "-o", quast_dir,
             "-t", threads,
             "--min-contig", min_contig,
             fasta_path]
print("运行 QUAST:", " ".join(quast_cmd))
subprocess.run(quast_cmd, check=True)

# 拷出 QUAST 的两张报表
report_path = os.path.join(output_dir, "quast_report.tsv")
transposed_path = os.path.join(output_dir, "quast_transposed_report.tsv")
shutil.copy(os.path.join(quast_dir, "report.tsv"), report_path)
shutil.copy(os.path.join(quast_dir, "transposed_report.tsv"), transposed_path)

# 从 transposed_report 抽出关键质控指标，写成纵向汇总表
with open(transposed_path, encoding="utf-8") as f:
    lines = [line.rstrip("\n") for line in f if line.strip()]
header = lines[0].split("\t")
values = lines[1].split("\t")
report = dict(zip(header, values))

key_metrics = [
    ("Assembly", "assembly"),
    ("# contigs", "num_contigs"),
    ("# contigs (>= 0 bp)", "num_contigs_ge_0bp"),
    ("# contigs (>= 1000 bp)", "num_contigs_ge_1kb"),
    ("# contigs (>= 5000 bp)", "num_contigs_ge_5kb"),
    ("# contigs (>= 10000 bp)", "num_contigs_ge_10kb"),
    ("# contigs (>= 25000 bp)", "num_contigs_ge_25kb"),
    ("# contigs (>= 50000 bp)", "num_contigs_ge_50kb"),
    ("Total length", "total_length_bp"),
    ("Total length (>= 0 bp)", "total_length_ge_0bp"),
    ("Total length (>= 1000 bp)", "total_length_ge_1kb"),
    ("Total length (>= 10000 bp)", "total_length_ge_10kb"),
    ("Largest contig", "largest_contig_bp"),
    ("GC (%)", "GC_percent"),
    ("N50", "N50_bp"),
    ("N90", "N90_bp"),
    ("auN", "auN"),
    ("L50", "L50"),
    ("L90", "L90"),
    ("# N's per 100 kbp", "N_per_100kbp"),
]

summary_rows = [("genome", genome_name)]
for key, metric in key_metrics:
    if key in report:
        summary_rows.append((metric, report[key]))

summary_path = os.path.join(output_dir, "quast_summary.tsv")
with open(summary_path, "w", encoding="utf-8") as f:
    f.write("metric\tvalue\n")
    for metric, value in summary_rows:
        f.write("%s\t%s\n" % (metric, value))

with open(os.path.join(output_dir, "outputs.json"), "w", encoding="utf-8") as f:
    json.dump({
        "quast_summary": summary_path,
        "quast_report": report_path,
        "quast_transposed": transposed_path,
    }, f, ensure_ascii=False, indent=2)

print("QUAST 质控完成:", summary_path)
