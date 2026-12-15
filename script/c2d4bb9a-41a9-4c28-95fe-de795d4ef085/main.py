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
threads = str(int(params["threads"]))
db_path = params["checkm2_db"]["path"]
# CheckM2 的 --database_path 实际指向 DIAMOND 库文件；登记的是目录时在目录里找 dmnd
if os.path.isdir(db_path):
    for root, dirs, files in os.walk(db_path):
        if "uniref100.KO.1.dmnd" in files:
            db_path = os.path.join(root, "uniref100.KO.1.dmnd")
            break

# 逐条读 FASTA，记录 contig 名与序列
records = []
name = None
seq = []
with open(fasta_path) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.upper())
if name is not None:
    records.append((name, "".join(seq)))

# 逐 contig 统计长度、GC、N
contig_rows = []
tot_a = tot_c = tot_g = tot_t = tot_n = 0
for cid, s in records:
    a = s.count("A")
    c = s.count("C")
    g = s.count("G")
    t = s.count("T")
    n = len(s) - a - c - g - t
    acgt = a + c + g + t
    gc_pct = round((g + c) / acgt * 100, 2) if acgt > 0 else 0.0
    contig_rows.append((cid, len(s), gc_pct, n))
    tot_a += a
    tot_c += c
    tot_g += g
    tot_t += t
    tot_n += n

lengths = [row[1] for row in contig_rows]
total_len = sum(lengths)
acgt_total = tot_a + tot_c + tot_g + tot_t
gc_percent = round((tot_g + tot_c) / acgt_total * 100, 2) if acgt_total > 0 else 0.0
n_percent = round(tot_n / total_len * 100, 3) if total_len > 0 else 0.0
longest = max(lengths)
shortest = min(lengths)
mean_len = round(total_len / len(lengths), 1)

# 按长度降序累计算 N10 / N50 / N90 与对应 L 值
sorted_len = sorted(lengths, reverse=True)
targets = {10: total_len * 0.10, 50: total_len * 0.50, 90: total_len * 0.90}
nx = {}
cum = 0
for i, l in enumerate(sorted_len, start=1):
    cum += l
    for x in (10, 50, 90):
        if x not in nx and cum >= targets[x]:
            nx[x] = (l, i)

stats_rows = [
    ("genome", genome_name),
    ("contig_num", len(lengths)),
    ("genome_size_bp", total_len),
    ("genome_size_mb", round(total_len / 1000000, 3)),
    ("longest_contig_bp", longest),
    ("shortest_contig_bp", shortest),
    ("mean_contig_length_bp", mean_len),
    ("N10_bp", nx[10][0]),
    ("L10", nx[10][1]),
    ("N50_bp", nx[50][0]),
    ("L50", nx[50][1]),
    ("N90_bp", nx[90][0]),
    ("L90", nx[90][1]),
    ("GC_content_percent", gc_percent),
    ("N_bases", tot_n),
    ("N_percent", n_percent),
    ("contigs_ge_1kb", sum(1 for l in lengths if l >= 1000)),
    ("contigs_ge_10kb", sum(1 for l in lengths if l >= 10000)),
    ("contigs_ge_100kb", sum(1 for l in lengths if l >= 100000)),
]

contig_path = os.path.join(output_dir, "contig_stats.tsv")
with open(contig_path, "w", encoding="utf-8") as f:
    f.write("contig_id\tlength_bp\tGC_percent\tN_bases\n")
    for row in contig_rows:
        f.write("%s\t%d\t%.2f\t%d\n" % row)

# 调用 CheckM2 评估完整度与污染度
checkm_dir = os.path.join(output_dir, "tmp", "checkm2")
if os.path.isdir(checkm_dir):
    shutil.rmtree(checkm_dir)
os.makedirs(checkm_dir, exist_ok=True)
checkm_cmd = ["mamba", "run", "-n", "checkm2", "checkm2", "predict",
              "--input", fasta_path, "--output-directory", checkm_dir,
              "--threads", threads, "--database_path", db_path,
              "--force", "--remove_intermediates"]
print("运行 CheckM2:", " ".join(checkm_cmd))
subprocess.run(checkm_cmd, check=True)

report_src = os.path.join(checkm_dir, "quality_report.tsv")
checkm_path = os.path.join(output_dir, "checkm2_quality_report.tsv")
shutil.copy(report_src, checkm_path)

# 把 CheckM2 的完整度 / 污染度等指标并入汇总表
with open(report_src, encoding="utf-8") as f:
    lines = [line.rstrip("\n") for line in f if line.strip()]
header = lines[0].split("\t")
values = lines[1].split("\t")
report = dict(zip(header, values))

for key, metric in [("Completeness", "checkm2_completeness_percent"),
                    ("Contamination", "checkm2_contamination_percent"),
                    ("Genome_Size", "checkm2_genome_size_bp"),
                    ("Coding_Density", "checkm2_coding_density"),
                    ("Total_Coding_Sequences", "checkm2_total_coding_sequences"),
                    ("Contig_N50", "checkm2_contig_N50"),
                    ("GC_Content", "checkm2_gc_content"),
                    ("Completeness_Model_Used", "checkm2_model")]:
    if key in report:
        stats_rows.append((metric, report[key]))

stats_path = os.path.join(output_dir, "genome_stats.tsv")
with open(stats_path, "w", encoding="utf-8") as f:
    f.write("metric\tvalue\n")
    for metric, value in stats_rows:
        f.write("%s\t%s\n" % (metric, value))

with open(os.path.join(output_dir, "outputs.json"), "w", encoding="utf-8") as f:
    json.dump({
        "genome_stats": stats_path,
        "contig_stats": contig_path,
        "checkm2_quality": checkm_path,
    }, f, ensure_ascii=False, indent=2)

print("统计完成:", stats_path)
