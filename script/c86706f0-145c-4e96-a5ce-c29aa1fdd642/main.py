import json
import os
import subprocess
import sys

params_path, output_dir = sys.argv[1], sys.argv[2]
with open(params_path, encoding="utf-8") as f:
    params = json.load(f)

os.makedirs(output_dir, exist_ok=True)
work_dir = os.path.join(output_dir, "work")
os.makedirs(work_dir, exist_ok=True)

frag_len = int(params.get("frag_len", 3000))
kmer = int(params.get("kmer_size", 16))
min_fraction = float(params.get("min_fraction", 0.2))
threads = int(params.get("threads", 4))
# 产物文件名前缀（表单不再暴露，固定前缀）
name = "multi_genome_ANI"

# 1. 取基因组文件列表：FileSelect 多选解析成文件记录数组，每项取 path
file_records = params["genome_list"]
genome_paths = [item["path"] for item in file_records]
genome_names = [os.path.splitext(os.path.basename(p))[0] for p in genome_paths]

if len(genome_paths) < 2:
    sys.exit("基因组数量不足 2 个，无法做两两 ANI（当前 %d 个）" % len(genome_paths))

print("参与比较的基因组 %d 个：" % len(genome_paths))
for genome_name, path in zip(genome_names, genome_paths):
    print("  %s\t%s" % (genome_name, path))

# 2. 写 fastANI 的 query / reference 列表（同一个列表，即所有两两组合）
list_path = os.path.join(work_dir, "genome_list.txt")
with open(list_path, "w", encoding="utf-8") as f:
    for path in genome_paths:
        f.write(path + "\n")

# 3. 一次调用 fastANI 完成全部两两比较
raw_path = os.path.join(work_dir, name + "_fastani_raw.txt")
cmd = ["conda", "run", "-n", "fastani", "--no-capture-output", "fastANI",
       "--ql", list_path, "--rl", list_path, "-o", raw_path,
       "--fragLen", str(frag_len), "-k", str(kmer),
       "--minFraction", str(min_fraction), "-t", str(threads)]
print("运行命令: " + " ".join(cmd))
proc = subprocess.run(cmd, capture_output=True, text=True)
print(proc.stdout[-2000:])
if proc.stderr.strip():
    print(proc.stderr[-2000:])

# 4. 解析结果：以 fasta 文件名为键，值 = (ANI, 比对片段数, query 总片段数)
results = {}
with open(raw_path, encoding="utf-8") as f:
    for line in f:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 5:
            continue
        key = (os.path.basename(cols[0]), os.path.basename(cols[1]))
        results[key] = (float(cols[2]), int(cols[3]), int(cols[4]))

print("fastANI 返回可比对基因组对: %d" % len(results))

# 5. 组装 n×n 矩阵：每对有结果就取两方向均值，没结果记 NA，对角线固定 100
n = len(genome_paths)
ani_matrix = [["NA"] * n for _ in range(n)]
af_matrix = [["NA"] * n for _ in range(n)]
pairs = []

for i in range(n):
    ani_matrix[i][i] = "100.00"
    af_matrix[i][i] = "100.00"

for i in range(n):
    for j in range(i + 1, n):
        key_ij = (os.path.basename(genome_paths[i]), os.path.basename(genome_paths[j]))
        key_ji = (os.path.basename(genome_paths[j]), os.path.basename(genome_paths[i]))
        both = [results[key] for key in (key_ij, key_ji) if key in results]

        if not both:
            print("%s vs %s: 无结果（ANI 低于 fastANI 可检测范围）" % (genome_names[i], genome_names[j]))
            pairs.append([genome_names[i], genome_names[j], "NA", "NA", 0, 0, 0, 0])
            continue

        ani = round(sum(x[0] for x in both) / len(both), 2)
        af = round(100.0 * sum(x[1] for x in both) / sum(x[2] for x in both), 2)
        ani_matrix[i][j] = ani_matrix[j][i] = "%.2f" % ani
        af_matrix[i][j] = af_matrix[j][i] = "%.2f" % af

        mapped_ij, total_ij = (results[key_ij][1], results[key_ij][2]) if key_ij in results else (0, 0)
        mapped_ji, total_ji = (results[key_ji][1], results[key_ji][2]) if key_ji in results else (0, 0)
        pairs.append([genome_names[i], genome_names[j], ani, af, mapped_ij, total_ij, mapped_ji, total_ji])
        print("%s vs %s: ANI %.2f%%, AF %.2f%%" % (genome_names[i], genome_names[j], ani, af))

# 6. 写出 ANI 矩阵、AF 矩阵与两两明细表
ani_matrix_path = os.path.join(output_dir, name + "_ani_matrix.tsv")
with open(ani_matrix_path, "w", encoding="utf-8") as f:
    f.write("genome\t" + "\t".join(genome_names) + "\n")
    for i in range(n):
        f.write(genome_names[i] + "\t" + "\t".join(ani_matrix[i]) + "\n")

af_matrix_path = os.path.join(output_dir, name + "_af_matrix.tsv")
with open(af_matrix_path, "w", encoding="utf-8") as f:
    f.write("genome\t" + "\t".join(genome_names) + "\n")
    for i in range(n):
        f.write(genome_names[i] + "\t" + "\t".join(af_matrix[i]) + "\n")

pairs_path = os.path.join(output_dir, name + "_ani_pairs.tsv")
with open(pairs_path, "w", encoding="utf-8") as f:
    f.write("genome_a\tgenome_b\tani_percent\taf_percent\t"
            "mapped_fragments_ab\ttotal_fragments_ab\tmapped_fragments_ba\ttotal_fragments_ba\n")
    for row in pairs:
        f.write("\t".join(str(v) for v in row) + "\n")

print("写出产物：")
print("  " + ani_matrix_path)
print("  " + af_matrix_path)
print("  " + pairs_path)

with open(os.path.join(output_dir, "outputs.json"), "w", encoding="utf-8") as f:
    json.dump({"ani_matrix": ani_matrix_path, "af_matrix": af_matrix_path, "ani_pairs": pairs_path},
              f, ensure_ascii=False, indent=2)
