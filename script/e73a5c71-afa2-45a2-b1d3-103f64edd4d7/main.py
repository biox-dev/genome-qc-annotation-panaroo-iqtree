import json
import os
import shutil
import subprocess

# 读参数
with open("params.json", encoding="utf-8") as f:
    params = json.load(f)

output_dir = params["output_dir"]
os.makedirs(output_dir, exist_ok=True)

aln = params["alignment"]["path"]
prefix = params.get("prefix") or "iqtree"
model = params.get("model") or "MFP"
ufboot = int(params.get("ufboot", 1000))
alrt = int(params.get("alrt", 1000))
threads = int(params.get("threads", 4))
extra_args = params.get("extra_args") or ""

work_dir = os.path.join(output_dir, "work")
os.makedirs(work_dir, exist_ok=True)

# 通过 conda 环境 iqtree3 调用 iqtree3
if shutil.which("mamba"):
    cmd = ["mamba", "run", "-n", "iqtree3"]
else:
    cmd = ["conda", "run", "-n", "iqtree3", "--no-capture-output"]

cmd += ["iqtree3", "-s", aln, "-m", model, "-T", str(threads), "--prefix", prefix, "-redo"]
if ufboot > 0:
    cmd += ["-B", str(ufboot)]
if alrt > 0:
    cmd += ["--alrt", str(alrt)]
if extra_args.strip():
    cmd += extra_args.split()

subprocess.run(cmd, cwd=work_dir, check=True)

# 交付产物放到 output/ 第一级
tree_src = os.path.join(work_dir, prefix + ".treefile")
report_src = os.path.join(work_dir, prefix + ".iqtree")
tree_dst = os.path.join(output_dir, prefix + ".treefile")
report_dst = os.path.join(output_dir, prefix + ".iqtree")
shutil.copy(tree_src, tree_dst)
shutil.copy(report_src, report_dst)

outputs = {"tree": tree_dst, "iqtree_report": report_dst}
with open(os.path.join(output_dir, "outputs.json"), "w", encoding="utf-8") as f:
    json.dump(outputs, f, indent=2)
