import json
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


class Node:
    def __init__(self, label=None, length=0.0):
        self.label = label
        self.length = length
        self.children = []


def parse_newick(text):
    text = text.strip()
    if text.endswith(";"):
        text = text[:-1]
    pos = [0]

    def parse_node():
        node = Node()
        if pos[0] < len(text) and text[pos[0]] == "(":
            pos[0] += 1
            while True:
                node.children.append(parse_node())
                if pos[0] < len(text) and text[pos[0]] == ",":
                    pos[0] += 1
                    continue
                break
            if pos[0] < len(text) and text[pos[0]] == ")":
                pos[0] += 1
        start = pos[0]
        while pos[0] < len(text) and text[pos[0]] not in "(),:;":
            pos[0] += 1
        label = text[start:pos[0]].strip().strip("'\"")
        if label:
            node.label = label
        if pos[0] < len(text) and text[pos[0]] == ":":
            pos[0] += 1
            start = pos[0]
            while pos[0] < len(text) and text[pos[0]] not in "(),;":
                pos[0] += 1
            raw = text[start:pos[0]].strip()
            node.length = float(raw) if raw else 0.0
        return node

    return parse_node()


def get_leaves(node, out):
    if not node.children:
        out.append(node)
        return out
    for child in node.children:
        get_leaves(child, out)
    return out


def build_parent(node, parent):
    for child in node.children:
        parent[id(child)] = node
        build_parent(child, parent)
    return parent


def lca_of(nodes, parent):
    first_path = [nodes[0]]
    while id(first_path[-1]) in parent:
        first_path.append(parent[id(first_path[-1])])
    for node in nodes[1:]:
        path = [node]
        while id(path[-1]) in parent:
            path.append(parent[id(path[-1])])
        keep = set(id(x) for x in path)
        first_path = [x for x in first_path if id(x) in keep]
    return first_path[0]


def build_adj(node, adj):
    for child in node.children:
        adj.setdefault(id(node), []).append((child, child.length))
        adj.setdefault(id(child), []).append((node, child.length))
        build_adj(child, adj)
    return adj


def orient(start, came_from, adj):
    new_node = Node(label=start.label)
    stack = [(start, new_node, came_from)]
    while stack:
        cur, cur_new, prev = stack.pop()
        for nb, ln in adj.get(id(cur), []):
            if nb is prev:
                continue
            child_new = Node(label=nb.label, length=ln)
            cur_new.children.append(child_new)
            stack.append((nb, child_new, cur))
    return new_node


def reroot_on_edge(root, child, par):
    edge_length = child.length
    adj = build_adj(root, {})
    side_outgroup = orient(child, par, adj)
    side_rest = orient(par, child, adj)
    side_outgroup.length = edge_length / 2.0
    side_rest.length = edge_length / 2.0
    new_root = Node()
    new_root.children = [side_outgroup, side_rest]
    return new_root


def to_newick(node, is_root=True):
    if node.children:
        text = "(" + ",".join(to_newick(c, False) for c in node.children) + ")"
        if node.label:
            text += node.label
    else:
        text = node.label or ""
    if not is_root:
        text += ":" + format(node.length or 0.0, ".8f")
    return text


def nice_scale(max_x):
    if max_x <= 0:
        return 0.01
    raw = max_x / 5.0
    mag = 10 ** math.floor(math.log10(raw))
    for mult in (1, 2, 5, 10):
        if mult * mag >= raw:
            return mult * mag
    return 10 * mag


def parse_support(label):
    if not label:
        return None, None
    vals = [float(n) for n in re.findall(r"\d+\.?\d*", label)]
    if not vals:
        return None, None
    if len(vals) == 1:
        return None, vals[0]
    return vals[0], vals[-1]


OUTGROUP_COLOR = "#c0392b"
HIGHLIGHT_COLOR = "#1f4e79"
BRANCH_COLOR = "0.12"

# ---------- 读取参数 ----------
with open("params.json", encoding="utf-8") as f:
    params = json.load(f)

output_dir = params["output_dir"]
os.makedirs(output_dir, exist_ok=True)

tree_path = params["tree"]["path"]
outgroup_text = (params.get("outgroup") or "").strip()
support_style = (params.get("support_style") or "").strip().lower()
if not support_style:
    show_support = params.get("show_support", True)
    if isinstance(show_support, str):
        show_support = show_support.strip().lower() in ("true", "1", "yes", "on")
    support_style = "dots" if show_support else "none"
if support_style not in ("dots", "text", "both", "none"):
    support_style = "dots"
highlight_text = (params.get("highlight_tips") or "").strip()
highlight_label = (params.get("highlight_label") or "").strip()
font_size = float(params.get("font_size") or 8)
fig_width = float(params.get("fig_width") or 8.5)
fig_height = float(params.get("fig_height") or 0)
line_width = float(params.get("line_width") or 0.9)
dpi = int(params.get("dpi") or 600)
font_family = (params.get("font_family") or "").strip()
title = (params.get("title") or "").strip()

with open(tree_path, encoding="utf-8") as f:
    newick_text = f.read()

tree = parse_newick(newick_text)
leaves = get_leaves(tree, [])
leaf_names = [leaf.label for leaf in leaves]
print("读入树文件 %s：%d 个末端" % (tree_path, len(leaves)))

# ---------- 外群定根（可选） ----------
outgroup_names = []
for token in outgroup_text.replace(";", ",").replace("\n", ",").replace(" ", ",").split(","):
    if token.strip():
        outgroup_names.append(token.strip())

if outgroup_names:
    missing = [name for name in outgroup_names if name not in leaf_names]
    if missing:
        raise SystemExit("ERROR: 树里找不到这些外群末端名: %s\n可用末端名: %s" % (", ".join(missing), ", ".join(leaf_names)))
    parent = build_parent(tree, {})
    outgroup_nodes = [leaf for leaf in leaves if leaf.label in outgroup_names]
    lca = lca_of(outgroup_nodes, parent)
    if lca is tree:
        print("外群（%s）已经位于当前树的根分支，保持原有根" % ", ".join(outgroup_names))
    else:
        tree = reroot_on_edge(tree, lca, parent[id(lca)])
        print("已按外群重新定根：%s" % ", ".join(outgroup_names))
else:
    print("未指定外群，保持树文件原有根")

outgroup_set = set(outgroup_names)

# ---------- 高亮分组（可选） ----------
all_names = set(leaf_names)
highlight_names = []
for token in highlight_text.replace(";", ",").replace("\n", ",").replace(" ", ",").split(","):
    if token.strip():
        highlight_names.append(token.strip())
missing_hl = [name for name in highlight_names if name not in all_names]
if missing_hl:
    raise SystemExit("ERROR: 高亮列表里这些末端名不在树中: %s" % ", ".join(missing_hl))
highlight_set = set(highlight_names) - outgroup_set

# ---------- 布局：x=根到节点的累计枝长，y=末端顺序 ----------
xpos = {}
ypos = {}
next_y = [0.0]


def layout(node, x):
    xpos[id(node)] = x
    if not node.children:
        ypos[id(node)] = float(next_y[0])
        next_y[0] += 1.0
    else:
        for child in node.children:
            layout(child, x + (child.length or 0.0))
        ypos[id(node)] = sum(ypos[id(c)] for c in node.children) / len(node.children)


layout(tree, 0.0)
n_tips = int(next_y[0])
max_x = max(xpos.values())

# ---------- 绘图（发表级样式） ----------
if fig_height <= 0:
    fig_height = max(3.2, 0.24 * n_tips + 1.2)

plt.rcParams.update({
    "font.family": font_family or "sans-serif",
    "font.sans-serif": ([font_family] if font_family else []) + ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": font_size,
})

fig, ax = plt.subplots(figsize=(fig_width, fig_height))

# 底部分组着色
bands = []
if outgroup_set:
    bands.append((outgroup_set, OUTGROUP_COLOR, "Outgroup"))
if highlight_set:
    bands.append((highlight_set, HIGHLIGHT_COLOR, highlight_label))

for names, color, label in bands:
    ys = [ypos[id(leaf)] for leaf in get_leaves(tree, []) if leaf.label in names]
    y0, y1 = min(ys) - 0.42, max(ys) + 0.42
    ax.add_patch(Rectangle((-max_x * 0.005, y0), max_x * 1.01, y1 - y0,
                           facecolor=color, alpha=0.09, edgecolor="none", zorder=0))
    if label:
        ax.text(0.0, y0 - 0.12, label, ha="left", va="bottom", fontsize=font_size * 0.9,
                style="italic", color=color, zorder=6, clip_on=False,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=0.6))

dot_size = (font_size * 0.95) ** 2


def dot_face(value):
    if value >= 95:
        return "black"
    if value >= 75:
        return "0.55"
    return "white"


def draw(node, is_root=True):
    x = xpos[id(node)]
    y = ypos[id(node)]
    if node.children:
        child_ys = [ypos[id(c)] for c in node.children]
        ax.plot([x, x], [min(child_ys), max(child_ys)], color=BRANCH_COLOR,
                lw=line_width, solid_capstyle="butt", zorder=3)
        for child in node.children:
            ax.plot([x, xpos[id(child)]], [ypos[id(child)], ypos[id(child)]], color=BRANCH_COLOR,
                    lw=line_width, solid_capstyle="butt", zorder=3)
            draw(child, False)
        alrt, ufboot = parse_support(node.label)
        sup = ufboot if ufboot is not None else alrt
        if not is_root and sup is not None and support_style != "none":
            if support_style in ("dots", "both"):
                ax.scatter([x], [y], s=dot_size, facecolor=dot_face(sup), edgecolor="black",
                           linewidth=line_width * 0.7, zorder=5, clip_on=False)
            if support_style in ("text", "both"):
                ax.text(x - max_x * 0.006, y - 0.14, node.label, ha="right", va="bottom",
                        fontsize=font_size * 0.72, color="0.2", zorder=5, clip_on=False)
    else:
        if node.label in outgroup_set:
            color, weight = OUTGROUP_COLOR, "bold"
        elif node.label in highlight_set:
            color, weight = HIGHLIGHT_COLOR, "bold"
        else:
            color, weight = "black", "normal"
        ax.text(x + max_x * 0.008, y, node.label or "", ha="left", va="center",
                fontsize=font_size, color=color, weight=weight, zorder=6, clip_on=False)


draw(tree)

# 支持值图例
if support_style in ("dots", "both"):
    lx = 0.0
    ly = -1.15
    for face, lab in [("black", ">=95"), ("0.55", "75-95"), ("white", "<75")]:
        ax.scatter([lx], [ly], s=dot_size, facecolor=face, edgecolor="black",
                   linewidth=line_width * 0.7, zorder=6, clip_on=False)
        ax.text(lx + max_x * 0.022, ly, lab, va="center", fontsize=font_size * 0.78, clip_on=False)
        lx += max_x * 0.12
    ax.text(lx + max_x * 0.01, ly, "UFBoot support (%)", va="center", fontsize=font_size * 0.78,
            style="italic", color="0.25", clip_on=False)

# 枝长比例尺
scale = nice_scale(max_x)
bar_y = n_tips + 0.15
ax.plot([0, scale], [bar_y, bar_y], color="black", lw=line_width * 1.6, solid_capstyle="butt")
ax.text(scale / 2.0, bar_y + 0.22, "%.3g substitutions/site" % scale, ha="center", va="top",
        fontsize=font_size * 0.85)

if title:
    ax.set_title(title, fontsize=font_size + 2, pad=8)

ax.set_ylim(n_tips + 1.0, -1.75)
ax.set_xlim(-max_x * 0.03, max_x * 1.02)
ax.axis("off")
plt.tight_layout()

png_path = os.path.join(output_dir, "tree_plot.png")
pdf_path = os.path.join(output_dir, "tree_plot.pdf")
svg_path = os.path.join(output_dir, "tree_plot.svg")
fig.savefig(png_path, dpi=dpi, bbox_inches="tight")
fig.savefig(pdf_path, bbox_inches="tight")
fig.savefig(svg_path, bbox_inches="tight")
plt.close(fig)
print("已生成图片: %s / %s / %s" % (png_path, pdf_path, svg_path))

# ---------- 产物表 ----------
nwk_path = os.path.join(output_dir, "tree_rooted.nwk")
with open(nwk_path, "w", encoding="utf-8") as f:
    f.write(to_newick(tree) + ";\n")

tip_rows = []
for leaf in get_leaves(tree, []):
    tip_rows.append((leaf.label,
                     "yes" if leaf.label in outgroup_set else "no",
                     "yes" if leaf.label in highlight_set else "no",
                     xpos[id(leaf)]))
tip_path = os.path.join(output_dir, "tip_table.tsv")
with open(tip_path, "w", encoding="utf-8") as f:
    f.write("tip_name\tis_outgroup\tis_highlight\tdistance_to_root\n")
    for name, is_og, is_hl, dist in sorted(tip_rows, key=lambda r: -r[3]):
        f.write("%s\t%s\t%s\t%.6f\n" % (name, is_og, is_hl, dist))

node_rows = []
node_counter = [0]


def collect_nodes(node):
    tips = get_leaves(node, [])
    if node.children:
        node_counter[0] += 1
        alrt, ufboot = parse_support(node.label)
        node_rows.append((node_counter[0], node.label or "",
                          "" if alrt is None else "%.1f" % alrt,
                          "" if ufboot is None else "%.1f" % ufboot,
                          node.length or 0.0, len(tips),
                          ";".join(t.label or "" for t in tips)))
    for child in node.children:
        collect_nodes(child)


collect_nodes(tree)
node_path = os.path.join(output_dir, "internal_node_table.tsv")
with open(node_path, "w", encoding="utf-8") as f:
    f.write("node_id\tsupport_label\tSH_aLRT\tUFBoot\tbranch_length\tn_descendant_tips\tclade_tips\n")
    for row in node_rows:
        f.write("%d\t%s\t%s\t%s\t%.6f\t%d\t%s\n" % row)

outputs = {
    "rooted_tree": nwk_path,
    "tip_table": tip_path,
    "internal_node_table": node_path,
}
with open(os.path.join(output_dir, "outputs.json"), "w", encoding="utf-8") as f:
    json.dump(outputs, f, indent=2, ensure_ascii=False)

print("完成：%d 个末端，%d 个内部节点" % (n_tips, len(node_rows)))
