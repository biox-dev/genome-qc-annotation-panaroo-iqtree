# 通用热图可视化：读数值矩阵表（第一列行名），层次聚类热图，输出 PDF / PNG + 聚类顺序表
suppressPackageStartupMessages({
  library(jsonlite)
  library(grid)
  library(pheatmap)
})

params <- fromJSON("params.json", simplifyVector = TRUE)

out_dir <- params$output_dir
if (is.null(out_dir) || !nzchar(out_dir)) out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------- 1. 读参数 ----------------
mat_file <- params$matrix_file$path
if (is.null(mat_file) || !file.exists(mat_file)) stop("输入矩阵文件不存在: ", mat_file)

# 开关参数缺失时按 io_schema 的默认值处理（params 里不会自动补 initialValue）
sw <- function(v, default) if (is.null(v) || length(v) == 0 || is.na(v)) default else isTRUE(v)

cluster_rows   <- sw(params$cluster_rows, TRUE)
cluster_cols   <- sw(params$cluster_cols, TRUE)
cluster_method <- if (is.null(params$cluster_method) || !nzchar(params$cluster_method)) "average" else params$cluster_method
cluster_dist   <- if (is.null(params$cluster_distance) || !nzchar(params$cluster_distance)) "euclidean" else params$cluster_distance
scale_method   <- if (is.null(params$scale_method) || !nzchar(params$scale_method)) "none" else params$scale_method
palette_name   <- if (is.null(params$color_palette) || !nzchar(params$color_palette)) "blue_white_red" else params$color_palette
mask_mode      <- if (is.null(params$mask_diagonal) || !nzchar(params$mask_diagonal)) "auto" else params$mask_diagonal
show_values    <- sw(params$show_values, FALSE)
digits         <- if (is.null(params$value_digits) || is.na(params$value_digits)) 2L else as.integer(params$value_digits)
num_color_mode <- if (is.null(params$number_color) || !nzchar(params$number_color)) "auto" else params$number_color
vmin           <- if (is.null(params$value_min) || is.na(params$value_min)) 0 else as.numeric(params$value_min)
vmax           <- if (is.null(params$value_max) || is.na(params$value_max)) 0 else as.numeric(params$value_max)
k_rows         <- if (is.null(params$cluster_k_rows) || is.na(params$cluster_k_rows)) 1L else as.integer(params$cluster_k_rows)
k_cols         <- if (is.null(params$cluster_k_cols) || is.na(params$cluster_k_cols)) 1L else as.integer(params$cluster_k_cols)
shorten        <- sw(params$shorten_labels, TRUE)
max_label_len  <- if (is.null(params$max_label_length) || is.na(params$max_label_length)) 30L else as.integer(params$max_label_length)
cell_border    <- sw(params$cell_border, FALSE)
font_size      <- if (is.null(params$font_size) || is.na(params$font_size)) 9 else as.numeric(params$font_size)
show_row_labels <- sw(params$show_rownames, TRUE)
show_col_labels <- sw(params$show_colnames, TRUE)
plot_title     <- if (is.null(params$plot_title)) "" else params$plot_title
legend_title   <- if (is.null(params$legend_title)) "" else params$legend_title

# ---------------- 2. 读矩阵 ----------------
sep <- if (grepl("\\.csv$", mat_file, ignore.case = TRUE)) "," else "\t"
raw <- read.delim(
  mat_file, sep = sep, header = TRUE, check.names = FALSE,
  stringsAsFactors = FALSE, quote = "", comment.char = "",
  na.strings = c("NA", "NaN", "nan", "N/A", "")
)
if (ncol(raw) < 2) stop("矩阵至少需要 1 列行名 + 1 列数值: ", mat_file)

# 第 1 列为行名（读成字符），其余列全转数值
row_names <- as.character(raw[[1]])
row_names[is.na(row_names) | !nzchar(row_names)] <- paste0("row", which(is.na(row_names) | !nzchar(row_names)))

value_df <- raw[, -1, drop = FALSE]
mat <- matrix(NA_real_, nrow = nrow(value_df), ncol = ncol(value_df))
for (j in seq_len(ncol(value_df))) {
  x <- suppressWarnings(as.numeric(as.character(value_df[[j]])))
  if (all(is.na(x)) && any(!is.na(value_df[[j]]))) {
    stop("矩阵里有非数值内容: 第 ", j + 1, " 列（列名 ", names(value_df)[j], "）")
  }
  mat[, j] <- x
}

col_names <- names(value_df)
if (is.null(col_names) || any(!nzchar(col_names))) col_names <- paste0("col", seq_len(ncol(mat)))
dup_row <- sum(duplicated(row_names))
if (dup_row > 0) row_names <- make.unique(row_names)
rownames(mat) <- row_names
colnames(mat) <- col_names

n_row <- nrow(mat)
n_col <- ncol(mat)
cat("矩阵维度: ", n_row, " x ", n_col, "\n", sep = "")
if (all(is.na(mat))) stop("矩阵里没有任何数值")

# ---------------- 3. 对称性与对角遮蔽 ----------------
is_square <- n_row == n_col
symmetric <- FALSE
if (is_square) {
  sym_diff <- suppressWarnings(max(abs(mat - t(mat)), na.rm = TRUE))
  symmetric <- is.finite(sym_diff) && sym_diff < 1e-8
}
mask_diag <- switch(mask_mode, yes = TRUE, no = FALSE, auto = symmetric)
if (isTRUE(mask_diag) && !is_square) mask_diag <- FALSE

# ---------------- 4. 标准化 ----------------
mat_plot <- mat
if (scale_method == "row") mat_plot <- t(scale(t(mat_plot)))
if (scale_method == "column") mat_plot <- scale(mat_plot)

# 聚类专用矩阵：缺失值用行内均值临时填补，避免 dist() 返回 NA
mat_clust <- mat_plot
if (anyNA(mat_clust)) {
  for (i in seq_len(n_row)) {
    na_in_row <- is.na(mat_clust[i, ])
    if (any(na_in_row)) {
      fill_i <- mean(mat_clust[i, ], na.rm = TRUE)
      if (!is.finite(fill_i)) fill_i <- mean(mat_clust, na.rm = TRUE)
      mat_clust[i, na_in_row] <- fill_i
    }
  }
  if (anyNA(mat_clust)) mat_clust[is.na(mat_clust)] <- mean(mat_clust, na.rm = TRUE)
}

mat_disp <- mat_plot
if (isTRUE(mask_diag)) diag(mat_disp) <- NA

# ---------------- 5. 层次聚类 ----------------
dist_of <- function(x, method) {
  if (method == "correlation") {
    cm <- suppressWarnings(cor(t(x), use = "pairwise.complete.obs"))
    cm[is.na(cm)] <- 0
    stats::as.dist(1 - cm)
  } else {
    stats::dist(x, method = method)
  }
}

row_hc <- NULL
col_hc <- NULL
if (cluster_rows) row_hc <- hclust(dist_of(mat_clust, cluster_dist), method = cluster_method)
if (cluster_cols) col_hc <- hclust(dist_of(t(mat_clust), cluster_dist), method = cluster_method)

row_cluster <- NULL
col_cluster <- NULL
annotation_row <- NULL
annotation_col <- NULL
annotation_colors <- NULL
cluster_palette <- c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
                     "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC")
if (k_rows >= 2 && cluster_rows) {
  row_cluster <- cutree(row_hc, k = min(k_rows, n_row))
  annotation_row <- data.frame(Cluster = factor(row_cluster, levels = seq_len(max(row_cluster))),
                               row.names = rownames(mat))
  annotation_colors$Cluster <- setNames(cluster_palette[seq_len(max(row_cluster))],
                                        as.character(seq_len(max(row_cluster))))
}
if (k_cols >= 2 && cluster_cols) {
  col_cluster <- cutree(col_hc, k = min(k_cols, n_col))
  annotation_col <- data.frame(Cluster = factor(col_cluster, levels = seq_len(max(col_cluster))),
                               row.names = colnames(mat))
  annotation_colors$Cluster <- setNames(cluster_palette[seq_len(max(col_cluster))],
                                        as.character(seq_len(max(col_cluster))))
}

# ---------------- 6. 标签 ----------------
row_labels <- rownames(mat)
col_labels <- colnames(mat)
if (shorten) {
  row_labels <- sub("_genomic.*$", "", row_labels)
  col_labels <- sub("_genomic.*$", "", col_labels)
}
cut_label <- function(x, maxlen) {
  ifelse(nchar(x) > maxlen, paste0(substr(x, 1, maxlen - 2), ".."), x)
}
row_labels <- cut_label(row_labels, max_label_len)
col_labels <- cut_label(col_labels, max_label_len)

# ---------------- 7. 配色与色标 ----------------
palettes <- list(
  blue_white_red   = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7",
                       "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"),
  white_red        = c("#FFF5F0", "#FEE0D2", "#FCBBA1", "#FC9272", "#FB6A4A", "#DE2D26", "#A50F15"),
  spectral         = c("#3288BD", "#66C2A5", "#ABDDA4", "#E6F598", "#FFFFBF",
                       "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142"),
  blue_yellow_red  = c("#313695", "#4575B4", "#74ADD1", "#ABD9E9", "#E0F3F8",
                       "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"),
  viridis          = c("#440154", "#414487", "#2A788E", "#22A884", "#7AD151", "#FDE725"),
  magma            = c("#000004", "#1D1147", "#51127C", "#822681", "#B63679",
                       "#E65164", "#FB8861", "#FEC287", "#FCFDBF")
)
if (is.null(palettes[[palette_name]])) stop("未知配色: ", palette_name, "（可用: ", paste(names(palettes), collapse = ", "), "）")

zmin <- if (!is.na(vmin) && vmin != 0) vmin else min(mat_disp, na.rm = TRUE)
zmax <- if (!is.na(vmax) && vmax != 0) vmax else max(mat_disp, na.rm = TRUE)
if (!is.finite(zmin) || !is.finite(zmax) || zmax <= zmin) zmax <- zmin + 1
breaks <- seq(zmin, zmax, length.out = 101)
ramp <- colorRampPalette(palettes[[palette_name]])(100)

# 格子里的数字颜色：按实际着色的明暗自动决定深色 / 白色
if (show_values) {
  disp_vals <- as.vector(mat_disp)
  disp_vals <- disp_vals[!is.na(disp_vals)]
  idx <- floor((pmin(pmax(disp_vals, zmin), zmax) - zmin) / (zmax - zmin) * 99) + 1
  cell_rgb <- col2rgb(ramp[pmax(1, pmin(100, idx))])
  lum <- mean(0.2126 * cell_rgb[1, ] + 0.7152 * cell_rgb[2, ] + 0.0722 * cell_rgb[3, ])
  number_color <- switch(num_color_mode, dark = "#1A1A1A", light = "#FFFFFF",
                         if (lum < 120) "#FFFFFF" else "#1A1A1A")
} else {
  number_color <- "#1A1A1A"
}

# ---------------- 8. 版面尺寸 / 字号 ----------------
n_max <- max(n_row, n_col)
if (show_values) {
  fmt_mat <- matrix(formatC(mat_disp, format = "f", digits = digits), nrow = n_row, ncol = n_col)
  fmt_mat[is.na(mat_disp)] <- ""
  max_chars <- max(nchar(fmt_mat))
  cell_in <- min(0.55, max(0.28, 0.06 * max_chars))
  fontsize_number <- max(4, min(11, floor(105 * cell_in / max_chars)))
} else {
  fmt_mat <- FALSE
  fontsize_number <- 0
  cell_in <- if (n_max <= 15) 0.36 else if (n_max <= 30) 0.26 else if (n_max <= 60) 0.15 else min(0.15, 9 / n_max)
}

fontsize_row <- font_size
fontsize_col <- font_size
if (n_row > 60) fontsize_row <- max(3, font_size * 60 / n_row)
if (n_col > 60) fontsize_col <- max(3, font_size * 60 / n_col)

max_row_chars <- if (show_row_labels) max(nchar(row_labels)) else 0
max_col_chars <- if (show_col_labels) max(nchar(col_labels)) else 0

# 列名旋转角度：auto 按列名长度自动选 0 / 45，其余按用户指定（0 = 水平不旋转）
col_angle_par <- if (is.null(params$col_angle) || !nzchar(as.character(params$col_angle))) "auto" else as.character(params$col_angle)
if (col_angle_par == "auto") {
  angle_col <- if (n_col <= 8 || max_col_chars <= 8) 0 else 45
} else {
  angle_col <- as.integer(col_angle_par)
  if (is.na(angle_col)) stop("col_angle 只能是 auto 或 0 / 45 / 90 / 270 / 315: ", col_angle_par)
}

# 列名水平不旋转时，若标签宽度超过单列宽度会自动缩小列名字号，避免相互重叠
if (angle_col == 0 && show_col_labels && max_col_chars > 0) {
  fit_size <- cell_in * 72 / (0.58 * max_col_chars)
  if (fit_size < fontsize_col) fontsize_col <- max(3, fit_size)
}

row_lab_in <- if (show_row_labels) max_row_chars * 0.55 * fontsize_row / 72 + 0.25 else 0.15
col_lab_in <- if (show_col_labels) {
  if (angle_col == 0) {
    fontsize_col / 72 * 1.5
  } else if (angle_col %in% c(90, 270)) {
    max_col_chars * 0.55 * fontsize_col / 72 * 1.1 + 0.15
  } else {
    max_col_chars * 0.55 * fontsize_col / 72 * 0.75 + 0.15
  }
} else 0.15
tree_in <- if (cluster_rows) 0.75 else 0

main_text <- plot_title
if (nzchar(legend_title)) main_text <- if (nzchar(main_text)) paste0(main_text, "  |  ", legend_title) else legend_title

fig_w <- cell_in * n_col + row_lab_in + tree_in + 1.7
fig_h <- cell_in * n_row + col_lab_in + 1.0 + if (nzchar(main_text)) 0.4 else 0.15
fig_w <- min(30, max(4, fig_w))
fig_h <- min(30, max(4, fig_h))

# 聚类色条之间的分隔缝（按聚类后的顺序）
gaps_row <- NULL
gaps_col <- NULL
if (!is.null(row_cluster)) gaps_row <- which(diff(row_cluster[row_hc$order]) != 0)
if (!is.null(col_cluster)) gaps_col <- which(diff(col_cluster[col_hc$order]) != 0)

# ---------------- 9. 画图 ----------------
ph <- pheatmap(
  mat_disp,
  color = ramp,
  breaks = breaks,
  border_color = if (cell_border) "grey40" else NA,
  scale = "none",
  cluster_rows = if (cluster_rows) row_hc else FALSE,
  cluster_cols = if (cluster_cols) col_hc else FALSE,
  treeheight_row = 45,
  treeheight_col = 45,
  gaps_row = gaps_row,
  gaps_col = gaps_col,
  legend = TRUE,
  annotation_row = annotation_row,
  annotation_col = annotation_col,
  annotation_colors = if (is.null(annotation_colors)) NA else annotation_colors,
  annotation_names_row = FALSE,
  annotation_names_col = FALSE,
  drop_levels = FALSE,
  show_rownames = show_row_labels,
  show_colnames = show_col_labels,
  labels_row = row_labels,
  labels_col = col_labels,
  main = if (nzchar(main_text)) main_text else " ",
  fontsize = font_size,
  fontsize_row = fontsize_row,
  fontsize_col = fontsize_col,
  angle_col = angle_col,
  display_numbers = fmt_mat,
  number_color = number_color,
  fontsize_number = fontsize_number,
  na_col = "white",
  silent = TRUE
)

pdf_path <- file.path(out_dir, "heatmap.pdf")
png_path <- file.path(out_dir, "heatmap.png")

pdf(pdf_path, width = fig_w, height = fig_h, onefile = FALSE, useDingbats = FALSE)
grid.newpage()
grid.draw(ph$gtable)
invisible(dev.off())

if (capabilities("cairo")) {
  png(png_path, width = fig_w, height = fig_h, units = "in", res = 300, type = "cairo", bg = "white")
} else {
  png(png_path, width = fig_w, height = fig_h, units = "in", res = 300, bg = "white")
}
grid.newpage()
grid.draw(ph$gtable)
invisible(dev.off())

# ---------------- 10. 聚类顺序表 + 汇总 ----------------
row_order <- if (!is.null(row_hc)) row_hc$order else seq_len(n_row)
col_order <- if (!is.null(col_hc)) col_hc$order else seq_len(n_col)

row_cl_ord <- if (is.null(row_cluster)) rep(NA_integer_, length(row_order)) else as.integer(row_cluster[row_order])
col_cl_ord <- if (is.null(col_cluster)) rep(NA_integer_, length(col_order)) else as.integer(col_cluster[col_order])

order_df <- rbind(
  data.frame(dimension = "row", plot_position = seq_along(row_order), original_index = row_order,
             label = rownames(mat)[row_order], display_label = row_labels[row_order],
             cluster = row_cl_ord, stringsAsFactors = FALSE),
  data.frame(dimension = "col", plot_position = seq_along(col_order), original_index = col_order,
             label = colnames(mat)[col_order], display_label = col_labels[col_order],
             cluster = col_cl_ord, stringsAsFactors = FALSE)
)
order_path <- file.path(out_dir, "heatmap_order.tsv")
write.table(order_df, order_path, sep = "\t", quote = FALSE, row.names = FALSE)

summary_lines <- c(
  paste0("matrix_file: ", mat_file),
  paste0("matrix_dim: ", n_row, " rows x ", n_col, " cols"),
  paste0("value_range_plotted: ", signif(min(mat_disp, na.rm = TRUE), 6), " ~ ", signif(max(mat_disp, na.rm = TRUE), 6)),
  paste0("value_range_raw: ", signif(min(mat, na.rm = TRUE), 6), " ~ ", signif(max(mat, na.rm = TRUE), 6)),
  paste0("missing_values: ", sum(is.na(mat))),
  paste0("row_names_duplicated: ", dup_row),
  paste0("is_square: ", is_square, " | symmetric: ", symmetric),
  paste0("diagonal_masked: ", mask_diag, " (mask_diagonal=", mask_mode, ")"),
  paste0("scale_method: ", scale_method),
  paste0("cluster_rows: ", cluster_rows, " | cluster_cols: ", cluster_cols),
  paste0("cluster_method: ", cluster_method, " | cluster_distance: ", cluster_dist),
  paste0("cluster_k_rows: ", k_rows, " | cluster_k_cols: ", k_cols),
  paste0("color_palette: ", palette_name, " | color_breaks: ", zmin, " ~ ", zmax),
  paste0("show_values: ", show_values, " | value_digits: ", digits, " | number_color: ", number_color),
  paste0("mask_diagonal: ", mask_mode),
  paste0("shorten_labels: ", shorten, " | max_label_length: ", max_label_len),
  paste0("figure_size_inch: ", round(fig_w, 2), " x ", round(fig_h, 2)),
  paste0("fontsize: ", font_size, " | fontsize_row: ", round(fontsize_row, 2), " | fontsize_col: ", round(fontsize_col, 2)),
  paste0("col_angle: ", angle_col, " (col_angle_param=", col_angle_par, ")"),
  paste0("title: ", main_text),
  paste0("output_pdf: ", pdf_path),
  paste0("output_png: ", png_path),
  paste0("output_order_tsv: ", order_path)
)
summary_path <- file.path(out_dir, "summary.txt")
writeLines(summary_lines, summary_path)
cat(summary_lines, sep = "\n")

writeLines(
  toJSON(list(
    heatmap_pdf = pdf_path,
    heatmap_png = png_path,
    heatmap_order_tsv = order_path,
    summary_txt = summary_path
  ), auto_unbox = TRUE, pretty = TRUE),
  file.path(out_dir, "outputs.json")
)
