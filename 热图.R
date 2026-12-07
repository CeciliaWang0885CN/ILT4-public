
setwd('C:/Users/Cecilia/Desktop/R project/ILT4热图')

library(tidyverse)
library(readxl)
library(pheatmap)
library(RColorBrewer)

# ========== 1. 读取差异表 ==========
diff_res <- read_excel("diff.xlsx")

diff_res <- diff_res %>%
  rename(
    st_gene_id = st_gene_id,
    gene_symbol = gene_symbol,
    log2FC = `diffexp_log2fc_M0-vs-TAMs`,
    pvalue = `diffexp_deseq2_pvalue_M0-vs-TAMs`
  ) %>%
  mutate(
    log2FC = as.numeric(log2FC),
    pvalue = as.numeric(pvalue),
    gene_symbol = str_trim(gene_symbol)
  )

# 第一步：按p值取最显著前40
top40_byP <- diff_res %>%
  arrange(pvalue) %>%
  slice_head(n = 40)

cat("p最显著前40基因数量：", nrow(top40_byP), "\n")

# ========== 2. 表达矩阵 & Z-score ==========
expr_matrix_raw <- read_excel("expression.xlsx")
expr_matrix <- expr_matrix_raw %>%
  column_to_rownames("st_gene_id") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

keep_gene <- intersect(top40_byP$st_gene_id, rownames(expr_matrix))
if(length(keep_gene)==0) stop("st_gene_id和表达矩阵ID不匹配！")

expr_top <- expr_matrix[keep_gene, ]
top40_byP <- top40_byP %>% filter(st_gene_id %in% keep_gene)

expr_z <- t(scale(t(expr_top)))

# ✅ 按Z-score均值降序排序，取前30
mean_z <- rowMeans(expr_z)
top_filter <- top40_byP %>%
  mutate(meanZ = mean_z[st_gene_id]) %>%
  arrange(desc(meanZ)) %>%
  slice_head(n = 30)

cat("最终绘图基因数量：", nrow(top_filter), "\n")
write_csv(top_filter, "top30_from_top40_by_meanZ.csv")

# 同步重排矩阵，行名设为基因symbol
expr_z <- expr_z[top_filter$st_gene_id, ]
rownames(expr_z) <- top_filter$gene_symbol

# ========== 3. 行注释：仅log2FC ==========
row_anno <- top_filter %>% select(log2FC)

ann_colors <- list(
  log2FC = colorRamp2(c(min(top_filter$log2FC), 0, max(top_filter$log2FC)), c("blue","white","#CD1E29"))
)

heat_col <- colorRampPalette(c("blue","white","#CD1E29"))(100)

# ========== 4. pheatmap绘图 ==========
p <- pheatmap(
  mat = expr_z,
  color = heat_col,
  annotation_row = row_anno,
  annotation_colors = ann_colors,
  scale = "none",
  show_rownames = TRUE,
  show_colnames = TRUE,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  treeheight_col = 20,
  treeheight_row = 0,
  fontsize_row = 8,
  fontsize_col = 9,
  main = "Top 30 genes sorted by mean Z-score from top 40 most significant DEGs",
  cellwidth = 32,
  cellheight = 12
)

# 导出PDF
pdf("pheatmap_top30_by_meanZ-3.pdf", width = 11, height = 0.4 * nrow(top_filter) + 1.5)
print(p)
dev.off()

