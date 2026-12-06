# 富集结果
## 炎症通路相关分子（inflammatory response）
gene_up <- c('C3', 'Itih4', 'Hp', 'Ahsg', 'Orm1', 'Orm2', 'Elane')

## 凝血通路相关分子（Blood Coagulation）
gene_down <- c('Serpinc1', 'F10', 'Klkb1', 'Serpina1d', 'Serpina1a', 'Serpina1b', 'F13a1', 'F12', 'F13b', 'C8g', 'Tfpi')
library(pheatmap)

genes <- c(gene_up, gene_down)
dataH <- mt_su_pro[genes,]
cols <- colorRampPalette(c('#08306B','white','#C80813FF'))(100)

ph1 <- pheatmap(dataH, color = cols,  cluster_rows = F, cluster_cols = F, scale = 'row', border_color = NA)
