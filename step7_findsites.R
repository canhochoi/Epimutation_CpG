
script_path_2 = '/rtsess01/compute/juno/soldatov/luan/Epimutation_CpG/step6_lm_models.R'
source(script_path_2, echo = FALSE)


library(ggdendro)


idx <- which(ANOVA_data_all$Clone >= 0.4)
CpG_pick <- rownames(ANOVA_data_all)[idx]

larry_pick <- for_prediction[rownames(for_prediction) %in% CpG_pick,]


panel_info <- read.table(file = 'panel_info_dropout_pwm.tsv', sep = '\t', header = TRUE)

panel_info_filtered <- panel_info[rownames(panel_info) %in% CpG_pick,]

table(ANOVA_data_all$Type[idx])
# idx_2 <- which(ANOVA_data_all$Clone >= 0.3)
# CpG_pick_2 <- rownames(ANOVA_data_all)[idx_2]
# 
# larry_pick_2 <- for_prediction[rownames(for_prediction) %in% CpG_pick_2,]

#to plot UMAP
do_UMAP <- function(object, npcs){
  
  usecpg <- rownames(object)
  object <- ScaleData(object, assay = "DNAm", features = usecpg, verbose = F)
  object <- RunPCA(object, assay = "DNAm", features = usecpg, reduction.name = "pca", reduction.key = "PC_", npcs = npcs, verbose = F)
  object <- RunUMAP(object, reduction = "pca", dims = 1:dim(object@reductions[["pca"]])[2], verbose = F)
  return (object)
}


# pca_pcs <- larry_pick@reductions[["pca"]]@cell.embeddings
# umap_xy <- larry_pick@reductions[["umap"]]@cell.embeddings
# 
# clusters <- hclust(dist(pca_pcs[,1:20]))
# clusters <- hclust(dist(umap_xy))
# 
# 
# 
# 
# larry_pick_2 <- do_UMAP(larry_pick_2, length(idx_2))
# 
# usecpg <- rownames(larry_pick)
# 
# larry_pick <- ScaleData(larry_pick, assay = "DNAm", features = usecpg, verbose = F)


larry_pick <- do_UMAP(larry_pick, length(idx))
data_norm <- t(larry_pick@assays[["DNAm"]]@scale.data)

pca_result <- prcomp(data_norm)
pca_x <- pca_result[["x"]]
#compare prcomp vs pca from do_UMAP
larry_pick@reductions[["pca"]]@cell.embeddings[1,1:5]
pca_x[1,1:5]


clusters <- hclust(dist(pca_x[, 1:15]))
plot(clusters)

dhc <- as.dendrogram(clusters)
data <- ggdendro::dendro_data(dhc, type = "rectangle")
p <- ggplot(segment(data)) + 
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend)) + 
  coord_flip() + 
  scale_y_reverse(expand = c(0.2, 0))

clusterCut <- cutree(clusters, 60)

clonename <- unique(larry_pick$LARRY)[1]
idx <- which(larry_pick$LARRY == clonename)
table(clusterCut[idx])

tab_res <- table(clusterCut, larry_pick$LARRY)

tab_res <- as.data.frame.matrix(tab_res)

cls_res <- sapply(unique(larry_pick$LARRY), function(clonename){
  idx <- which(colnames(tab_res) == clonename)
  n_cell <- length(which(larry_pick$LARRY == clonename))
  n_cell_cls <- sum(tab_res[,idx])
  match_pct <- max(tab_res[,idx])/n_cell
  id_max <- which.max(tab_res[,idx])
  return (list("n_cell" = n_cell, "n_cell_cls" = n_cell_cls, "match_pct" = match_pct, "id_max" = id_max))
})


cls_res <- t(cls_res)
cls_res <- as.data.frame(cls_res)
as.numeric(cls_res$n_cell)/as.numeric(cls_res$n_cell_cls)
cls_res$match_pct <- as.numeric(cls_res$match_pct)



ggplot(cls_res, aes(match_pct)) + 
  geom_histogram(bins = 10) + 
  xlim(0.2, 1) + 
  ylim(0, 15) + 
  labs(x = "Clone matching ratio", y = "Count", title = "Distribution of accurate matching percentage based on selected sites")




#do the same for all CpG static sites

umap_static <- larry_static@reductions[["umap"]]@cell.embeddings
clusters_static <- hclust(dist(umap_static))

dhc_static <- as.dendrogram(clusters_static)
data_static <- ggdendro::dendro_data(dhc_static, type = "rectangle")
p_static <- ggplot(segment(data_static)) + 
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend)) + 
  coord_flip() + 
  scale_y_reverse(expand = c(0.2, 0))









data_norm_static <- t(larry_static@assays[["DNAm"]]@scale.data)

pca_result_static <- prcomp(data_norm_static)
pca_x_static <- pca_result_static[["x"]]
clusters_static <- hclust(dist(pca_x_static[, 1:15]))
plot(clusters_static)
clusterCut_static <- cutree(clusters_static, 60)
tab_res_static <- table(clusterCut_static, larry_static$LARRY)

tab_res_static <- as.data.frame.matrix(tab_res_static)

cls_res_static <- sapply(unique(larry_static$LARRY), function(clonename){
  idx <- which(colnames(tab_res_static) == clonename)
  n_cell <- length(which(larry_static$LARRY == clonename))
  n_cell_cls <- sum(tab_res_static[,idx])
  match_pct <- max(tab_res_static[,idx])/n_cell
  id_max <- which.max(tab_res_static[,idx])
  
  return (list("n_cell" = n_cell, "n_cell_cls" = n_cell_cls, "match_pct" = match_pct, "id_max" = id_max))
})



cls_res_static <- t(cls_res_static)
cls_res_static <- as.data.frame(cls_res_static)
as.numeric(cls_res_static$n_cell)/as.numeric(cls_res_static$n_cell_cls)
cls_res_static$match_pct <- as.numeric(cls_res_static$match_pct)


ggplot(cls_res_static, aes(match_pct)) + 
  geom_histogram(bins = 10) + 
  xlim(0.2, 1) + 
  ylim(0, 15) + 
  labs(x = "Clone matching ratio", y = "Count", title = "Distribution of accurate matching percentage based on all static sites")

ggplot(ggplot(pca_x, aes(PC1, PC2, color = larry_pick$LARRY)) + 
         geom_point(alpha = 0.4, size = 3.5) + geom_point(col = clusterCut) + 
         scale_color_manual(values = c('black', 'red', 'green')), aes(Petal.Length, Petal.Width, color = iris$Species)) + 
  geom_point(alpha = 0.4, size = 3.5) + geom_point(col = clusterCut) + 
  scale_color_manual(values = c('black', 'red', 'green'))


pdf_path <- "./Figures/anova_clone_celltype.pdf"

ggplot(ANOVA_data_all, aes(x = Clone, y = Celltype)) +
  geom_point(aes(size = varpct_clone_celltype, shape = meanmeth_interval, color = Type)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Normalized Variance explained by Cell type only") +
  scale_color_manual(values=c("gray","black"))



ggplot(ANOVA_data_all, aes(x = Clone, y = Mean_meth)) +
  geom_point(aes(size = varpct_clone_celltype, shape = meanmeth_interval, color = Type)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Mean methylated perventage") +
  scale_color_manual(values=c("gray","black"))

grid.arrange(p1, p2, ncol = 2)