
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

library(umap)

larry_pick <- do_UMAP(larry_pick, length(idx))
#transpose so that rows are cells, columns are CpG sites acting as features
data_norm <- t(larry_pick@assays[["DNAm"]]@scale.data)

pca_result <- prcomp(data_norm)
pca_x <- pca_result[["x"]]
umap_result <- umap(pca_x)

umap_data <- as.data.frame(umap_result$layout)
colnames(umap_data) <- c("UMAP1", "UMAP2")
umap_data$Clone <- larry_pick$LARRY

ggplot(umap_data, aes(x = UMAP1, y = UMAP2, color = Clone)) +
  geom_point(size = 2) +
  # geom_text(aes(label = Cell), hjust = 0.5, vjust = -0.5) +
  labs(title = "UMAP of selected sites",
       x = "UMAP1", 
       y = "UMAP2") +
  theme(legend.position="none")


#do hierachical clustering 
dist_mat <- dist(data_norm, method = "manhattan")


clusters <- hclust(dist_mat)

# clusters <- hclust(dist_mat, method = "complete")


plot(clusters)

dhc <- as.dendrogram(clusters)
data <- ggdendro::dendro_data(dhc, type = "rectangle")

label_data <- data$labels
label_data$LARRY <- larry_pick$LARRY

data$labels <- label_data


p <- ggplot(segment(data)) + 
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend)) + 
  coord_flip() + 
  scale_y_reverse(expand = c(0.2, 0)) +
  labs(fill = "LARRY")

clusterCut <- cutree(clusters, 60)
clusterCut <- as.data.frame(clusterCut)
table(clusterCut)
# idx <- which(clusterCut$clusterCut == 2)
# idx_true <- which(larry_pick$LARRY == larry_pick$LARRY[1])
# table(larry_pick$LARRY[idx])
# intersect(idx, idx_true)
# names(clusterCut) == colnames(larry_pick)

# clusterCut[1] == 1

#use Jaccard 
jaccard <- function(a, b) {
  intersection = length(intersect(a, b))
  union = length(a) + length(b) - intersection
  return (intersection/union)
}


cls_res <- sapply(unique(clusterCut$clusterCut), function(cluster_id){
  idx <- which(clusterCut$clusterCut == cluster_id)
  tab_cls <- table(larry_pick$LARRY[idx])
  #find the clone most cells are grouped into
  id_max <- which.max(tab_cls)
  
  #find actual number of cells in the assigned clone
  idx_true <- which(larry_pick$LARRY == names(tab_cls[id_max]))
  
  #calculate Jaccard similarity
  jc_idx <- jaccard(idx, idx_true)
  
  n_cell_cluster <- length(idx)
  n_cell_clone <- length(idx_true)
  
  return (list("n_cell_cls" = n_cell_cluster, "n_cell_clone" = n_cell_clone, "jc_idx" = jc_idx, "clone_assigned" = names(tab_cls[id_max])))
  
})



cls_res <- t(cls_res)
cls_res <- as.data.frame(cls_res)
cls_res$jc_idx <- as.numeric(cls_res$jc_idx)


ggplot(cls_res, aes(jc_idx)) + 
  geom_histogram(bins = 10) + 
  xlim(0.2, 1) + 
  ylim(0, 15) + 
  labs(x = "Jaccard index", y = "Count", title = "Distribution of accurate matching percentage based on selected sites")




#do the same for all CpG static sites


data_norm_static <- t(larry_static@assays[["DNAm"]]@scale.data)

pca_result_static <- prcomp(data_norm_static)
pca_x_static <- pca_result_static[["x"]]


umap_result_static <- umap(pca_x_static)

umap_data_static <- as.data.frame(umap_result_static$layout)
colnames(umap_data_static) <- c("UMAP1", "UMAP2")
umap_data_static$Clone <- larry_static$LARRY

ggplot(umap_data_static, aes(x = UMAP1, y = UMAP2, color = Clone)) +
  geom_point(size = 2) +
  geom_text(aes(label = Cell), hjust = 0.5, vjust = -0.5) +
  labs(title = "UMAP of PCA-transformed Data",
       x = "UMAP1", 
       y = "UMAP2") +
  theme(legend.position="none")


clusters_static <- hclust(dist(data_norm_static))
# clusters_static <- hclust(dist(data_norm_static), method = "average")
# clusters_static <- hclust(dist(data_norm_static), method = "ward.D")
plot(clusters_static)

clusterCut_static <- cutree(clusters_static, 60)
clusterCut_static <- as.data.frame(clusterCut_static)
table(clusterCut_static)

# tab_res_static <- table(clusterCut_static, larry_static$LARRY)
# tab_res_static <- as.data.frame.matrix(tab_res_static)

cls_res_static <- sapply(unique(clusterCut_static$clusterCut_static), function(cluster_id){
  idx <- which(clusterCut_static$clusterCut_static == cluster_id)
  tab_cls <- table(larry_static$LARRY[idx])
  #find the clone most cells are grouped into
  id_max <- which.max(tab_cls)
  
  #find actual number of cells in the assigned clone
  idx_true <- which(larry_static$LARRY == names(tab_cls[id_max]))
  
  #calculate Jaccard similarity
  jc_idx <- jaccard(idx, idx_true)
  
  n_cell_cluster <- length(idx)
  n_cell_clone <- length(idx_true)
  
  return (list("n_cell_cls" = n_cell_cluster, "n_cell_clone" = n_cell_clone, "jc_idx" = jc_idx, "clone_assigned" = names(tab_cls[id_max])))
  
})


cls_res_static <- t(cls_res_static)
cls_res_static <- as.data.frame(cls_res_static)
# as.numeric(cls_res_static$n_cell)/as.numeric(cls_res_static$n_cell_cls)
cls_res_static$jc_idx <- as.numeric(cls_res_static$jc_idx)


ggplot(cls_res_static, aes(jc_idx)) + 
  geom_histogram(bins = 10) + 
  xlim(0.2, 1) + 
  ylim(0, 15) + 
  labs(x = "Jaccard index", y = "Count", title = "Distribution of accurate matching percentage based on selected sites")



#combined both data to plot histogram
df <- data.frame(
  value = c(cls_res$jc_idx, cls_res_static$jc_idx),
  group = factor(rep(c("Selected sites", "All static sites"), each = 60))
)

median(cls_res$jc_idx)
median(cls_res_static$jc_idx)

t_test_result <- t.test(value ~ group, data = df)
print(t_test_result)
