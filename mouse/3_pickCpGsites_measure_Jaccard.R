

#choose which distance is best for hierarchical clustering
#use manhattan distance on pca distance is the best
#from step8_moresystematic.R and step8_part2.R

idx <- which(ANOVA_data_all$Clone >= 0.4)
CpG_pick <- rownames(ANOVA_data_all)[idx]

larry_pick <- for_prediction[rownames(for_prediction) %in% CpG_pick,]
larry_pick <- ScaleData(larry_pick, assay = "DNAm", features = rownames(larry_pick), verbose = F)

CpG_static <- CpGSelection[!CpGSelection$Type == "Dynamic",]
larry_static <- for_prediction[rownames(for_prediction) %in% CpGSelection[CpGSelection$Type == "Static","CpG"],]
larry_static <- ScaleData(larry_static, assay = "DNAm", features = rownames(larry_static), verbose = F)

CpG_dynamic <- CpGSelection[CpGSelection$Type == "Dynamic",]
larry_dynamic <- for_prediction[rownames(for_prediction) %in% CpGSelection[CpGSelection$Type == "Dynamic","CpG"],]
larry_dynamic <- ScaleData(larry_dynamic, assay = "DNAm", features = rownames(larry_dynamic), verbose = F)

# this UMAP and plots are added on 2025/11/28
# to plot UMAP 
do_UMAP <- function(object){
  
  usecpg <- rownames(object)
  object <- ScaleData(object, assay = "DNAm", features = usecpg, verbose = F)
  object <- RunPCA(object, assay = "DNAm", features = usecpg, reduction.name = "pca", reduction.key = "PC_", npcs = 100, verbose = F)
  object <- RunUMAP(object, reduction = "pca", dims = 1:50, verbose = F)
  return (object)
}

larry_dynamic <- do_UMAP(larry_dynamic)

larry_static <- do_UMAP(larry_static)

DimPlot(larry_static, group.by = "CellType",reduction="umap") + ggtitle("") + NoAxes() + NoLegend() + scale_color_manual(values = celltypeColors)

DimPlot(larry_static, group.by = "LARRY",reduction="umap", order=cloneorder, split.by = "use") + ggtitle("") + NoAxes() + NoLegend() + scale_color_manual(values = cloneColors.here)

DimPlot(larry_dynamic, group.by = "CellType",reduction="umap") + ggtitle("") + NoAxes() + NoLegend() + scale_color_manual(values = celltypeColors)

DimPlot(larry_dynamic, group.by = "LARRY",reduction="umap", order=cloneorder, split.by = "use") + ggtitle("") + NoAxes() + NoLegend() + scale_color_manual(values = cloneColors.here)


#obtain cluster using hierachical clustering 
get_cluster <- function(data, method, n_clus){
  dist_mat <- dist(data, method = method)
  
  clusters <- hclust(dist_mat)    
  clusterCut <- cutree(clusters, n_clus)
  
  clusterCut <- as.data.frame(clusterCut)
  # table(clusterCut)
  return (clusterCut)
}


#use Jaccard 
jaccard <- function(a, b) {
  intersection = length(intersect(a, b))
  union = length(a) + length(b) - intersection
  return (intersection/union)
}


#get cluster result by comparing with true clusters labels

cluster_compare <- function(clusterCut, larry_pick){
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
  return (cls_res)
}


compare_Jaccard <- function(larry_pick, larry_static, type, method, n_clus){
  
  if (type == "counts"){
    data <- larry_pick@assays[["DNAm"]]@counts
    data_static <- larry_static@assays[["DNAm"]]@counts
  } else if (type == "scale.data") {
    data <- larry_pick@assays[["DNAm"]]@scale.data
    data_static <- larry_static@assays[["DNAm"]]@scale.data
  } else if (type == "pca"){
    #use pca 
    pca_result <- prcomp(t(larry_pick@assays[["DNAm"]]@scale.data))
    data <- t(pca_result[["x"]])
    pca_result_static <- prcomp(t(larry_static@assays[["DNAm"]]@scale.data))
    data_static <- t(pca_result_static[["x"]])
    
  }
  
  clusterCut <- get_cluster(t(data), method, n_clus)
  
  cls_res <- cluster_compare(clusterCut, larry_pick)
  
  clusterCut_static <- get_cluster(t(data_static), method, n_clus)
  
  cls_res_static <- cluster_compare(clusterCut_static, larry_static)
  #combined both data to plot histogram
  df <- data.frame(
    value = c(cls_res$jc_idx, cls_res_static$jc_idx),
    group = factor(rep(c("Selected sites", "All static sites"), each = n_clus))
  )
  return (df)
}

#number of clones 
n_clus <- length(unique(larry_pick$LARRY))

df_counts_mann <- compare_Jaccard(larry_pick, larry_static, "counts", "manhattan", n_clus)
df_scaled_mann <- compare_Jaccard(larry_pick, larry_static, "scale.data", "manhattan", n_clus)
df_pca_mann <- compare_Jaccard(larry_pick, larry_static, "pca", "manhattan", n_clus)

df_pca_mann_dynamic <- compare_Jaccard(larry_pick, larry_dynamic, "pca", "manhattan", n_clus)
df_pca_euc_dynamic <- compare_Jaccard(larry_pick, larry_dynamic, "pca", "euclidean", n_clus)


t_test_result <- t.test(value ~ group, data = df_pca_mann)
t_test_result


df_counts_euc <- compare_Jaccard(larry_pick, larry_static, "counts", "euclidean", n_clus)
df_scaled_euc <- compare_Jaccard(larry_pick, larry_static, "scale.data", "euclidean", n_clus)
df_pca_euc <- compare_Jaccard(larry_pick, larry_static, "pca", "euclidean", n_clus)


df_compare <- data.frame(
  pca = df_pca_euc$value,
  scaled = df_scaled_euc$value,
  counts = df_counts_euc$value
)


df_compare_pca <- data.frame(
  manh = df_pca_mann$value,
  euc = df_pca_euc$value,
  dist = factor(rep(c("Manhattan", "Euclidean"), each = n_clus))
)

hist(abs(df_compare_pca$manh - df_compare_pca$euc))


df_compare_pca_2 <- data.frame(
  value = c(df_pca_mann$value, df_pca_euc$value),
  # group = factor(rep(c("Selected sites_Man", "All static sites_Man", "Selected sites_Euc", "All static sites_Euc"), each = 60)),
  # dist = factor(rep(c("Manhattan", "Euclidean"), each = 120)) 
  group = factor(rep(c("Selected sites_Man", "All static sites_Man", "Selected sites_Euc", "All static sites_Euc"), each = table(df_pca_mann$group)[1])),
  dist = factor(rep(c("Manhattan", "Euclidean"), each = length(df_pca_mann$value)))
)

t_test_result <- t.test(value ~ dist, data = df_compare_pca_2)
t_test_result

#plot umap and hierarchical clustering 
library(umap)

pca_result <- prcomp(t(larry_pick@assays[["DNAm"]]@scale.data))
pca_x <- pca_result[["x"]]
umap_result <- umap(pca_x)

umap_data <- as.data.frame(umap_result$layout)
#umap_data <- as.data.frame(umap_result)
colnames(umap_data) <- c("UMAP1", "UMAP2")
umap_data$Clone <- larry_pick$LARRY


pca_result_static <- prcomp(t(larry_static@assays[["DNAm"]]@scale.data))
pca_x_static <- pca_result_static[["x"]]

umap_result_static <- umap(pca_x_static)
umap_data_static <- as.data.frame(umap_result_static$layout)
# umap_data_static <- as.data.frame(umap_result_static)

colnames(umap_data_static) <- c("UMAP1", "UMAP2")
umap_data_static$Clone <- larry_static$LARRY


ggplot(umap_data, aes(x = UMAP1, y = UMAP2, color = Clone)) +
  geom_point(size = 2) +
  # geom_text(aes(label = Cell), hjust = 0.5, vjust = -0.5) +
  labs(title = "UMAP of selected sites",
       x = "UMAP1", 
       y = "UMAP2") +
  theme(legend.position="none")



dist_mat <- dist(pca_x, method = "manhattan")
dis_mat <- as.matrix(dist_mat)
dist_mat_static <- dist(pca_x_static, method = "manhattan")
dist_mat_static <- as.matrix(dist_mat_static)

dist_mat_euc <- dist(pca_x, method = "euclidean")
dis_mat_euc <- as.matrix(dist_mat_euc)
dist_mat_static_euc <- dist(pca_x_static, method = "euclidean")
dist_mat_static_euc <- as.matrix(dist_mat_static_euc)

library(uwot)
# need install.packages("uwot") to use distance matrix as input 
umap.dist <- umap(dist_mat)


umap.dist_data <- as.data.frame(umap.dist)
colnames(umap.dist_data) <- c("UMAP1", "UMAP2")
umap.dist_data$Clone <- larry_pick$LARRY

umap.dist_static <- umap(dist_mat_static)

umap.dist_data_static <- as.data.frame(umap.dist_static)
colnames(umap.dist_data_static) <- c("UMAP1", "UMAP2")
umap.dist_data_static$Clone <- larry_static$LARRY


umap.dist_euc <- umap(dist_mat_euc)


umap.dist_data_euc <- as.data.frame(umap.dist_euc)
colnames(umap.dist_data_euc) <- c("UMAP1", "UMAP2")
umap.dist_data_euc$Clone <- larry_pick$LARRY

umap.dist_static_euc <- umap(dist_mat_static_euc)

umap.dist_data_static_euc <- as.data.frame(umap.dist_static_euc)
colnames(umap.dist_data_static_euc) <- c("UMAP1", "UMAP2")
umap.dist_data_static_euc$Clone <- larry_static$LARRY


#hclustering
# clusters <- hclust(dist_mat)
# clusters_static <- hclust(dist_mat_static)




#use pca to plot hierarchical heatmap
pca_result <- prcomp(t(larry_pick@assays[["DNAm"]]@scale.data))
data <- t(pca_result[["x"]])
pca_result_static <- prcomp(t(larry_static@assays[["DNAm"]]@scale.data))
data_static <- t(pca_result_static[["x"]])

method <- "manhattan"
clusterCut <- get_cluster(t(data), method, n_clus)
clusterCut$clusterCut <- factor(clusterCut$clusterCut)
# clone_set <- data.frame(larry_pick$LARRY)
# clone_set <- factor(clone_set$larry_pick.LARRY)
clusterCut$clone <- larry_pick$LARRY
clusterCut$clone <- factor(clusterCut$clone)

all(rownames(clusterCut) == colnames(data))
rownames(clusterCut) <- colnames(data)

clusterCut_static <- get_cluster(t(data_static), method, n_clus)
clusterCut_static$clusterCut <- factor(clusterCut_static$clusterCut)
clusterCut_static$clone <- larry_static$LARRY
clusterCut_static$clone <- factor(clusterCut_static$clone)

