get_dataset <- function(seuratobject){
  idx <- which(seuratobject$EPIClone %in% levels(seuratobject$EPIClone))
  
  dataset <- seuratobject[["DNAm"]]@data[, idx]
  names_of_clones <- names(table(seuratobject$EPIClone[idx]))
  id_chosen <- which(seuratobject$EPIClone %in% names_of_clones)
  return (list(dataset = dataset, id_chosen = id_chosen))
}

#do ANOVA analysis
do_ANOVA <- function(dataset, id_chosen, patient1){
  
  CpG_human_list <- rownames(dataset)
  
  
  ANOVA_human <- sapply(CpG_human_list, function(CpG_name){
    #CpG_name <- CpG_human_list[1]
    i <- which(rownames(dataset) == CpG_name)
    
    
    met_df <- rbind(dataset[i,], patient1$EPIClone[id_chosen], patient1$CelltypeMeth[id_chosen])
    
    met_df <- t(met_df)
    met_df <- as.data.frame(met_df)
    colnames(met_df) <- c("Outcome", "Clone", "CellType")
    met_df$Clone <- as.factor(met_df$Clone)
    met_df$Outcome <- as.numeric(met_df$Outcome)
    met_df$CellType <- as.factor(met_df$CellType)
    
    meth_freq_df <- met_df %>%
      group_by(Clone) %>%
      summarize(meth_freq = mean(Outcome)) 
    
    
    meth_var_df <- met_df %>%
      group_by(Clone) %>%
      summarize(meth_var = var(Outcome)) 
    
    #mean(met_df$Outcome[met_df$Clone == met_df$Clone[1]])
    
    met_df <- met_df %>% left_join(meth_freq_df, by = "Clone")
    
    met_df <- met_df %>% left_join(meth_var_df, by = "Clone")
    
    mean_meth <- mean(met_df$Outcome)
    var_meth <- var(met_df$Outcome)
    
    #normalize by var of each clone
    #met_df$Outcome <- (met_df$Outcome-met_df$meth_freq)/sqrt(met_df$meth_var)
    #met_df$Outcome <- met_df$Outcome/sqrt(met_df$meth_var)
    
    #met_df <- subset(met_df, is.finite(met_df$Outcome) )                   
    
    #met_df$Outcome <- met_df$Outcome - met_df$meth_freq
    
    factor_map <- setNames(c(1:length(levels(factor(met_df$Clone)))), levels(factor(met_df$Clone)))
    met_df$clone_ID <- factor_map[met_df$Clone]
    met_df$clone_ID <- as.factor(met_df$clone_ID)
    
    #effect of clone or cell type only
    # res_Clone <- lm(Outcome ~ Clone + 0, data = met_df)
    # res_CellType <- lm(Outcome ~ CellType + 0, data = met_df)
    # res_Clone_CellType <- lm(Outcome ~ Clone + CellType + 0, data = met_df)
    # res_CellType_Clone <- lm(Outcome ~ CellType + Clone + 0, data = met_df)
    
    #investigate the effect of clone and cell type on top of background
    res_Clone <- lm(Outcome ~ Clone + 1, data = met_df)
    res_CellType <- lm(Outcome ~ CellType + 1, data = met_df)
    res_Clone_CellType <- lm(Outcome ~ Clone + CellType + 1, data = met_df)
    res_CellType_Clone <- lm(Outcome ~ CellType + Clone + 1, data = met_df)
    
    
    #res_background <- lm(Outcome ~ 1, data = met_df)
    
    #default type I
    anv_Clone <- anova(res_Clone)
    anv_CellType <- anova(res_CellType)
    anv_Clone_CellType <- anova(res_Clone_CellType)
    anv_CellType_Clone <- anova(res_CellType_Clone)
    #anv_background <- anova(res_background)
    
    #anv_Clone_CellType_II <- Anova(res_Clone_CellType, type = "II")
    
    #calculate variance explained percentage
    pct_sumsq_Clone <- anv_Clone$`Sum Sq`/sum(anv_Clone$`Sum Sq`)
    pct_sumsq_CellType <- anv_CellType$`Sum Sq`/sum(anv_CellType$`Sum Sq`)
    #contribution to variance explained
    #by Clone only, by Cell type after Clone, by Clone and Cell Type interaction 
    pct_sumsq_Clone_CellType <- anv_Clone_CellType$`Sum Sq`/sum(anv_Clone_CellType$`Sum Sq`)
    #contribution to variance explained
    #by Cell Type only, by Clone after Clone, by Clone and Cell Type interaction 
    pct_sumsq_CellType_Clone <- anv_CellType_Clone$`Sum Sq`/sum(anv_CellType_Clone$`Sum Sq`)
    
    
    
    
    return(c( pct_sumsq_Clone_CellType,  pct_sumsq_CellType_Clone,   mean_meth, var_meth))
  })
  
  
  ANOVA_human <- t(ANOVA_human)
  colnames(ANOVA_human) <- c("Clone", "Celltype_after_Clone", "res_Clone_then_Celltype", "Celltype", "Clone_after_Celltype", "res_Celltype_then_Clone", "Mean_meth", "Var_meth")
  ANOVA_human <- as.data.frame(ANOVA_human)
  return (ANOVA_human)
}


#filter CpG sites based on threshold
larry_filtering <- function(ANOVA_human, for_prediction, CpG_pick, var_threshold){
  idx <- which(ANOVA_human$Clone >= var_threshold)
  CpG_pick <- rownames(ANOVA_human)[idx]
  
  larry_pick <- for_prediction[rownames(for_prediction) %in% CpG_pick,]
  larry_pick <- ScaleData(larry_pick, assay = "DNAm", features = rownames(larry_pick), verbose = F)
  return (larry_pick)
  
}



#do subsetting to get suitable dataset

filter_dataset <- function(var_thres_list, CpG_human_list, ANOVA_human, patient2){
  patient_filter_list <- sapply(var_thres_list, function(var_threshold){
    return (larry_filtering(ANOVA_human, patient2, CpG_human_list, var_threshold))
    
  })
  return (patient_filter_list)
}

#calculate Jaccaard similarity
jaccard_similarity <- function(a, b) {
  intersection = length(intersect(a, b))
  union = length(a) + length(b) - intersection
  return (intersection/union)
}

#compare clusters 
cluster_compare_human <- function(clusterCut, larry_pick){
  cls_res <- sapply(unique(clusterCut$clusterCut), function(cluster_id){
    idx <- which(clusterCut$clusterCut == cluster_id)
    tab_cls <- table(larry_pick$EPIClone[idx])
    #find the clone most cells are grouped into
    id_max <- which.max(tab_cls)
    
    #find actual number of cells in the assigned clone
    idx_true <- which(larry_pick$EPIClone == names(tab_cls[id_max]))
    
    #calculate Jaccard similarity
    jc_idx <- jaccard_similarity(idx, idx_true)
    
    n_cell_cluster <- length(idx)
    n_cell_clone <- length(idx_true)
    
    return (list("n_cell_cls" = n_cell_cluster, "n_cell_clone" = n_cell_clone, "jc_idx" = jc_idx, "clone_assigned" = names(tab_cls[id_max])))
    
  })
  
  cls_res <- t(cls_res)
  cls_res <- as.data.frame(cls_res)
  cls_res$jc_idx <- as.numeric(cls_res$jc_idx)
  return (cls_res)
}

#get dendogram cluster 
get_cluster <- function(data, method, n_clus){
  dist_mat <- dist(data, method = method)
  
  clusters <- hclust(dist_mat)    
  clusterCut <- cutree(clusters, n_clus)
  
  clusterCut <- as.data.frame(clusterCut)
  # table(clusterCut)
  return (clusterCut)
}

compare_Jaccard_human <- function(larry_pick, larry_static, type, method, n_clus){
  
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
  
  cls_res <- cluster_compare_human(clusterCut, larry_pick)
  
  clusterCut_static <- get_cluster(t(data_static), method, n_clus)
  
  cls_res_static <- cluster_compare_human(clusterCut_static, larry_static)
  #combined both data to plot histogram
  df <- data.frame(
    value = c(cls_res$jc_idx, cls_res_static$jc_idx),
    group = factor(rep(c("Selected sites", "All static sites"), each = n_clus))
  )
  return (df)
}


#do Jaccard comparison

get_df <- function(patient_filter_list, n_clus){
  df_list <- sapply(1:length(patient_filter_list), function(i){
    return(compare_Jaccard_human(patient_filter_list[[i]], patient_filter_list[[length(patient_filter_list)]], "pca", "manhattan", n_clus))
  })
  return (df_list)
}




get_value <- function(patient2_filter_list){
  value <- c()
  
  for(i in 1:dim(patient2_filter_list)[2]){
    df <- patient2_filter_list[,i]
    if (i < length(patient2_filter_list)){
      value <- c(value, df$value[df$group == "Selected sites"])
      
    } else {
      value <- c(value, df$value[df$group == "All static sites"])
      
    }
    
  }
  return (value)
}

get_nsites <- function(patient_filter_list){
  n_sites <- c()
  for (i in 1 : length(patient_filter_list)){
    n_sites <- c(n_sites, dim(patient_filter_list[[i]])[1])
  }
  return (n_sites)
}
