library(Seurat)
library(ggplot2)
library(ROCR)
library(fossil)
library(reshape2)
library(pheatmap)
library(GenomicRanges)
library(dplyr)

setwd("~/luan/Epimutation_CpG/human/Script/Analysis")
source("../Function/human_function.R")


#data from 'https://figshare.com/ndownloader/files/45418747'

#gives patient1 and patient2
load("../../Data/human.rda")

DefaultAssay(patient1) <- "DNAm"
DefaultAssay(patient2) <- "DNAm"

all(rownames(patient1[["DNAm"]]) == rownames(patient2[["DNAm"]]))

#run patient 1
source("./human_patient1.R")

#run patient 2
source("./human_patient2.R")


#OLD-but works for patient 1----
idx <- which(patient1$EPIClone %in% levels(patient1$EPIClone))

table(patient1$EPIClone[idx])

dataset <- patient1[["DNAm"]]@data[, idx]
names_of_clones <- names(table(patient1$EPIClone[idx]))
id_chosen <- which(patient1$EPIClone %in% names_of_clones)

#for patient 2
idx <- which(patient2$EPIClone %in% levels(patient2$EPIClone))

dataset <- patient2[["DNAm"]]@data[, idx]
names_of_clones <- names(table(patient2$EPIClone[idx]))
id_chosen <- which(patient2$EPIClone %in% names_of_clones)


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
#remove last one to avoid redundant
# ANOVA_data_all <- ANOVA_data_all[-6]





#for patient 1
var_thres_list <- seq(0.0,0.6,0.1)
var_thres_list <- append(var_thres_list, c(0.02, 0.08), 1)

#for patient 1
patient_filter_list <- sapply(var_thres_list, function(var_threshold){
  return (larry_filtering(ANOVA_human, patient1, CpG_human_list, var_threshold))
  
})

#for patient 2 
var_thres_list <- seq(0.0,0.8,0.2)
var_thres_list <- append(var_thres_list, c(0.005, 0.08), 1)
var_thres_list <- append(var_thres_list, c(0.9, 0.95), 8)
# var_thres_list <- append(var_thres_list, c(0.0125), 6)


patient_filter_list <- sapply(var_thres_list, function(var_threshold){
  return (larry_filtering(ANOVA_human, patient2, CpG_human_list, var_threshold))
  
})



#for patient 1
n_clus <- length(levels(patient1$EPIClone))

#for patient 2
n_clus <- length(levels(patient2$EPIClone))


#to get number of sites corresponding to subsetting larry
n_sites_list_human <- c(dim(patient_filter_list[[1]])[1], dim(patient_filter_list[[2]])[1], dim(patient_filter_list[[3]])[1], dim(patient_filter_list[[4]])[1], 
                  dim(patient_filter_list[[5]])[1], dim(patient_filter_list[[6]])[1], dim(patient_filter_list[[7]])[1],
                  dim(patient_filter_list[[8]])[1], dim(patient_filter_list[[9]])[1])



df_0.0_0 <- compare_Jaccard_human(patient_filter_list[[1]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.02_0 <- compare_Jaccard_human(patient_filter_list[[2]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.08_0 <- compare_Jaccard_human(patient_filter_list[[3]], patient_filter_list[[9]], "pca", "manhattan", n_clus)

df_0.1_0 <- compare_Jaccard_human(patient_filter_list[[4]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.2_0 <- compare_Jaccard_human(patient_filter_list[[5]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.3_0 <- compare_Jaccard_human(patient_filter_list[[6]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.4_0 <- compare_Jaccard_human(patient_filter_list[[7]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.5_0 <- compare_Jaccard_human(patient_filter_list[[8]], patient_filter_list[[9]], "pca", "manhattan", n_clus)
df_0.6_0 <- compare_Jaccard_human(patient_filter_list[[9]], patient_filter_list[[9]], "pca", "manhattan", n_clus)

df_threshold_human <- data.frame(
  #equivalent to all sites
  value = c(df_0.0_0$value[df_0.0_0$group == "Selected sites"], 
            df_0.02_0$value[df_0.02_0$group == "Selected sites"], 
            df_0.08_0$value[df_0.08_0$group == "Selected sites"], 
            
            #0.1 pc filter
            df_0.1_0$value[df_0.1_0$group == "Selected sites"], 
            df_0.2_0$value[df_0.2_0$group == "Selected sites"], 
            df_0.3_0$value[df_0.3_0$group == "Selected sites"],
            df_0.4_0$value[df_0.4_0$group == "Selected sites"],
            df_0.5_0$value[df_0.5_0$group == "Selected sites"],
            df_0.6_0$value[df_0.6_0$group == "All static sites"]),
            #df_pca_mann$value[df_pca_mann$group == "All static sites"],
            #All static sites because following the static sites codes, but in fact they are dynamics
            #df_pca_mann_dynamic$value[df_pca_mann_dynamic$group == "All static sites"]
  
  threshold = factor(rep(var_thres_list, each = n_clus)),          
  n_sites = factor(rep(n_sites_list_human, each = n_clus))
)
