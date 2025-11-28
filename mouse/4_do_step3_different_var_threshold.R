#refer to step8_part2.R as orginal
#continue from step 3
#to get subset of larry 
larry_filtering <- function(var_threshold){
  idx <- which(ANOVA_data_all$Clone >= var_threshold)
  CpG_pick <- rownames(ANOVA_data_all)[idx]
  
  larry_pick <- for_prediction[rownames(for_prediction) %in% CpG_pick,]
  larry_pick <- ScaleData(larry_pick, assay = "DNAm", features = rownames(larry_pick), verbose = F)
  return (larry_pick)
  
}



larry_pick_0p01 <- larry_filtering(0.01)
larry_pick_0p1 <- larry_filtering(0.1)

larry_pick_0p2 <- larry_filtering(0.2)
larry_pick_0p3 <- larry_filtering(0.3)
larry_pick_0p5 <- larry_filtering(0.5)
larry_pick_0p6 <- larry_filtering(0.6)


#to get number of sites corresponding to subsetting larry
n_sites_list <- c(dim(larry_pick_0p01)[1], dim(larry_pick_0p1)[1], dim(larry_pick_0p2)[1], dim(larry_pick_0p3)[1], 
                  dim(larry_pick)[1], dim(larry_pick_0p5)[1], dim(larry_pick_0p6)[1], dim(larry_static)[1], dim(larry_dynamic)[1])



df_pca_mann_0p01 <- compare_Jaccard(larry_pick_0p01, larry_static, "pca", "manhattan", n_clus)
df_pca_mann_0p1 <- compare_Jaccard(larry_pick_0p1, larry_static, "pca", "manhattan", n_clus)

df_pca_mann_0p2 <- compare_Jaccard(larry_pick_0p2, larry_static, "pca", "manhattan", n_clus)
df_pca_mann_0p3 <- compare_Jaccard(larry_pick_0p3, larry_static, "pca", "manhattan", n_clus)
df_pca_mann_0p5 <- compare_Jaccard(larry_pick_0p5, larry_static, "pca", "manhattan", n_clus)
df_pca_mann_0p6 <- compare_Jaccard(larry_pick_0p6, larry_static, "pca", "manhattan", n_clus)

df_threshold <- data.frame(
  value = c(df_pca_mann_0p01$value[df_pca_mann_0p01$group == "Selected sites"], 
            df_pca_mann_0p1$value[df_pca_mann_0p1$group == "Selected sites"], 
            df_pca_mann_0p2$value[df_pca_mann_0p2$group == "Selected sites"], 
            df_pca_mann_0p3$value[df_pca_mann_0p3$group == "Selected sites"],
            df_pca_mann$value[df_pca_mann$group == "Selected sites"],
            df_pca_mann_0p5$value[df_pca_mann_0p5$group == "Selected sites"],
            df_pca_mann_0p6$value[df_pca_mann_0p6$group == "Selected sites"],
            df_pca_mann$value[df_pca_mann$group == "All static sites"],
            #All static sites because following the static sites codes, but in fact they are dynamics
            df_pca_mann_dynamic$value[df_pca_mann_dynamic$group == "All static sites"]
  ),
  # threshold = factor(rep(c("0.01","0.1","0.2", "0.3", "0.4", "0.5", "0.6", "All static sites", "All dynamic sites"), each = 60)),          
  # n_sites = factor(rep(n_sites_list, each = 60))
  # Modify on 2025/11/28
  threshold = factor(rep(c("0.01","0.1","0.2", "0.3", "0.4", "0.5", "0.6", "All static sites", "All dynamic sites"), each = length(df_pca_mann_0p01$value[df_pca_mann_0p01$group == "Selected sites"]))),          
  n_sites = factor(rep(n_sites_list, each = length(df_pca_mann_0p01$value[df_pca_mann_0p01$group == "Selected sites"])))
)

# added on 2025-11-28
ggplot(df_threshold, aes(x = n_sites, y = value, fill = threshold)) + 
  geom_boxplot(alpha = 0.5) +
  # scale_fill_manual(values = c("blue", "red")) +
  labs(title = "Comparison of threshold-Manhattan",
       x = "Number of CpG sites",
       y = "Jaccard index",
       fill = "Variance threshold") +
  theme_minimal()

#do Euclidean 

df_pca_euc_0p01 <- compare_Jaccard(larry_pick_0p01, larry_static, "pca", "euclidean", n_clus)
df_pca_euc_0p1 <- compare_Jaccard(larry_pick_0p1, larry_static, "pca", "euclidean", n_clus)

df_pca_euc_0p2 <- compare_Jaccard(larry_pick_0p2, larry_static, "pca", "euclidean", n_clus)
df_pca_euc_0p3 <- compare_Jaccard(larry_pick_0p3, larry_static, "pca", "euclidean", n_clus)
df_pca_euc_0p5 <- compare_Jaccard(larry_pick_0p5, larry_static, "pca", "euclidean", n_clus)
df_pca_euc_0p6 <- compare_Jaccard(larry_pick_0p6, larry_static, "pca", "euclidean", n_clus)



df_threshold_euc <- data.frame(
  value = c(df_pca_euc_0p01$value[df_pca_euc_0p01$group == "Selected sites"], 
            df_pca_euc_0p1$value[df_pca_euc_0p1$group == "Selected sites"], 
            df_pca_euc_0p2$value[df_pca_euc_0p2$group == "Selected sites"], 
            df_pca_euc_0p3$value[df_pca_euc_0p3$group == "Selected sites"],
            df_pca_euc$value[df_pca_euc$group == "Selected sites"],
            df_pca_euc_0p5$value[df_pca_euc_0p5$group == "Selected sites"],
            df_pca_euc_0p6$value[df_pca_euc_0p6$group == "Selected sites"],
            df_pca_euc$value[df_pca_euc$group == "All static sites"],
            #All static sites because following the static sites codes, but in fact they are dynamics
            df_pca_euc_dynamic$value[df_pca_euc_dynamic$group == "All static sites"]
  ),
  # threshold = factor(rep(c("0.01","0.1","0.2", "0.3", "0.4", "0.5", "0.6", "All static sites", "All dynamic sites"), each = 60)),          
  # n_sites = factor(rep(n_sites_list, each = 60),
  # Modify on 2025/11/28
  threshold = factor(rep(c("0.01","0.1","0.2", "0.3", "0.4", "0.5", "0.6", "All static sites", "All dynamic sites"), each = length(df_pca_euc_0p01$value[df_pca_euc_0p01$group == "Selected sites"]))),          
  n_sites = factor(rep(n_sites_list, each = length(df_pca_euc_0p01$value[df_pca_euc_0p01$group == "Selected sites"])))
  )

# added on 2025-11-28
ggplot(df_threshold_euc, aes(x = n_sites, y = value, fill = threshold)) + 
  geom_boxplot(alpha = 0.5) +
  # scale_fill_manual(values = c("blue", "red")) +
  labs(title = "Comparison of threshold-Euclidean",
       x = "Number of CpG sites",
       y = "Jaccard index",
       fill = "Variance threshold") +
  theme_minimal()

#get list of CpG and their percentage of variation 
panel_info <- read.table(file = 'panel_info_dropout_pwm.tsv', sep = '\t', header = TRUE)

panel_info_filtered <- panel_info[rownames(panel_info) %in% CpG_chosen,]

df_Cpg_var <- data.frame(
  CpG = as.vector(CpG_chosen),
  var_pct = ANOVA_data_all$Clone[idx_chosen]
  
)

df_Cpg_var <- cbind(df_Cpg_var, panel_info_filtered[,1:4])

write.csv(df_Cpg_var, 'cpg_var_loc.csv')

df_Cpg_all_var <- data.frame(
  CpG = as.vector(rownames(ANOVA_data_all)),
  var_pct = ANOVA_data_all$Clone
)

panel_info_all <- panel_info[rownames(panel_info) %in% rownames(ANOVA_data_all),]

df_Cpg_all_var <- cbind(df_Cpg_all_var, panel_info_all[,1:4])
df_Cpg_all_var <- df_Cpg_all_var[order(-df_Cpg_all_var$var_pct), ]
write.csv(df_Cpg_all_var, 'cpg_all_var_loc.csv', row.names = FALSE)

