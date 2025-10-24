#new 


dataset <- get_dataset(patient2)
dataset_patient2 <- dataset[[1]]
id_chosen_patient2 <- dataset[[2]]

CpG_list_patient2 <- rownames(dataset_patient2)

ANOVA_patient2 <-  do_ANOVA(dataset_patient2, id_chosen_patient2, patient2)

var_thres_patient2 <- seq(0.0,0.8,0.2)
var_thres_patient2 <- append(var_thres_patient2, c(0.005, 0.08), 1)
var_thres_patient2 <- append(var_thres_patient2, c(0.9, 0.95), 8)


patient2_filter_list <- filter_dataset(var_thres_patient2, CpG_list_patient2, ANOVA_patient2, patient2)

n_clus_patient2 <- length(levels(patient2$EPIClone))

df_list_patient2 <- get_df(patient2_filter_list, n_clus_patient2)


value_patient2 <- get_value(df_list_patient2)
n_sites_patient2 <- get_nsites(patient2_filter_list)

df_threshold_patient2 <- data.frame(
  #equivalent to all sites
  value = value_patient2,
  threshold = factor(rep(var_thres_patient2, each = n_clus_patient2)),          
  n_sites = factor(rep(n_sites_patient2, each = n_clus_patient2))
)




#OLD----
dataset_patient2 <- get_dataset(patient2)
CpG_list_patient2 <- rownames(dataset_patient2)

ANOVA_patient2 <-  do_ANOVA(dataset_patient2, patient2)

#for patient 2 
var_thres_patient2 <- seq(0.0,0.8,0.2)
var_thres_patient2 <- append(var_thres_patient2, c(0.005, 0.08), 1)
var_thres_patient2 <- append(var_thres_patient2, c(0.9, 0.95), 8)


patient2_filter_list <- filter_dataset(var_thres_patient2, CpG_list_patient2, ANOVA_patient2, patient2)

n_clus_patient2 <- length(levels(patient2$EPIClone))

df_list_patient2 <- get_df(patient2_filter_list, n_clus_patient2)

value_patient2 <- get_value(df_list_patient2)
n_sites_patient2 <- get_nsites(patient2_filter_list)
  
df_threshold_patient2 <- data.frame(
  #equivalent to all sites
  value = value_patient2,
  threshold = factor(rep(var_thres_patient2, each = n_clus_patient2)),          
  n_sites = factor(rep(n_sites_patient2, each = n_clus_patient2))
)
