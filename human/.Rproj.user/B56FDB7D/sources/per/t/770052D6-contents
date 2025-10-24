
dataset <- get_dataset(patient1)
dataset_patient1 <- dataset[[1]]
id_chosen_patient1 <- dataset[[2]]

CpG_list_patient1 <- rownames(dataset_patient1)

ANOVA_patient1 <-  do_ANOVA(dataset_patient1, id_chosen_patient1, patient1)

var_thres_patient1 <- seq(0.0,0.6,0.1)
var_thres_patient1 <- append(var_thres_patient1, c(0.02, 0.08), 1)


patient1_filter_list <- filter_dataset(var_thres_patient1, CpG_list_patient1, ANOVA_patient1, patient1)

n_clus_patient1 <- length(levels(patient1$EPIClone))

df_list_patient1 <- get_df(patient1_filter_list, n_clus_patient1)

value_patient1 <- get_value(df_list_patient1)
n_sites_patient1 <- get_nsites(patient1_filter_list)

df_threshold_patient1 <- data.frame(
  #equivalent to all sites
  value = value_patient1,
  threshold = factor(rep(var_thres_patient1, each = n_clus_patient1)),          
  n_sites = factor(rep(n_sites_patient1, each = n_clus_patient1))
)

