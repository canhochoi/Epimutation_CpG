#run step3.R and find_potential_CpG.R (or step4_anova_CpG.R)

#sites with 2 slopes
data_2slopes <- subset(slope_data, n_clusters == 2)
id <- which(slope_data$n_clusters == 2)
ksum_data <- sapply(1 : nrow(data_2slopes), function(i){
  
    #sum of meth and unmeth rate constant assuming t = 1
    k_sum <- -log(abs(diff(1/(unlist(data_2slopes$slope[i])+1))))
  
  return (k_sum)
})

data_2slopes$ksum <- ksum_data

ANOVA_2slopes <- ANOVA_data[id,]

