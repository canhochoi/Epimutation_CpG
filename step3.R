library(mclust) #for Mclust
script_path = '/rtsess01/compute/juno/soldatov/luan/Epimutation_CpG/Figure1.R'
source(script_path, echo = FALSE)


#find LARRY barcode clone > 30 cells---- 
idx <- which(larry$use == "LARRY barcode" )
id <- which(table(larry$LARRY[idx]) > 30)
names_of_clones <- names(id)
id_chosen <- larry$LARRY %in% names_of_clones

dataset <- larry@assays$DNAm@data[,id_chosen]


cloneid_factor <- factor(larry$LARRY[id_chosen], levels = names_of_clones)


#check CpG site correlation----

data_static <- dataset[rownames(dataset) %in% CpG_static$CpG,]
data_dynamic <- dataset[!rownames(dataset) %in% CpG_static$CpG,]

correlation_static <- cor(t(as.matrix((data_static))))
correlation_dynamic <- cor(t(as.matrix((data_dynamic))))
correlation_all <- cor(t(as.matrix((dataset))))

data_static_clone <- larry@assays$DNAm@data[rownames(dataset) %in% CpG_static$CpG , larry$LARRY %in% names_of_clones[1]]
correlation_static_clone <- cor(t(as.matrix((data_static_clone))))

high_correlations <- which(correlation_matrix > 0.5 & upper.tri(correlation_matrix), arr.ind = TRUE)

# Extract row and column indices of high correlations
row_indices <- high_correlations[, 1]
col_indices <- high_correlations[, 2]

#check meth vs unmeth ratio----



# Define the function to create and save scatter plots with titles at a specified location
save_scatter_plot <- function(met_tab, x_var, y_var, title, directory, filename, ncluster, slope, intercept) {
  # Ensure the directory exists
  if (!dir.exists(directory)) {
    dir.create(directory, recursive = TRUE)
  }
  
  # Create the scatter plot using ggplot2

  
  if (ncluster == 2){
    p <- ggplot(met_tab, aes_string(x = x_var, y = y_var)) +
      geom_point() +
      ggtitle(title) +
      theme_minimal() 
    p <- p + geom_abline(intercept = 0, slope = slope[1]) + 
      geom_abline(intercept = 0, slope = slope[2])
  } else {
    p <- ggplot(met_tab, aes_string(x = x_var, y = y_var)) +
      geom_point() +
      ggtitle(title) +
      theme_minimal() 
    p <- p + geom_abline(intercept = 0, slope = slope)

  }
  # Full path for the file
  full_path <- file.path(directory, filename)
  
  # Save the plot to a PDF file at the specified location
  ggsave(filename = full_path, plot = p, device = "pdf", width = 7, height = 5)
  
  cat("Plot saved as:", full_path, "\n")
}


# get_slope_intercept <- function(met_tab){
#   ratio <- met_tab$unmeth/met_tab$meth
#   kmeans_2_clus <- kmeans(ratio, centers = 2)
#   kmeans_2_clus$tot.withinss
#   kmeans_1_clus <- kmeans(ratio, centers = 1)
#   kmeans_1_clus$tot.withinss
#   ncluster <- 1
#   if (kmeans_1_clus$tot.withinss > kmeans_2_clus$tot.withinss) {
#     clusters <- kmeans_2_clus$cluster
#     met_tab$cluster <- as.factor(clusters)
#     #do fitting
#     res_1 <- lm(unmeth ~ meth, met_tab[met_tab$cluster == 1,1:2])
#     res_2 <- lm(unmeth ~ meth, met_tab[!met_tab$cluster == 1,1:2])
#     slope1 <- coef(res_1)[2]  # Slope for first segment
#     intercept1 <- coef(res_1)[1]  # Intercept for first segment
#     slope2 <- coef(res_2)[2]  # Slope for second segment
#     intercept2 <- coef(res_2)[1]  # Intercept for second segment
#     ncluster <- 2
#     slope <- c(slope1, slope2)
#     intercept <- c(intercept1, intercept2)
#   } else {
#     met_tab$cluster <- as.factor(rep(1, nrow(met_tab)))
#     #do fitting
#     res <- lm(unmeth ~ meth, met_tab[,1:2])
#     slope <- coef(res)[2]  # Slope for first segment
#     intercept <- coef(res)[1]  # Intercept for first segment
#     
#   }
#   return(list(met_tab), slope, intercept)
# }


x_var <- "meth"
y_var <- "unmeth"
directory = './Figures/CpG_static/'
# filename = paste0(directory, title)
#cpg_static
#rownames(dataset)


fit_2_lines <- function(met_tab_nonzero_meth, clusters){
  met_tab_nonzero_meth$cluster <- as.factor(clusters)
  
  #do fitting
  res_1 <- lm(unmeth ~ 0 + meth, met_tab_nonzero_meth[met_tab_nonzero_meth$cluster == 1,1:2])
  res_2 <- lm(unmeth ~ 0 + meth, met_tab_nonzero_meth[!met_tab_nonzero_meth$cluster == 1,1:2])
  slope1 <- coef(res_1)[1]  # Slope for first segment
  #intercept1 <- coef(res_1)[1]  # Intercept for first segment
  intercept1 <- 0
  slope2 <- coef(res_2)[1]  # Slope for second segment
  #intercept2 <- coef(res_2)[1]  # Intercept for second segment
  intercept2 <- 0
  slope <- c(slope1, slope2)
  intercept <- c(intercept1, intercept2)
  
  sum_res1 <- summary(res_1)
  sum_res2 <- summary(res_2)
  sum_rsquare <- sum_res1$r.squared + sum_res2$r.squared
  return (list(slope = slope, intercept = intercept, sum_rsquare = sum_rsquare))
}


cluster_slope <- function(met_tab){
  # met_tab_sort_meth <- met_tab[met_tab$meth > median(met_tab$meth) & met_tab$unmeth < median(met_tab$unmeth),] 
  # #find meth_max_median
  # meth_x <- median(met_tab_sort_meth[,"meth"])
  # meth_y <- median(met_tab_sort_meth[,"unmeth"])
  # 
  # met_tab_sort_unmeth <- met_tab[met_tab$meth < median(met_tab$meth) & met_tab$unmeth > median(met_tab$unmeth),] 
  # unmeth_x <- median(met_tab_sort_unmeth[,"meth"])
  # unmeth_y <- median(met_tab_sort_unmeth[,"unmeth"])
  # 
  # met_tab_small <- met_tab[met_tab$meth <= median(met_tab$meth) & met_tab$unmeth <= median(met_tab$unmeth),]
  # 
  # min_x <- median(met_tab_small$meth)
  # min_y <- median(met_tab_small$unmeth)
  # 
  meth_x <- 600
  meth_y <- 1
  unmeth_x <- 1
  unmeth_y <- 600
    
  t_seq <- seq(0, 1, length.out = 100)
  x_seq <- unmeth_x + t_seq * (meth_x - unmeth_x)
  y_seq <- unmeth_y + t_seq * (meth_y - unmeth_y)
  
  slope_thres <- (y_seq - min_y)/(x_seq - min_x)
  #intercept_thres <- y_seq - slope_thres*x_seq
  intercept_thres <- rep(0, length(t_seq))
  
  rsquare_cls_list <- sapply(1:length(t_seq), function(i){
    
    slope_thres_val <- slope_thres[i]
    intercept_thres_val <- intercept_thres[i]
    y_predict <- met_tab$meth*slope_thres_val + intercept_thres_val
    
    id_cluster <- rep(1,nrow(met_tab))
    id_cluster[which(met_tab$unmeth < y_predict)] <- 2
    
    if (length(unique(id_cluster)) == 1){
      res_slope <- list(sum_rsquare = 0, slope = 0, intercept = 0)
    } else {
      res_slope <- fit_2_lines(met_tab, id_cluster)
    }
    
    return (list(rsq = res_slope$sum_rsquare, cls = id_cluster, slope = res_slope$slope, intercept = res_slope$intercept))
  })
  idx_pick <- which.max(rsquare_cls_list[1,])
  return (rsquare_cls_list[,idx_pick])
}


slope_data <- sapply(CpG_static$CpG, function(CpG_name){
  #which(rownames(dataset) == "AMPL388788")
  #CpG_name <- "AMPL355580"
  #CpG_name <- "AMPL365812"
  #CpG_name <- "AMPL355831"
  #CpG_name <- "AMPL371512"
  #CpG_name <- CpG_static$CpG[1]
  #CpG_name <- "AMPL365731"
  i <- which(rownames(dataset) == CpG_name)
  met <- dataset[i,]
  met_tab <- table(met,cloneid_factor)
  rownames(met_tab) <- c("UnMeth", "Meth")
  met_tab <- t(data.frame(unmeth = met_tab[1, ], meth = met_tab[2, ]))
  
  met_tab <- t(met_tab)
  met_tab <- data.frame(met_tab)
  
  filename <- paste0(CpG_name,".pdf")
  title <- CpG_name
  
  #do clustering 
  met_tab_nonzero_meth <- met_tab[met_tab$meth > 0, ]  
  
  ratio <- met_tab_nonzero_meth$unmeth/met_tab_nonzero_meth$meth
  
  # kmeans_2_clus$tot.withinss
  kmeans_1_clus <- kmeans(ratio, centers = 1)
  # kmeans_1_clus$tot.withinss
  
  #1 - do linear fitting one 1 line 
  res <- lm(unmeth ~ 0 + meth, met_tab)
  sum_res <- summary(res)
  
  #2 - use kmeans clustering of ratio
  kmeans_2_clus <- kmeans(ratio, centers = 2)
  clusters_kmeans_ratio <- kmeans_2_clus$cluster
  res_kmeans_ratio <- fit_2_lines(met_tab_nonzero_meth, clusters_kmeans_ratio)
  
  #3 - use Mclust package of ratio 
  fitoj <- Mclust(ratio, 2)
  clusters_mclust_ratio <- factor(fitoj$classification)
  res_mclust_ratio <- fit_2_lines(met_tab_nonzero_meth, clusters_mclust_ratio)
  
  #4 - use Mclust package on raw counts 
  fit <- Mclust(met_tab_nonzero_meth, 2)
  clusters_m_um <- factor(fit$classification)
  res_m_um <- fit_2_lines(met_tab_nonzero_meth, clusters_m_um)
  
  #5 - use slope to cluster
  res_slope <- cluster_slope(met_tab)
  
  r_square_list <- c(sum_res$r.squared, res_kmeans_ratio$sum_rsquare, res_mclust_ratio$sum_rsquare, res_m_um$sum_rsquare, res_slope$rsq)
  
  idx <- which.max(r_square_list)
  
  if (idx == 1){
    ncluster <- 1
  } else{
    ncluster <- 2
    if (idx == 2){
      clusters <- clusters_kmeans_ratio
      slope <- res_kmeans_ratio$slope
      intercept <- res_kmeans_ratio$intercept
    } else if (idx == 3){
      clusters <- clusters_mclust_ratio
      slope <- res_mclust_ratio$slope
      intercept <- res_mclust_ratio$intercept
    } else if (idx == 4) {
      clusters <- clusters_m_um
      slope <- res_m_um$slope
      intercept <- res_m_um$intercept
    } else {
      clusters <- res_slope$cls
      slope <- res_slope$slope
      intercept <- res_slope$intercept
    }
    #check if two slopes are nearly parallel (i.e. ~ 20 deg)
    if (abs(diff(atan(slope)*180/pi)) < 20) {
      
      ncluster <- 1
    }
    
    #check if slope different > 1
    if (abs(diff(slope)) > 1){
      
    }
    
  }
  
  
  
  # dbscan_result <- dbscan(data.frame(ratio), eps = 1, minPts = 5)
  # clusters <- dbscan_result$cluster
  # clusters[clusters ==0] <- 2
  # kNNdistplot(data.frame(ratio), k = 5)

  if (ncluster == 2 ){  
    #robust 
    # res_1 <- rlm(unmeth ~ meth, met_tab_nonzero_meth[met_tab_nonzero_meth$cluster == 1,1:2])
    # res_2 <- rlm(unmeth ~ meth, met_tab_nonzero_meth[!met_tab_nonzero_meth$cluster == 1,1:2])
    if (idx!= 5){
      met_tab_nonzero_meth$cluster <- as.factor(clusters)
      cluster_ID <- rep(NA, nrow(met_tab))
      id_1 <- which(rownames(met_tab) %in% rownames(met_tab_nonzero_meth)[met_tab_nonzero_meth$cluster == "1"])
      id_2 <- which(rownames(met_tab) %in% rownames(met_tab_nonzero_meth)[met_tab_nonzero_meth$cluster == "2"])
      
      
      cluster_ID[id_1] <- 1
      cluster_ID[id_2] <- 2
      met_tab$cluster <- as.factor(cluster_ID)
    } else {
      met_tab$cluster <- as.factor(clusters)
    }
    
  } else {
    #linear fit 
    met_tab$cluster <- as.factor(rep(1, nrow(met_tab)))
    slope <- coef(res)[1]  # Slope for first segment
    intercept <- 0  # Intercept for first segment
    
  }
  
  
  save_scatter_plot(met_tab, x_var, y_var, title, directory, filename, ncluster, slope, intercept)
  return (list(df = met_tab, slope = slope, intercept = intercept, n_clusters = ncluster))
})

slope_data <- t(slope_data)
slope_data <- as.data.frame(slope_data)




# 
# pca_result <- prcomp(met_tab, center = TRUE, scale. = TRUE)  # Scale for standardization
# pcs <- as.data.frame(pca_result$x)
# kmeans_model_2 <- kmeans(pcs, centers = 2)
# kmeans_model_1 <- kmeans(pcs, centers = 1)
# if (kmeans_model_1$tot.withinss > kmeans_model_2$tot.withinss) {
#   n_group <- 2
# } else {
#   n_group <- 1
# }
#   
# pcs$cluster <- as.factor(kmeans_model$cluster)
# 
# met_tab$cluster <- pcs$cluster
# 
# reg_result <- lm(unmeth ~ meth, data = met_tab)
# reg_result_upper <- lm(unmeth ~ meth, data = met_tab[met_tab$unmeth >= met_tab$meth,])
# reg_result_lower <- lm(unmeth ~ meth, data = met_tab[!met_tab$unmeth >= met_tab$meth,])
# 
# slope1 <- coef(reg_result_upper)[2]  # Slope for first segment
# intercept1 <- coef(reg_result_upper)[1]  # Intercept for first segment
# slope2 <- coef(reg_result_lower)[2]  # Slope for second segment
# intercept2 <- coef(reg_result_lower)[1]  # Intercept for second segment
# 
# res_sum <- summary(reg_result_lower)
# res_sum$r.squared
# 
# sum(reg_result$residuals^2)
# sum(reg_result_upper$residuals^2)
# sum(reg_result_lower$residuals^2)
# 
# 
# ratio <- met_tab$unmeth/met_tab$meth
# kmeans_2_clus <- kmeans(ratio, centers = 2)
# kmeans_2_clus$tot.withinss
# kmeans_1_clus <- kmeans(ratio, centers = 1)
# kmeans_1_clus$tot.withinss
# 
# if (kmeans_1_clus$tot.withinss > kmeans_2_clus$tot.withinss) {
#   clusters <- kmeans_2_clus$cluster
#   met_tab$cluster <- as.factor(clusters)
#   
# } else {
#   met_tab$cluster <- as.factor(rep(1, nrow(met_tab)))
#   
# }
# 
# 
# 
# clusters <- kmeans_result$cluster
# met_tab$cluster <- as.factor(clusters)
# hist(ratio,2)
# 
# library(segmented)
# fit <- lm(unmeth~ meth, met_tab)
# segfit <- segmented(fit)
# 
# library(mclust)
# 
# mod4 <- densityMclust(ratio)
# 
# mod1dr <- MclustDR(mod4)
# 
# fitoj <- Mclust(ratio, 2)
# fitoj$classification
# fit <- Mclust(met_tab_nonzero_meth[,1:2], 2)
# fit$classification
# 
# 
# 
# met_tab$cluster <- factor(fitoj$classification)
# 
# 
# fitoj <- Mclust(met_tab[,1:2], 2, model = "VVV")
# 
# 
# fit <- MclustDR(fitoj)
# 
# library(mixreg)
# x <- met_tab$meth
# y <- met_tab$unmeth
# data("aphids")
# x <- aphids$aphRel
# y <- aphids$plntsInf
# 
# TS <- list(list(beta=c(3.0, 0.1),sigsq=16,lambda=0.5),
#            list(beta=c(1.0, 0.1),sigsq=16,lambda=0.5))
# 
# fit <- mixreg(x,y,ncomp=2,theta.start=TS,data.name='aphids')
# 
# library(flexmix)
# res_slope <- cluster_slope(met_tab)
# 
# fit <- flexmix(unmeth ~ 0 + meth, data = met_tab, k = 2, cluster = factor(res_slope$cls), model = "binomial")
# 
# # parameters(fit)[1,1]
# 
# model <- glm(cluster ~ unmeth + meth, data = met_tab, family = binomial)
# 
# dist_mat <- dist(met_tab)
# hclust_avg <- hclust(dist_mat, method = 'median')
# cut_avg <- cutree(hclust_avg, k = 2)
# 
# met_tab$cluster <- cut_avg
# 
# library(segmented)
# 
# reg_result <- lm(unmeth ~ meth, data = met_tab)
# list(x = c(50))
# fit_sm <- segmented(reg_result, seg.Z = ~meth, psi = min(met_tab$meth)+2)
# summary(fit_sm)
# 
# slope1 <- coef(fit_sm)[2]  # Slope for first segment
# intercept1 <- coef(fit_sm)[1]  # Intercept for first segment
# slope2 <- coef(fit_sm)[4]  # Slope for second segment
# intercept2 <- coef(fit_sm)[3]  # Intercept for second segment
# 
# 
#   # met_tab$total <- apply(met_tab, 1, sum)
#   # met_tab$unmeth <- met_tab$unmeth/met_tab$total
#   # met_tab$meth <- met_tab$meth/met_tab$total
#   # 
#   # met_tab$unmeth <- met_tab$unmeth/met_tab$meth
#   # met_tab$meth <- met_tab$meth/met_tab$meth
# 
# ggplot(met_tab, aes(x = meth, y = unmeth)) + 
#   geom_point()
# 
# summary(reg_result)
# 
# shapiro.test(met_tab$unmeth)
# 
# predictions <- predict(reg_result)
# 
# met_tab$prediction <- predictions
# 
# # Plot data points
# plot(x, y, col = "blue", pch = 16, main = "Linear Regression")
# abline(model, col = "red")  # Add regression line to the plot
