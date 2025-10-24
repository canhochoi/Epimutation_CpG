library(flexmix)
source("F_calculate.R")

x_var <- "meth"
y_var <- "unmeth"
directory = './Figures/CpG_static_flexmix/'

clone_data <- sapply(CpG_static$CpG, function(CpG_name){
  #which(rownames(dataset) == "AMPL388788")
  #CpG_name <- "AMPL355580"
  #CpG_name <- "AMPL365812"
  #CpG_name <- "AMPL355831"
  #CpG_name <- "AMPL371512"
  #CpG_name <- "AMPL390626"
  #CpG_name <- "AMPL376820"
  #CpG_name <- "AMPL371231"
  #CpG_name <- "AMPL371591"
  #CpG_name <- CpG_static$CpG[1]

  i <- which(rownames(dataset) == CpG_name)
  met <- dataset[i,]
  met_tab <- table(met,cloneid_factor)
  rownames(met_tab) <- c("UnMeth", "Meth")
  met_tab <- t(data.frame(unmeth = met_tab[1, ], meth = met_tab[2, ]))
  
  met_tab <- t(met_tab)
  met_tab <- data.frame(met_tab)
  
  filename <- paste0(CpG_name,".pdf")
  title <- CpG_name
  
  # kmeans_2_clus$tot.withinss
  kmeans_1_clus <- kmeans(ratio, centers = 1)
  # kmeans_1_clus$tot.withinss
  
  # met_tab$unmeth <- met_tab$unmeth/max(met_tab$unmeth)
  # met_tab$meth <- met_tab$meth/max(met_tab$meth)
  # 
  #1 - do linear fitting one 1 line with no intercept
  single_model <- lm(unmeth ~ 0 + meth, met_tab)
  sum_res <- summary(single_model)
  
  #use flexmix package
  mixture_model <- flexmix(unmeth ~ 0 + meth, data = met_tab, k = 2)
  parameters <- parameters(mixture_model)
  met_tab$clusters <- clusters(mixture_model)
  
  #get p-value to compare 2 linears vs 1 linear 
  p_val <- F_calculate(mixture_model, single_model)
  intercept <- 0
  if (p_val < 0.05){
    #reject 1 line fitting
    ncluster <- 2
    slope <- parameters[1,]

  } else{
    ncluster <- 1
    slope <- single_model$coefficients
  }
  save_scatter_plot(met_tab, x_var, y_var, title, directory, filename, ncluster, slope, intercept)
  return (list(df = met_tab, slope = slope, intercept = intercept))
})

  # y_predict <- fitted(single_model)
  #(single_model$coefficients*met_tab$meth)/y_predict
  # sum((y_predict - mean(met_tab$unmeth))^2)/sum((met_tab$unmeth - mean(met_tab$unmeth))^2) 
  # 
  #1 - sum(single_model$residuals^2)/sum((met_tab$unmeth - mean(met_tab$unmeth))^2) 
  # 
  # sum_res$r.squared
  # 
  # 1 - sum((res_clusters)^2)/sum((met_tab$unmeth - mean(met_tab$unmeth))^2) 
  # 