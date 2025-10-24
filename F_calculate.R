
F_calculate <- function(mixture_model, single_model){
  clusters <- as.factor(mixture_model@cluster)
  res_clusters <- rep(NA, length(clusters))
  
  # Residuals for single model
  residuals_single <- resid(single_model)
  
  # Sum of Squares for single model
  ssr_single <- sum(residuals_single^2)
  
  # Degrees of Freedom for single model
  df_single <- df.residual(single_model)
  
  # Fitted values for mixture model
  fitted_mixture <- fitted(mixture_model)
  
  # Residuals for mixture model
  
  residuals_mixture <- met_tab$unmeth - fitted_mixture
  
  cls1_idx <- which(clusters == 1)
  cls2_idx <- which(clusters == 2)
  res_clusters[cls1_idx] <- residuals_mixture[cls1_idx, 1]
  res_clusters[cls2_idx] <- residuals_mixture[cls2_idx, 2]
  
  all(is.na(res_clusters))
  
  # Sum of Squares for mixture model
  ssr_mixture <- sum(res_clusters^2)
  
  params_per_component <- 1  # intercept and slope for each component
  k <- 2  # number of components
  df_mixture <- sum(mixture_model@size) - k * params_per_component
  
  # Calculate F-statistic
  f_statistic <- ((ssr_single - ssr_mixture) / (df_single - df_mixture)) /
    (ssr_mixture / df_mixture)
  
  # Null hypothesis: linear model is enough 
  #small p value --> probability of occurrence is low if null hypothesis is true
  
  #https://online.stat.psu.edu/stat501/lesson/6/6.2
  p_value <- pf(f_statistic, df_single - df_mixture, df_mixture, lower.tail = FALSE)
  return (p_value)
  }