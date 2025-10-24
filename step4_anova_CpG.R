#do ANOVA for static sites and dynamic sites across all cells ----


ANOVA_data_static <- sapply(CpG_static$CpG, function(CpG_name){
  
  i <- which(rownames(dataset) == CpG_name)
  
  
  met_df <- rbind(dataset[i,], larry$LARRY[id_chosen])
  
  met_df <- t(met_df)
  met_df <- as.data.frame(met_df)
  colnames(met_df) <- c("Outcome", "Clone")
  met_df$Clone <- as.factor(met_df$Clone)
  met_df$Outcome <- as.numeric(met_df$Outcome)
  
  factor_map <- setNames(c(1:length(levels(factor(met_df$Clone)))), levels(factor(met_df$Clone)))
  met_df$clone_ID <- factor_map[met_df$Clone]
  met_df$clone_ID <- as.factor(met_df$clone_ID)
  # clone_variances <- tapply(met_df$Outcome, met_df$Clone, var)
  # clone_means <- tapply(met_df$Outcome, met_df$Clone, mean)
  
  # Standardize the data
  # met_df$Outcome_std <- rep(NA, nrow(met_df))
  #   
  # for (clone in clone_ID){
  #   id <- which(met_df$clone_ID == clone)
  #   met_df$Outcome_std[id] <- scale(met_df$Outcome[id])
  # }
  # 
  #obtain means and variance 
  clone_vals <- sapply(unique(larry$LARRY[id_chosen]), function(clone_name){
    mean_clone <- mean(as.numeric(met_df$Outcome[which(met_df$Clone == clone_name)]))
    var_clone <- var(as.numeric(met_df$Outcome[which(met_df$Clone == clone_name)]))
    size_clone <- length(which(met_df$Clone == clone_name))
    return (list(mean_clone, var_clone, size_clone))
  })
  
  clone_vals <- t(clone_vals)
  clone_vals <- data.frame(clone_vals)
  colnames(clone_vals) <- c("Mean", "Variance", "Size")
  clone_vals$Clone <- as.factor(rownames(clone_vals))
  clone_vals$Std <- sqrt(as.numeric(clone_vals$Variance))
  clone_vals$Mean <- as.numeric(clone_vals$Mean)
  clone_vals$Variance <- as.numeric(clone_vals$Variance)
  clone_vals$Size <- as.numeric(clone_vals$Size)
  
  
  id <- which(clone_vals$Mean > 0.5 & clone_vals$Variance < 0.2)
  id_minvar <- which.min(clone_vals$Variance[id])
  clone_chosen <- clone_vals$Clone[id[id_minvar]]
  clone_var <- clone_vals$Variance[id[id_minvar]]
  clone_mean <- clone_vals$Mean[id[id_minvar]]
  #IMPORTANT
  #use ANOVA same as logit
  #https://stats.stackexchange.com/questions/340129/anova-with-binary-dependent-variable
  
  
  #unbalanced samples without interaction --> use type II 
  #unbalanced sampels with interaction --> type III
  #https://psu-psychology.github.io/r-bootcamp-2018/talks/anova_categorical.html#simple-between-subjects-designs
  #https://mcfromnz.wordpress.com/2011/03/02/anova-type-iiiiii-ss-explained/
  #result_II <- car::Anova(lm(Outcome ~ clone_ID + 0, data = met_df), type = "II")
  
  #example of ANOVA
  #https://mgimond.github.io/Stats-in-R/ANOVA.html
  
  #mimic this
  #result_std <- aov(Outcome_std ~ clone_ID + 0, data = met_df)
  
  #https://stats.stackexchange.com/questions/340129/anova-with-binary-dependent-variable
  # result <- aov(Outcome ~ Clone + 0, data = met_df)
  result <- aov(Outcome ~ clone_ID + 0, data = met_df)
  
  result_sum <- summary(result)
  #the coefficients are the means for each clone
  #https://mgimond.github.io/Stats-in-R/ANOVA.html
  #plot residuals and QQ plot
  #plot(lm(Outcome ~ Clone + 0, data = met_df), 1:2)
  
  #Welch's F-test due to uneven variance 
  # F = NaN due to zero variance 
  # oneway.test(Outcome ~ Clone + 0, data = met_df)
  
  residuals <- residuals(result)
  met_df$residuals <- residuals
  F_val <- result_sum[[1]]$`F value`[1]
  P_val <- result_sum[[1]][["Pr(>F)"]][1]
  #pairwise test
  res_pair_t <- pairwise.t.test(met_df$Outcome, met_df$Clone, p.adjust.method = "bonferroni")
  res_pair_t[["p.value"]]
  
  #https://statdoe.com/one-way-anova-r-tutorial/
  res_Tukey <- TukeyHSD(result)
  #p-adjsut value for pair-wise comparison
  which(res_Tukey[["Clone"]][,4] < 0.05/16)
  return (list(Fval = F_val, Pval = P_val, clone = clone_chosen, var_clone = clone_var, mean_clone = clone_mean))
 # return (P_val)
  })

ANOVA_data_static <- as.data.frame(t(ANOVA_data_static))
#table(as.numeric(ANOVA_data$clone))




ANOVA_data_dynamic <- sapply(CpG_dynamic$CpG, function(CpG_name){
  #CpG_name <- "AMPL371170"
  i <- which(rownames(dataset) == CpG_name)
  
  
  met_df <- rbind(dataset[i,], larry$LARRY[id_chosen])
  
  met_df <- t(met_df)
  met_df <- as.data.frame(met_df)
  colnames(met_df) <- c("Outcome", "Clone")
  met_df$Clone <- as.factor(met_df$Clone)
  met_df$Outcome <- as.numeric(met_df$Outcome)
  
  factor_map <- setNames(c(1:length(levels(factor(met_df$Clone)))), levels(factor(met_df$Clone)))
  met_df$clone_ID <- factor_map[met_df$Clone]
  met_df$clone_ID <- as.factor(met_df$clone_ID)
  # clone_variances <- tapply(met_df$Outcome, met_df$Clone, var)
  # clone_means <- tapply(met_df$Outcome, met_df$Clone, mean)
  
  # Standardize the data
  met_df$Outcome_std <- rep(NA, nrow(met_df))
  
  for (clone in clone_ID){
    id <- which(met_df$clone_ID == clone)
    met_df$Outcome_std[id] <- scale(met_df$Outcome[id])
  }
  
  #obtain means and variance 
  clone_vals <- sapply(unique(larry$LARRY[id_chosen]), function(clone_name){
    mean_clone <- mean(as.numeric(met_df$Outcome[which(met_df$Clone == clone_name)]))
    var_clone <- var(as.numeric(met_df$Outcome[which(met_df$Clone == clone_name)]))
    size_clone <- length(which(met_df$Clone == clone_name))
    return (list(mean_clone, var_clone, size_clone))
  })
  
  clone_vals <- t(clone_vals)
  clone_vals <- data.frame(clone_vals)
  colnames(clone_vals) <- c("Mean", "Variance", "Size")
  clone_vals$Clone <- as.factor(rownames(clone_vals))
  clone_vals$Std <- sqrt(as.numeric(clone_vals$Variance))
  clone_vals$Mean <- as.numeric(clone_vals$Mean)
  clone_vals$Variance <- as.numeric(clone_vals$Variance)
  clone_vals$Size <- as.numeric(clone_vals$Size)
  
  
  id <- which(clone_vals$Mean > 0.5 & clone_vals$Variance < 0.3)
  id_minvar <- which.min(clone_vals$Variance[id])
  clone_chosen <- clone_vals$Clone[id[id_minvar]]
  clone_var <- clone_vals$Variance[id[id_minvar]]
  clone_mean <- clone_vals$Mean[id[id_minvar]]
  #IMPORTANT
  #use ANOVA same as logit
  #https://stats.stackexchange.com/questions/340129/anova-with-binary-dependent-variable
  
  
  #unbalanced samples without interaction --> use type II 
  #unbalanced sampels with interaction --> type III
  #https://psu-psychology.github.io/r-bootcamp-2018/talks/anova_categorical.html#simple-between-subjects-designs
  #https://mcfromnz.wordpress.com/2011/03/02/anova-type-iiiiii-ss-explained/
  #result_II <- car::Anova(lm(Outcome ~ clone_ID + 0, data = met_df), type = "II")
  
  #example of ANOVA
  #https://mgimond.github.io/Stats-in-R/ANOVA.html
  
  #mimic this
  #result_std <- aov(Outcome_std ~ clone_ID + 0, data = met_df)
  
  #https://stats.stackexchange.com/questions/340129/anova-with-binary-dependent-variable
  # result <- aov(Outcome ~ Clone + 0, data = met_df)
  result <- aov(Outcome ~ clone_ID + 0, data = met_df)
  
  result_sum <- summary(result)
  #the coefficients are the means for each clone
  #https://mgimond.github.io/Stats-in-R/ANOVA.html
  #plot residuals and QQ plot
  #plot(lm(Outcome ~ Clone + 0, data = met_df), 1:2)
  
  #Welch's F-test due to uneven variance 
  # F = NaN due to zero variance 
  # oneway.test(Outcome ~ Clone + 0, data = met_df)
  
  residuals <- residuals(result)
  met_df$residuals <- residuals
  F_val <- result_sum[[1]]$`F value`[1]
  P_val <- result_sum[[1]][["Pr(>F)"]][1]
  #pairwise test
  res_pair_t <- pairwise.t.test(met_df$Outcome, met_df$Clone, p.adjust.method = "bonferroni")
  res_pair_t[["p.value"]]
  
  #https://statdoe.com/one-way-anova-r-tutorial/
  res_Tukey <- TukeyHSD(result)
  #p-adjsut value for pair-wise comparison
  which(res_Tukey[["Clone"]][,4] < 0.05/16)
  return (list(Fval = F_val, Pval = P_val, clone = clone_chosen, var_clone = clone_var, mean_clone = clone_mean))
  # return (P_val)
})

ANOVA_data_dynamic <- as.data.frame(t(ANOVA_data_dynamic))

ANOVA_data_dynamic <- ANOVA_data_dynamic[ANOVA_data_dynamic$Fval<= 2000,]


ANOVA_data_dynamic$Fval <- unlist(ANOVA_data_dynamic$Fval)
ANOVA_data_static$Fval <- unlist(ANOVA_data_static$Fval)

ANOVA_data_static$group <- "static"
ANOVA_data_dynamic$group <- "dynamic"


ANOVA_combined <- bind_rows(ANOVA_data_static, ANOVA_data_dynamic)




#do ANOVA for static sites and dynamics sites for stem cells only ----
table(larry$CellType)

#HSC - hematopoietic stem cells
#MPP - multipotent progenitors MPP1 (short-term or active HSC) 
# others are MPP 2, 3, 4
#GMP  granulocyte-macrophage progenitors 
#MKP megakaryocyte progenitors

#find HSC cells and LARRY barcode clone > 30 cells
idx <- which(larry$CellType == "HSC/MPP1" & larry$use == "LARRY barcode")

# idx <- which(larry$use == "LARRY barcode" )

id <- which(table(larry$LARRY[idx]) > 3)
names_of_clones <- names(id)
id_chosen <- larry$LARRY %in% names_of_clones

dataset_HSC <- larry@assays$DNAm@data[,id_chosen]


cloneid_factor <- factor(larry$LARRY[id_chosen], levels = names_of_clones)



