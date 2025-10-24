library(car)
library(dplyr)

#run this to get CpGSelection
script_path = '/rtsess01/compute/juno/soldatov/luan/Epimutation_CpG/Figure1.R'
source(script_path, echo = FALSE)

idx <- which(larry$use == "LARRY barcode" )
id <- which(table(larry$LARRY[idx]) > 30)
names_of_clones <- names(id)
id_chosen <- larry$LARRY %in% names_of_clones
dataset <- larry@assays$DNAm@data[,id_chosen]


ANOVA_data_all <- sapply(CpGSelection$CpG, function(CpG_name){
  
  i <- which(rownames(dataset) == CpG_name)
  
  
  met_df <- rbind(dataset[i,], larry$LARRY[id_chosen], larry$CellType[id_chosen])
  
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


ANOVA_data_all <- t(ANOVA_data_all)
colnames(ANOVA_data_all) <- c("Clone", "Celltype_after_Clone", "res_Clone_then_Celltype", "Celltype", "Clone_after_Celltype", "res_Celltype_then_Clone", "Mean_meth", "Var_meth")
ANOVA_data_all <- as.data.frame(ANOVA_data_all)

ANOVA_data_all$Type <- CpGSelection$Type

ggplot(ANOVA_data_all, aes(x = Clone, y = Celltype)) +
  geom_point(aes(color = Type)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Normalized Variance explained by Cell type only") +
  scale_color_manual(values=c("gray","black"))

ggplot(ANOVA_data_all, aes(x = Clone, y = Mean_meth)) +
  geom_point(aes(color = Type)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Mean methylated perventage") +
  scale_color_manual(values=c("gray","black"))


