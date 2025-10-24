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
  
  anv_Clone_CellType_II <- Anova(res_Clone_CellType, type = "II")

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
  #check clone and cell type distribution
  # clone_ID <- 3
  # title <- paste("Clone", clone_ID)
  # tab_res <- table(met_df$CellType[which(met_df$clone_ID == clone_ID)])
  # tab_res <- as.data.frame(tab_res)
  # colnames(tab_res) <- c("CellType", "Count")
  # tab_res$CellType <- as.factor(tab_res$CellType)
  # tab_res$Count <- as.numeric(tab_res$Count)
  # ggplot(tab_res, aes(x = CellType, y = Count)) + 
  #   geom_bar(stat='identity') + 
  #   ggtitle(title) 
  # 
  # #find cell type < 10 counts
  # celltype_fit <- tab_res$CellType[tab_res$Count < 10]
  # 
  # #subset met_df
  # met_df_subset <- subset(met_df, met_df$CellType %in% celltype_fit)
  # unique(met_df_subset$CellType)
  # 
  # 
  # 
  # res_Clone <- lm(Outcome ~ Clone + 0, data = met_df_subset)
  # res_CellType <- lm(Outcome ~ CellType + 0, data = met_df_subset)
  # res_Clone_CellType <- lm(Outcome ~ Clone + CellType + 0, data = met_df_subset)
  # res_CellType_Clone <- lm(Outcome ~ CellType + Clone + 0, data = met_df_subset)
  # res_CellType_Clone_interact <- lm(Outcome ~ CellType * Clone + 0, data = met_df)
  # 
  # summary(res_Clone)
  # summary(res_CellType)
  # summary(res_Clone_CellType)
  # 
  # 
  # #RSS - residual sum of squares
  # RSS_Clone <- sum(resid(res_Clone)^2)
  # RSS_CellType <- sum(resid(res_CellType)^2)
  # RSS_Clone_CellType <- sum(resid(res_Clone_CellType)^2)
  # 
  # anv_Clone <- Anova(res_Clone, type = "II")
  # anv_CellType <- Anova(res_CellType, type = "II")
  # anv_Clone_CellType <- Anova(res_Clone_CellType, type = "II")
  # anv_CellType_Clone <- Anova(res_CellType_Clone, type = "II")
  # 
  # anv_Clone <- Anova(res_Clone, type = "III")
  # anv_CellType <- Anova(res_CellType, type = "III")
  # anv_Clone_CellType <- Anova(res_Clone_CellType, type = "III")
  # anv_CellType_Clone <- Anova(res_CellType_Clone, type = "III")
  # anv_CellType_Clone_interact <- Anova(res_CellType_Clone_interact, type = "III")
  
  
  # pct_sumsq_Clone <- anv_Clone$`Sum Sq`/sum(anv_Clone$`Sum Sq`)
  # pct_sumsq_CellType <- anv_CellType$`Sum Sq`/sum(anv_CellType$`Sum Sq`)
  # pct_sumsq_Clone_CellType <- anv_Clone_CellType$`Sum Sq`/sum(anv_Clone_CellType$`Sum Sq`)
  # pct_sumsq_CellType_Clone <- anv_CellType_Clone$`Sum Sq`/sum(anv_CellType_Clone$`Sum Sq`)
  # 
  

ANOVA_data_all <- t(ANOVA_data_all)
colnames(ANOVA_data_all) <- c("Clone", "Celltype_after_Clone", "res_Clone_then_Celltype", "Celltype", "Clone_after_Celltype", "res_Celltype_then_Clone", "Mean_meth", "Var_meth")
ANOVA_data_all <- as.data.frame(ANOVA_data_all)
#remove last one to avoid redundant
# ANOVA_data_all <- ANOVA_data_all[-6]
ANOVA_data_all$Type <- CpGSelection$Type

#variance interval
breaks <- c(0, 0.25, 0.5, 0.75, 1)
#size corresponds to variance interval 
size_lab <- c(1,2,3,4)
#color corresponds to variance interval 
color_lab <- c("blue","red","magenta","green")
color_site_lab <- c("black", "gray")
break_site <- c("Static", "Dynamic")
#shape
shape_lab <- c(0,1,2,5)
#size is clone and cell type interaction
ANOVA_data_all$varpct_clone_celltype <- cut(ANOVA_data_all$res_Clone_then_Celltype, breaks = breaks, labels = size_lab, right = FALSE)
ANOVA_data_all$meanmeth_interval <- cut(ANOVA_data_all$Mean_meth, breaks = breaks, labels = color_lab, right = FALSE)
ANOVA_data_all$meanmeth_interval <- as.factor(ANOVA_data_all$Color)  

ANOVA_data_all$Color <- ANOVA_data_all$meanmeth_interval

ANOVA_data_all$meanmeth_interval <- cut(ANOVA_data_all$Mean_meth, breaks = breaks, labels = shape_lab, right = FALSE)


ANOVA_data_all <- ANOVA_data_all %>% mutate(CpG_color = ifelse(Type == "Static", "Black", "Gray"))

ANOVA_data_all$Size <- ANOVA_data_all$varpct_clone_celltype

# ANOVA_data_all$norm_clone <- ANOVA_data_all$Clone/ANOVA_data_all$Var_meth
# ANOVA_data_all$norm_celltype <- ANOVA_data_all$Celltype/ANOVA_data_all$Var_meth
# ANOVA_data_all$norm_clone_and_celltype <- ANOVA_data_all$Clone_and_Celltype/ANOVA_data_all$Var_meth

ANOVA_data_all_subset <- subset(ANOVA_data_all, ANOVA_data_all$norm_clone <= 10 & ANOVA_data_all$norm_celltype <= 10)

#plot percentage of variation explained by clone and cell type for all sites 
ggplot(ANOVA_data_all, aes(x = Clone, y = Celltype)) +
  geom_point(aes(size = varpct_clone_celltype, shape = meanmeth_interval, color = Type)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Normalized Variance explained by Cell type only") +
  scale_color_manual(values=c("gray","black"))



ggplot(ANOVA_data_all, aes(x = Clone, y = Celltype)) +
  geom_point() + 
  labs(title="Variance explaination by Clone or CellType only",
       x = "Clone", 
       y = "Cell type") 

ggplot(ANOVA_data_all, aes(x = Clone, y = Celltype)) +
  geom_point(aes(size = varpct_clone_celltype, color = meanmeth_interval)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Normalized Variance explained by Cell type only") +
  scale_color_manual(values=c("blue","red","magenta","green"))

ggplot(ANOVA_data_all, aes(x = Clone, y = Celltype)) +
  geom_point(aes(size = Size, color = Color)) + 
  labs(title="CpG variance test",
       x = "Normalized Variance explained by Clone only", 
       y = "Normalized Variance explained by Cell type only") +
  scale_color_manual(values=c("blue","red","magenta","green", "black"))
  

ANOVA_blue <- subset(ANOVA_data_all, Color == "blue")


#test if Clone and Cell type are correlated
contigency_tab <- table(larry$LARRY[id_chosen], larry$CellType[id_chosen])
chisq_test <- chisq.test(contigency_tab)
chisq_test$p.value 
sum((chisq_test$stdres)^2)

colSums(contigency_tab)
# sapply(rownames(contigency_tab), function(barcode){
#   prob_vec <- sapply(colnames(contigency_tab), function(celltype){
#     
#   })
# })


barcode <- rownames(contigency_tab)[1]
celltype <- colnames(contigency_tab)[2]


# idx <- which(larry$CellType == celltype & larry$LARRY == barcode)

idx <- which(larry$CellType == celltype & larry$LARRY %in% rownames(contigency_tab))
# 
table(larry$CellType[idx], larry$LARRY[idx])
# 
id_all <- which(larry$LARRY %in% rownames(contigency_tab))
all(table(larry$LARRY[id_all]) > 30)
table(larry$CellType[id_all])

id_barcode <- which(larry$LARRY == barcode)
all(table(larry$CellType[id_barcode]) > 30)

dataset_filtered <- larry@assays$DNAm@data[,idx]

#given a cell type
#do ANOVA if each site is statistically significantly different between clones


ANOVA_data_celltype <- sapply(CpGSelection$CpG, function(CpG_name){
  
  i <- which(rownames(dataset_filtered) == CpG_name)
  
  
  met_df <- rbind(dataset_filtered[i,], larry$LARRY[idx])
  
  met_df <- t(met_df)
  met_df <- as.data.frame(met_df)
  colnames(met_df) <- c("Outcome", "Clone")
  met_df$Clone <- as.factor(met_df$Clone)
  
  met_df$Outcome <- as.numeric(met_df$Outcome)
  
  #calculate mean meth for each clone 
 
  
  meth_freq_df <- met_df %>%
    group_by(Clone) %>%
    summarize(meth_freq = mean(Outcome)) 
  
  
  meth_var_df <- met_df %>%
    group_by(Clone) %>%
    summarize(meth_var = var(Outcome)) 
  
  met_df <- met_df %>% left_join(meth_freq_df, by = "Clone")
  
  met_df <- met_df %>% left_join(meth_var_df, by = "Clone")
  
  #mean and var across all clones
  mean_meth <- mean(met_df$Outcome)
  var_meth <- var(met_df$Outcome)
  # mean_clone_meth <- mean(larry@assays$DNAm@data[i,id_barcode])
  # var_clone_meth <- var(larry@assays$DNAm@data[i,id_barcode])
  #met_df$Outcome <- as.factor(met_df$Outcome)
  
  
  factor_map <- setNames(c(1:length(levels(factor(met_df$Clone)))), levels(factor(met_df$Clone)))
  met_df$clone_ID <- factor_map[met_df$Clone]
  met_df$clone_ID <- as.factor(met_df$clone_ID)
  
  result <- aov(Outcome ~ clone_ID + 1, data = met_df)
  result$coefficients
  result_sum <- summary(result)
  sum(met_df$Outcome^2)
  #percent variance explained by clone 
  var_pct <- result_sum[[1]][["Sum Sq"]][1]/sum(result_sum[[1]][["Sum Sq"]])
  F_val <- result_sum[[1]][["F value"]][1]
  p_val <- result_sum[[1]][["Pr(>F)"]][1]
  

  
  return(c(var_pct, F_val, p_val,  mean_meth,  var_meth))
  })


ANOVA_data_celltype <- t(ANOVA_data_celltype)
#, "mean_clone_meth", "var_clone_meth"
colnames(ANOVA_data_celltype) <- c("var_pct", "F_val", "p_val", "mean_meth", "var_meth")
ANOVA_data_celltype <- as.data.frame(ANOVA_data_celltype)

ANOVA_data_celltype$p_val <- ANOVA_data_celltype$p_val*nrow(ANOVA_data_celltype) + 1e-100

#size corresponds to variance interval 
size_lab <- c(1,2,3,4)
#color corresponds to variance interval 
color_lab <- c("blue","red","magenta","green")

#size is clone and cell type interaction
breaks <- c(0, 0.25, 0.5, 0.75, 1.01)
ANOVA_data_celltype$mean_meth_binning <- cut(ANOVA_data_celltype$mean_meth, breaks = breaks, labels = size_lab, right = FALSE)



ANOVA_data_celltype$Type <- CpGSelection$Type
ANOVA_data_celltype$Type <- as.factor(ANOVA_data_celltype$Type)

anova(lm(var_pct ~ Type + 0, ANOVA_data_celltype))

#sum(ANOVA_data_celltype$var_pct^2)

id_filtered <- which(ANOVA_data_celltype$var_pct >= 0.75 & ANOVA_data_celltype$p_val < 1e-30 & ANOVA_data_celltype$mean_meth >= 0.6 )

table(ANOVA_data_celltype$Type[id_filtered])

id_filtered_Eryp <- id_filtered
id_filtered_GMP <- id_filtered
id_filtered_MPP4 <- id_filtered
id_filtered_MEP <- id_filtered
id_filtered_MPP3 <- id_filtered
id_filtered_pre_pro_B <- id_filtered

int_common <- Reduce(intersect, (list(id_filtered_Eryp, id_filtered_GMP, id_filtered_MPP4, id_filtered_MEP, id_filtered_MPP3, id_filtered_pre_pro_B)))

ANOVA_data_chosen <- ANOVA_data_celltype[int_common,]
table(ANOVA_data_celltype$Type[int_common])



int_1 <- intersect(id_filtered_Eryp, id_filtered_GMP)
int_2 <- intersect(int_1, id_filtered_MPP4)

table(ANOVA_data_celltype$Type[int_2])

ANOVA_data_chosen <- ANOVA_data_celltype[int_2,]
table(ANOVA_data_celltype$mean_meth[int_2])

#mean across all cells in all clones 
data_filter <- data.frame("mean_meth" = rowMeans(dataset_filtered[int_2, ]), "Type" = ANOVA_data_celltype$Type[int_2])

data_filter <- data.frame("mean_meth" = rowMeans(dataset_filtered[int_common, ]), "Type" = ANOVA_data_celltype$Type[int_common])

ggplot(data_filter, aes(x = Type, y = mean_meth)) + 
  geom_boxplot()


#try to label the sites  from int_common
color_int_common <- ANOVA_data_all$Color[int_common]
levels(ANOVA_data_all$Color) <- c(levels(ANOVA_data_all$Color), "black")
ANOVA_data_all$Color[int_common] <- "black"

levels(ANOVA_data_all$Color) <- c(levels(ANOVA_data_all$Color), "gray")
id_dyn <- which(ANOVA_data_celltype$Type[int_common] == "Dynamic")
ANOVA_data_all$Color[int_common[id_dyn]] <- "gray"


# ANOVA_data_all$Color[int_common] <- rep(c("black"), length(int_common)))
  
