library(ggplot2)


full_seurat <- readRDS("seurat_for_figshare.rds")
larry <- subset(full_seurat, Experiment == "LARRY main experiment")

larry$use <- ifelse(!is.na(larry$LARRY), "LARRY barcode", "no LARRY barcode")
unique(larry$CellType)

#for each CpG, check which cell type dominantly has----
meth_celltype <- sapply(unique(larry$CellType), function(celltype){
  
  #celltype <- "GMP"
  #care about cells with barcode only
  idx <- which(larry$CellType == celltype & larry$use == "LARRY barcode")
  # idx_nobarcode <- which(larry$CellType == celltype & larry$use != "LARRY barcode")
  

  dataset <- larry@assays$DNAm@data[,idx]
  
  if (length(idx) == 1){
    meth <- larry@assays$DNAm@data[,idx]
  } else {
    #number of methylated for each CpG
    meth <- rowSums(larry@assays$DNAm@data[,idx])
    #check
    meth[1] == length(dataset[1,which(dataset[1,] == 1)])
    
  }
  
  #numer of unmethylated 
  unmeth = length(idx) - meth
  
  meth_data <- as.matrix(cbind(meth, unmeth))
  return (meth_data)
}, simplify = FALSE)

#for each CpG, get the counts of meth and unmeth for each cell type


#use chi-square to get which cell type is significant 
#https://cscu.cornell.edu/wp-content/uploads/conttableresid.pdf

get_p_value <- function(met_tab){
  chi_square_result <- chisq.test(met_tab)
  
  # library(corrplot)
  # corrplot(chi_square_result$stdres, is.cor = FALSE)
  # 
  # Get expected cell counts
  expected_counts <- chi_square_result$expected
  
  # Combine observed, expected, and residuals for analysis
  result_df <- data.frame(
    Observed_Meth = as.vector(met_tab[2,]),
    Observed_UnMethd = as.vector(met_tab[1,]),
    Expected_Meth = as.vector(expected_counts[2,]),
    Expected_UnMeth = as.vector(expected_counts[1,]),
    Standardized_Residuals_Meth = as.vector(chi_square_result[["stdres"]][2,]),
    Standardized_Residuals_UnMeth = as.vector(chi_square_result[["stdres"]][1,])
    
  )
  
  # Identify significant residuals (absolute value > 2 for emphasis)
  #significant_resid <- subset(result_df, abs(Standardized_Residuals) > 2)
  
  # id <- which.max(abs(result_df$Standardized_Residuals))
  # meth_obs_val <- result_df[id,]$Observed
  # id_need <- which(met_tab[1,] == meth_obs_val)
  #we do two-side test 
  p_val <- pnorm(abs(result_df$Standardized_Residuals_Meth), lower.tail = FALSE) 
  return (p_val)
}

# Apply chi_square_test function to each column of the data matrix
# Function to perform chi-square test for each column
# chi_square_test <- function(column_vector) {
#   obs <- matrix(column_vector, nrow = 2)  # Convert column vector to a matrix
#   chisq.test(obs)$p.value  # Perform chi-square test and extract p-value
# }

r_data <- sapply(rownames(larry), function(CpG_name){
  id <- which(rownames(larry) == CpG_name)
  
  met_tab <- sapply(unique(larry$CellType), function(celltype){
    vec <- meth_celltype[[celltype]][id,]
    
  })
  
  #get p-values of methylated 
  p_values <- get_p_value(met_tab)
  
  
  
  # p_values <- apply(met_tab, 2, chi_square_test)
  
  met_tab <- rbind(met_tab, p_values)
  total_count <- rowSums(met_tab[1:2,])
  
  #for each cell type, add (meth/umeth) / (meth/unmeth) of total count
  met_tab <- rbind(met_tab,(met_tab[1,]/colSums(met_tab[1:2,]))/(total_count[1]/sum(total_count))) 
  rownames(met_tab)[4] <- "occurrence_ratio"
  
  #add a cell type row 
  #met_tab[nrow(met_tab)+1,] <- colnames(met_tab)
  met_tab <- rbind(met_tab, colnames(met_tab))
  rownames(met_tab)[5] <- "Cell_type"
  
  met_tab <- rbind(met_tab, rep(CpG_name, ncol(met_tab))) 
  rownames(met_tab)[5] <- "CpG"
  
  met_tab <- t(met_tab)
  met_tab <- as.data.frame(met_tab)
  met_tab$p_values <- as.numeric( met_tab$p_values) 
  
  
  #met_tab$Cell_type <- as.factor(met_tab$Cell_type)
  #met_tab$p_values <- as.numeric(met_tab$p_values)
  
  # ggplot(met_tab, aes(x = p_values, y = occurrence_ratio, color = Cell_type)) + 
  #   geom_point() + 
  #   scale_x_log10() +
  #   labs(x = "p_values", y = "OR", title = "Scatter Plot")
  if (sort(met_tab$p_values)[1] == 0){
    p_min <- min(met_tab$p_values[which(met_tab$p_values != 0)])
    id <- which(met_tab$p_values == p_min)
  } else {
    id <- which.min(met_tab$p_values)
    
  }
  
  
  return (met_tab[id,])
})

r_data <- t(r_data)
r_data <- as.data.frame(r_data)
#do Bonferroni correction on p_values

r_data$p_values <- p.adjust(as.numeric(r_data$p_values), method = "bonferroni")
# r_data$Cell_type <- as.factor(r_data$Cell_type)
r_data$Cell_type <- factor(unlist(r_data$Cell_type))
r_data$occurrence_ratio <- as.numeric(r_data$occurrence_ratio)

r_subset <- r_data[r_data$p_values != 0,]
r_subset$Cell_type <- factor(unlist(r_subset$Cell_type))

ggplot(r_subset, aes(x = p_values, y = occurrence_ratio, color = Cell_type)) +
  geom_point() +
  scale_x_log10() +
  labs(x = "p_values", y = "OR", title = "Scatter Plot")



result <- table(r_subset$Cell_type)
result <- as.data.frame(result)
colnames(result)[1] <- "Cell_type"

ggplot(result, aes(x = cell_type, y = Freq)) +
  geom_bar(stat='identity') +
  labs(x = "Cell type", y = "Count", title = "Counts of CpGs") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate x-axis labels for better


#"AMPL388788" for "EryP"
#"AMPL366060" for "EryP"
#"AMPL365901" for "pre/pro-B"





#for each CpG, check significant association with each clone----

idx <- which(larry$use == "LARRY barcode" )
id <- which(table(larry$LARRY[idx]) > 30)
names_of_clones <- names(id)
id_chosen <- larry$LARRY %in% names_of_clones

dataset <- larry@assays$DNAm@data[,id_chosen]
cloneid_factor <- factor(larry$LARRY[id_chosen], levels = names_of_clones)

table(larry$CellType[id_chosen])

clone_data <- sapply(1:nrow(dataset), function(i){
  #which(rownames(dataset) == "AMPL388788")
  met <- dataset[i,]
  met_tab <- table(met,cloneid_factor)
  rownames(met_tab) <- c("Meth", "UnMeth")
  met_tab <- t(data.frame(meth = met_tab[1, ], unmeth = met_tab[2, ]))
  
  #chi_square_result <- chisq.test(met_tab)
  #get p-values 
  p_values <- get_p_value(met_tab)
  met_tab <- rbind(met_tab, p_values) 
  
  total_count <- rowSums(met_tab[1:2,])
  
  #for each clone, add (meth/umeth) / (meth/unmeth) of total count
  met_tab <- rbind(met_tab,(met_tab[1,]/colSums(met_tab[1:2,]))/(total_count[1]/sum(total_count))) 
  rownames(met_tab)[4] <- "occurrence_ratio"
  
  #add a cell type row 
  #met_tab[nrow(met_tab)+1,] <- colnames(met_tab)
  met_tab <- rbind(met_tab, colnames(met_tab))
  rownames(met_tab)[5] <- "Clone_ID"
  
  CpG_name <- rownames(dataset)[i]
  met_tab <- rbind(met_tab, rep(CpG_name, ncol(met_tab))) 
  rownames(met_tab)[6] <- "CpG"
  
  
  
  met_tab <- t(met_tab)
  met_tab <- as.data.frame(met_tab)
  met_tab$p_values <- as.numeric( met_tab$p_values) 
  
  
  #met_tab$Cell_type <- as.factor(met_tab$Cell_type)
  #met_tab$p_values <- as.numeric(met_tab$p_values)
  
  # ggplot(met_tab, aes(x = p_values, y = occurrence_ratio, color = Cell_type)) + 
  #   geom_point() + 
  #   scale_x_log10() +
  #   labs(x = "p_values", y = "OR", title = "Scatter Plot")
  if (sort(met_tab$p_values)[1] == 0){
    p_min <- min(met_tab$p_values[which(met_tab$p_values != 0)])
    id <- which(met_tab$p_values == p_min)
  } else {
    id <- which.min(met_tab$p_values)
    
  }
  return (met_tab[id,])
})  




clone_data <- t(clone_data)
clone_data <- as.data.frame(clone_data)
#do Bonferroni correction on p_values
clone_data$p_values <- p.adjust(as.numeric(clone_data$p_values), method = "bonferroni") 
# clone_dadta$Cell_type <- as.factor(clone_dadta$Cell_type)
clone_data$Clone_ID <- factor(unlist(clone_data$Clone_ID))
clone_data$occurrence_ratio <- as.numeric(clone_data$occurrence_ratio)

clone_subset <- clone_data[clone_data$p_values != 0,]
clone_subset$Clone_ID <- factor(unlist(clone_subset$Clone_ID))

value_label_map <- setNames(1:length(names_of_clones), names_of_clones)
clone_subset$Clone_ID_number <- value_label_map[clone_subset$Clone_ID]
clone_subset$Clone_ID_number <- levels(clone_subset$Clone_ID_number)

ggplot(clone_subset, aes(x = p_values, y = occurrence_ratio, color = Clone_ID_number)) +
  geom_point() +
  scale_x_log10() +
  ylim(0,5) +
  labs(x = "p_values", y = "OR", title = "Scatter Plot")

result <- table(clone_subset$Clone_ID)
result <- as.data.frame(result)
colnames(result)[1] <- "Clone_ID"

library(dplyr)
count_df <- result  %>%
  count(Clone_ID, Freq)

ggplot(result, aes(x = clone_ID, y = Freq, fill = clone_ID_number)) +
  geom_bar(stat='identity') +
  labs(x = "Clone ID", y = "Count", title = "Counts of Clone IDs") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate x-axis labels for better

table(clone_subset$Clone_ID)
table(larry$CellType[which(larry$LARRY == "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")])
length(clone_data$CpG[which(clone_data$Clone_ID == "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")])
unique(clone_data$CpG[which(clone_data$Clone_ID == "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")])

table(clone_data$CpG[which(clone_data$Clone_ID == "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")])


table(larry$LARRY)


#check which CpG falls into the clone ID
CpG_list <- r_subset$CpG[which(r_subset$Cell_type == "EryP")]
table(clone_subset$Clone_ID[which(clone_subset$CpG %in% CpG_list)])
which.max(table(clone_subset$Clone_ID[which(clone_subset$CpG %in% CpG_list)]))


table(clone_subset$Clone_ID)

cluster2.markers <- FindMarkers(larry, ident.1 = "GMP")

CpG_subset <- r_subset$CpG[which(r_subset$Cell_type == "GMP")]

intersect(CpG_subset, cluster2.markers)


EryP.markers <- FindMarkers(larry, ident.1 = "EryP")
which(rownames(EryP.markers) == "AMPL366060")


##