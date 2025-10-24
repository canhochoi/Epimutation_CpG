#find static CpG
cpg_selection <- read_csv("cpg_selection.csv")
cpg_static <- cpg_selection$CpG[cpg_selection$Type == "Static"]

CpG_name <- cpg_static[i]

#find LARRY barcode clone > 30 cells 
idx <- which(larry$use == "LARRY barcode" )
id <- which(table(larry$LARRY[idx]) > 30)
names_of_clones <- names(id)
id_chosen <- larry$LARRY %in% names_of_clones

dataset <- larry@assays$DNAm@data[,id_chosen]
cloneid_factor <- factor(larry$LARRY[id_chosen], levels = names_of_clones)

#cpg_static
#rownames(dataset)
clone_data <- sapply(rownames(dataset), function(CpG_name){
  #which(rownames(dataset) == "AMPL388788")
  i <- which(rownames(dataset) == CpG_name)
  met <- dataset[i,]
  met_tab <- table(met,cloneid_factor)
  rownames(met_tab) <- c("UnMeth", "Meth")
  
  met_tab <- t(data.frame(unmeth = met_tab[1, ], meth = met_tab[2, ]))
  met_tab <- as.data.frame(met_tab)
  #chi_square_result <- chisq.test(met_tab)
  #get p-values 
  #p_values <- get_p_value(met_tab)
  
  
  #another way to check if methylation correlates with clones
  chi2 <- chisq.test(met_tab, correct=F)
  chi2$p.value
  
  #https://www.webpages.uidaho.edu/~stevel/519/How%20to%20get%20correlation%20between%20two%20categorical%20variable%20and%20a%20categorical%20variable%20and%20continuous%20variable.html
  #Cramer's V
  #use sum because of min(nrow-1, ncol-1) = 1
  
  sqrt(chi2$statistic / sum(met_tab))
  
  
  met_tab <- rbind(met_tab, p_values) 
  
  total_count <- rowSums(met_tab[1:2,])
  
  #for each clone, add (unmeth/meth) / (unmeth/meth) of total count
  met_tab <- rbind(met_tab,(met_tab[1,]/colSums(met_tab[1:2,]))/(total_count[1]/sum(total_count))) 
  rownames(met_tab)[4] <- "occurrence_ratio"
  
  #id_col <- which(colnames(met_tab) == names_of_clones[1])
  return (met_tab[3, ])
})

#if clone_data stores p_values for all clones
clone_data <- t(clone_data)
clone_data <- data.frame(clone_data)

min_col_id <- apply(clone_data, 1, which.min)
min_col_id <- data.frame(min_col_id)

#find sites for each clones
CpG_pot_list <- sapply(1:ncol(clone_data), function(i){
  CpG_potential <- rownames(clone_data[clone_data[,i] < 1e-10 & min_col_id == i,])
  return (CpG_potential)
})

(unlist(CpG_pot_list[[1]]) %in% CpG_static$CpG)
which(!CpG_static$CpG %in% unique(unlist(CpG_pot_list)))

# min_col_id_df <- data.frame(table(min_col_id))
# hist_res <- hist(min_col_id, 60)

clone_data[clone_data[,1] < 1e-20 & min_col_id == 1,1]
CpG_potential <- rownames(clone_data[clone_data[,1] < 1e-20 & min_col_id == 1,])
CpG_potential_all <- rownames(clone_data[clone_data[,1] < 1e-20 & min_col_id == 1,])

#check if using only static list vs use all list 
intersect(CpG_potential, CpG_potential_all)

#check correlation between clone size and number of CpG sites
clonesize_tab <- table(larry$LARRY[id_chosen])
clonesize_tab <- data.frame(clonesize_tab)

count <- sapply(1:60, function(i){
  
  count <- c(length(which(min_col_id == i)))
  
})
plot(count, clonesize_tab$Freq)


id <- which(rownames(dataset) == rownames(min_col_id)[which(min_col_id == 1)[1]])
id_col <- which(larry$LARRY[id_chosen] == names_of_clones[1])
table(dataset[id, id_col])

id <- which(rownames(dataset) %in% rownames(min_col_id)[which(min_col_id == 1)])
id_col <- which(larry$LARRY[id_chosen] == names_of_clones[1])
#methylated percentage
rowSums(dataset[id, id_col])/length(id_col)*100




ggplot(r_subset, aes(x = p_values, y = occurrence_ratio, color = Cell_type)) +
  geom_point() +
  scale_x_log10() +
  labs(x = "p_values", y = "OR", title = "Scatter Plot")




#if clone_data only stores p_values for one clone
clone_data <- data.frame(clone_data)
colnames(clone_data) <- "p_values"
clone_data$CpG <- cpg_static
class(clone_data$p_values)

#sort in ascending order based on p_values
clone_data <- clone_data[order(clone_data$p_values),]


id <- which(rownames(dataset) == clone_data$CpG[1])
id_col <- which(larry$LARRY[id_chosen] == names_of_clones[1])
table(dataset[id, id_col])
