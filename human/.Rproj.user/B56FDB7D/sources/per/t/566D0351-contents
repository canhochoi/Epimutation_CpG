script_path = '/rtsess01/compute/juno/soldatov/luan/Epimutation_CpG/Figure1.R'
source(script_path, echo = FALSE)

CpG_dynamic <- CpGSelection[CpGSelection$Type == "Dynamic",]
CpG_static <- CpGSelection[!CpGSelection$Type == "Dynamic",]

#subset to contain only dynamic sites
larry_dynamic <- for_prediction[rownames(for_prediction) %in% CpGSelection[CpGSelection$Type == "Dynamic","CpG"],]

all(rownames(larry_dynamic) %in% CpGSelection[CpGSelection$Type == "Dynamic","CpG"])
nrow(larry_dynamic) == length(CpGSelection[CpGSelection$Type == "Dynamic","CpG"])

#subset to contain only static sites

larry_static <- for_prediction[rownames(for_prediction) %in% CpGSelection[CpGSelection$Type == "Static","CpG"],]

#to plot UMAP
do_UMAP <- function(object){
  
  usecpg <- rownames(object)
  object <- ScaleData(object, assay = "DNAm", features = usecpg, verbose = F)
  object <- RunPCA(object, assay = "DNAm", features = usecpg, reduction.name = "pca", reduction.key = "PC_", npcs = 100, verbose = F)
  object <- RunUMAP(object, reduction = "pca", dims = 1:50, verbose = F)
  return (object)
}

larry_dynamic <- do_UMAP(larry_dynamic)

larry_static <- do_UMAP(larry_static)

#plot mean vs variance for each CpG site
var_meth_rate <- apply(larry@assays$DNAm@data, 1, var)

#plot mean vs variance for each clone ID

unique(for_prediction$LARRY)
avg_meth <- c()
avg_meth <- sapply(unique(for_prediction$LARRY), function(larry_barcode){
    # larry_barcode <- unique(larry$LARRY)[1]
    larry_subset <- subset(for_prediction, LARRY == larry_barcode)
    
    avg_meth_subset <- apply(larry_subset@assays$DNAm@data, 1, mean)
    #var_meth_subset <- apply(larry_subset@assays$DNAm@data, 1, var)
    avg_meth <- cbind(avg_meth, avg_meth_subset)
    #var_meth <- cbind(var_meth, var_meth_subset)
    #return(list(avg_meth = avg_meth_subset, var_meth = var_meth_subset))
    return (avg_meth)
    })
avg_meth <- t(avg_meth)
avg_meth <- data.frame(avg_meth)
avg_meth$clone_ID <- c(1:nrow(avg_meth))

library(tidyr)
long_df <- pivot_longer(
  avg_meth,
  cols = -clone_ID,
  names_to = "CpG",  # Separate column names into variables
  values_to = "avg_meth"
  #names_pattern = "(.+)_(\\d+)"    # Regex pattern to extract variable names
)

long_df$clone_ID <- factor(long_df$clone_ID)

ggplot(long_df, aes(x = clone_ID, y = avg_meth, fill = clone_ID)) +
  geom_violin(width=1.4) +
  #geom_boxplot(width=0.1, color="grey", alpha=0.2) +
  #geom_boxplot(width=0.1, color="grey", alpha=0.2) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  labs(x = "Clone Name", y = "Value", title = "Violin Plot for Clones")

