


get_met_tab <- function(dataset_patient1, CpG_name){
  i <- which(rownames(dataset_patient1) == CpG_name)
  met <- dataset_patient1[i,]
  met_tab <- table(met,cloneid_factor)
  if (dim(met_tab)[1] != 2){
    if (rownames(met_tab) == "1"){
      #this is just all methylated, we add unmethylated
      met_tab <- rbind(rep(0, dim(met_tab)[2]), met_tab)
      
    } else {
      #add methylated because all are unmethylated
      met_tab <- rbind(met_tab, rep(0, dim(met_tab)[2]))
      
    }
   
  }
  rownames(met_tab) <- c("UnMeth", "Meth")
  
  met_tab <- t(data.frame(unmeth = met_tab[1, ], meth = met_tab[2, ]))
  
  met_tab <- t(met_tab)
  met_tab <- data.frame(met_tab)
  return (met_tab)
}

scatter_meth_clone <- function(CpG_list_patient1, dataset_patient1){
  sapply(CpG_list_patient1, function(CpG_name){
    # CpG_name <- rownames(dataset_patient1)[100]
    
    met_tab <- get_met_tab(dataset_patient1, CpG_name)
    title <- CpG_name
    p <- ggplot(met_tab, aes_string(x = x_var, y = y_var)) +
      geom_point() +
      ggtitle(title) +
      theme_minimal() 
    
    # Full path for the file
    filename <- paste0(CpG_name,".pdf")
    
    full_path <- file.path(directory, filename)
    
    # Save the plot to a PDF file at the specified location
    ggsave(filename = full_path, plot = p, device = "pdf", width = 7, height = 5)
    
    cat("Plot saved as:", full_path, "\n")
  })
}



