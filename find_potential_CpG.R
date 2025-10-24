
most_deviated_clone <- function(met_tab){
  chi2 <- chisq.test(met_tab, correct = F)
  
  met_tab$row_marginal <- rowSums(met_tab)
  met_tab <- rbind(met_tab,colSums(met_tab))
  rownames(met_tab)[3] <- "col_marginal"
  
  total_count <- met_tab[3,ncol(met_tab)]
  
  col_marginal <- rbind(1-met_tab[3,1:ncol(met_tab)-1]/total_count,1-met_tab[3,1:ncol(met_tab)-1]/total_count)
  rownames(col_marginal) <- c("UnMeth", "Meth")
  row_marginal <- matrix(rep(1-met_tab[1:2,ncol(met_tab)]/total_count, ncol(met_tab)-1), ncol = ncol(met_tab)-1, byrow = FALSE)
  rownames(row_marginal) <- c("UnMeth", "Meth")
  
  norm_factor <- sqrt(col_marginal*row_marginal)
  
  adj_stdres <- chi2$stdres/norm_factor
  
  new_alpha <- 0.05/((ncol(met_tab)-1)*(nrow(met_tab)-1))
  #pnorm(1.96, lower.tail = FALSE)
  #find upper tail
  z_limit <- qnorm(1-new_alpha/2)
  col_idx <- apply(abs(adj_stdres), 1, which.max)
  
  return (colnames(adj_stdres)[col_idx[1]])
}

#rownames(dataset)
clone_list <- sapply(CpG_static$CpG, function(CpG_name){
  #which(rownames(dataset) == "AMPL388788")
  i <- which(rownames(dataset) == CpG_name)
  met <- dataset[i,]
  met_tab <- table(met,cloneid_factor)
  rownames(met_tab) <- c("UnMeth", "Meth")
  
  met_tab <- t(data.frame(unmeth = met_tab[1, ], meth = met_tab[2, ]))
  met_tab <- as.data.frame(met_tab)
  clone_name <- most_deviated_clone(met_tab)
  return (clone_name)
  })

clone_list <- as.data.frame(clone_list)


