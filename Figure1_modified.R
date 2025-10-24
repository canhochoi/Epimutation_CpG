require(Seurat)
require(ggplot2)
require(ROCR)
require(fossil)
require(reshape2)
require(pheatmap)
require(GenomicRanges)

plot_theme_legend <- theme(panel.background = element_rect(color='black',fill='white'),
                           panel.grid=element_blank(),
                           text=element_text(color='black',size=8),
                           axis.text=element_text(color='black',size=8),
                           axis.ticks=element_line(color='black', size=.1),
                           strip.background = element_blank(),
                           legend.key=element_rect(color='black', fill=NA),
                           legend.key.size = unit(2, 'mm'),
                           strip.text = element_text(color='black',size=8))

celltypeColors <- c("HSC/MPP1"="maroon4",
                    "MPP2" ="darkgreen",
                    "MPP3" = "darkblue",
                    "MPP4" = "darkgreen",
                    "MEP"="#D5392C",
                    "EryP" = "#ED7950",
                    "MkP 1" = "#BDA8CB",
                    "MkP 2" = "#D36494",
                    "GMP" = "#C3C380",
                    "pre/pro-B" ="#94B1F9")

celltypeColors[which(names(celltypeColors) == "EryP")] = "#FF0000"
celltypeColors[-which(names(celltypeColors) == "EryP")] = "#808080"


celltypeColors[which(names(celltypeColors) == "GMP")] = "#FF0000"
celltypeColors[-which(names(celltypeColors) == "GMP")] = "#808080"


cloneorder <- table(larry$LARRY)
bigclones <- names(cloneorder)[cloneorder > 30]
cloneorder <- names(cloneorder)[order(cloneorder, decreasing = T)]
cloneColors.here <- scales::grey_pal(end = 1)(length(unique(cloneorder)))
names(cloneColors.here) <- cloneorder
cloneColors.here[bigclones] <- scales::hue_pal()(length(bigclones))


unique(larry$LARRY[larry$CellType == "EryP"])

chosen_clone = unique(larry$LARRY[larry$CellType == "EryP" & larry$LARRYSize > 100])[c(10,15)]
chosen_clone <- c(chosen_clone, "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")

chosen_clone <- names_of_clones[1]
cloneColors.here[which(names(cloneorder) %in% chosen_clone)] = "#FF0000"
cloneColors.here[-which(names(cloneorder) %in% chosen_clone)] = "#808080"

for (i in c(1:3)){
  clone_name  = chosen_clone[i]
  if (i == 3){
    cloneColors.here[which(names(cloneorder) %in% clone_name)] = "#FF0000"
    
  } else {
    cloneColors.here[which(names(cloneorder) %in% clone_name)] = celltypeColors[i]
    
  }
}

cloneColors.here[which(names(cloneorder) %in% larry$LARRY[larry$CellType == "EryP"])] = "#FF0000"
cloneColors.here[-which(names(cloneorder) %in% larry$LARRY[larry$CellType == "EryP"])] = "#808080"



cloneColors.here[which(names(cloneorder) == "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")] = "#FF0000"
cloneColors.here[-which(names(cloneorder) == "AGATTGAATTTGGCATCAAGCAGTTCATAGCTGG_main")] = "#808080"


cloneColors.here[which(names(cloneorder) == "CGCTAATGAGTGTGATCATAATGTCGAGAGAGTT_main")] = "#FF0000"
cloneColors.here[-which(names(cloneorder) == "CGCTAATGAGTGTGATCATAATGTCGAGAGAGTT_main")] = "#808080"


cloneColors.here[which(names(cloneorder) == "AGCTAATGGGTGTTTACACAAAGTTAGCAGATCG_main")] = "#FF0000"
cloneColors.here[-which(names(cloneorder) == "AGCTAATGGGTGTTTACACAAAGTTAGCAGATCG_main")] = "#808080"

full_seurat <- readRDS("seurat_for_figshare.rds")
larry <- subset(full_seurat, Experiment == "LARRY main experiment")

## Unsupervised uMAP (Figure 1b,c)

usecpg <- rownames(larry)
larry <- ScaleData(larry, assay = "DNAm", features = usecpg, verbose = F)
larry <- RunPCA(larry, assay = "DNAm", features = usecpg, reduction.name = "pca", reduction.key = "PC_", npcs = 100, verbose = F)
larry <- RunUMAP(larry, reduction = "pca", dims = 1:50, verbose = F)


cloneorder <- table(larry$LARRY)
bigclones <- names(cloneorder)[cloneorder > 30]
cloneorder <- names(cloneorder)[order(cloneorder, decreasing = T)]
cloneColors.here <- scales::grey_pal(end = 1)(length(unique(cloneorder)))
names(cloneColors.here) <- cloneorder
cloneColors.here[bigclones] <- scales::hue_pal()(length(bigclones))

#To more cleanly identify clones, 
#EPI-Clone first looks for CpGs that are *not* associated with differentiation. 
#We use surface antigen expression as a proxy for differentiation, 
#since it is completely independent of methylation; alternatively, if you have good cell state annotation obtained from methylation (see also other vignette on cell state), this can be used as well.  The `epiclone` wrapper function can handle both cases.

#compute minimum pvalue for asociation with (any) protein
suppressWarnings({
  
  pvals <- apply(larry@assays$DNAm@data,1, function(met) {
    apply(larry@assays$AB@data, 1, function(prot) {
      use <- !is.na(prot)
      a <- prot[use][met[use]==1]
      b <- prot[use][met[use]==0]
      if (length(a) < 3 | length(b) < 3) return(1) else return(ks.test(a,b)$p.value)
    })
  })
  min_pval <- apply(pvals,2,min)
  #establish bonferroni criterion
  thr.protein.ass <- 1/(nrow(larry@assays$DNAm@data) * nrow(larry@assays$AB@data))
  
  #determine average overall methylation level
  avg_meth_rate <- apply(larry@assays$DNAm@data, 1, mean)
  })  

#We use the LARRY labels to compute, 
#for each CpG, the statistical association with clone 
#(more accurately, any clone bigger than 30 cells). 
#This value is only used for plotting but not for selecting CpGs, so of course, EPI-Clone also workd without clonal labels

trueClone <- "LARRY"
ncells.bigClone <- 30
upper.thr.methrate <- 0.9
lower.thr.methrate <- 0.25
true_clone <- larry@meta.data[,trueClone]
for_prediction <- larry

for_prediction$use <- !is.na(true_clone)
for_prediction <- subset(for_prediction, use)
a <-table(for_prediction@meta.data[,trueClone])
use_for_prediction <- names(a)[a > ncells.bigClone]
for_prediction$use <- for_prediction@meta.data[,trueClone] %in% use_for_prediction
for_prediction <- subset(for_prediction,use)

cloneid <- factor(for_prediction@meta.data[,trueClone], levels = unique(for_prediction@meta.data[,trueClone]))
suppressWarnings({
  pvals_cloneass <- p.adjust(apply(for_prediction@assays[["DNAm"]]@data,1,function(met) {
    chisq.test(table(met,cloneid))$p.value
  }),method = "bonferroni")
})

CpGSelection <- data.frame(CpG = names(pvals_cloneass), avg_meth_rate, min_pval, pvals_cloneass)
selected_not_protein <- names(min_pval)[min_pval > thr.protein.ass & avg_meth_rate < upper.thr.methrate & avg_meth_rate > lower.thr.methrate]
CpGSelection$Type <- ifelse(row.names(CpGSelection)%in%selected_not_protein, 'Static', 'Dynamic')
write.csv(CpGSelection, 'cpg_selection.csv')
# panel <- read.table('../infos/panel_info_dropout_pwm.tsv',
#                     sep='\t',
#                     header=TRUE)

panel <- read.table('panel_info_dropout_pwm.tsv',
                    sep='\t',
                    header=TRUE)
to_plot <- data.frame(PVal=min_pval,
                      AvgMeth=avg_meth_rate,
                      PValClone=pvals_cloneass)
ggplot(to_plot, aes(x = AvgMeth, y = log10(ifelse(PVal<1e-21, 1e-21, PVal)), color = -log10(PValClone+1e-50)))+
  geom_point(size=.5, stroke=.5)+
  geom_hline(yintercept = log10(thr.protein.ass)) + geom_vline(xintercept = c(lower.thr.methrate,upper.thr.methrate)) +
  xlab("Average methylation") + ylab(ifelse(is.null(thr.protein.ass), "p value cell state association", "Association with surface\nprotein [log10]")) +
  scale_color_gradientn(colours = c("black","blue","red"), name = "-log10 p-val\nClone association")+
  scale_y_continuous(breaks=c(0, -7.5, -15), limits = c(-22,5))

#figure 1 e
# panel_info <- read.table('../infos/panel_info_dropout_pwm.tsv',
#                          sep='\t')
panel_info <- read.table('panel_info_dropout_pwm.tsv',
                         sep='\t')
plot_dat <- panel_info[row.names(CpGSelection), 'ChromState', drop=FALSE]
plot_dat$ChromState <- c("active/weak promoter"='Other',
                         "heterochromatin"="Heterochromatin",
                         "poised promoter"='Other',
                         "strong enhancer"='Enhancer',
                         "transcription"='Other',
                         "weak enhancer"='Enhancer')[plot_dat$ChromState]
plot_dat$Type <- ifelse(row.names(plot_dat)%in%selected_not_protein, 'static', 'dynamic')
to_plot_dynamic <- plyr::count(plot_dat[plot_dat$Type=='dynamic', ])
to_plot_static <- plyr::count(plot_dat[plot_dat$Type=='static', ])
to_plot_dynamic$freq <- to_plot_dynamic$freq/sum(to_plot_dynamic$freq)
to_plot_static$freq <- to_plot_static$freq/sum(to_plot_static$freq)
to_plot <- rbind(to_plot_dynamic, to_plot_static)
fisher.p <- fisher.test(table(plot_dat[plot_dat$ChromState!='Other', c('Type', 'ChromState')]))
ggplot(to_plot, aes(x=Type, y=freq*100, fill=ChromState))+geom_bar(stat = 'identity')+plot_theme_legend+scale_fill_manual(values=cols_chrom)+xlab('CpG Class')+ylab('%of CpGs in chromatin state')



meth_cpgs <- GetAssayData(larry, assay="DNAm", slot='counts')
plot_dat <- data.frame(Type=CpGSelection$Type, Methylation=ifelse(rowMeans(meth_cpgs[row.names(CpGSelection),])>0.5, 'Methylated', 'Unmethylated'))
to_plot <- plyr::count(plot_dat)
to_plot[to_plot$Type=='Dynamic', 'freq'] <- to_plot[to_plot$Type=='Dynamic', 'freq']/sum(to_plot[to_plot$Type=='Dynamic', 'freq'])
to_plot[to_plot$Type=='Static', 'freq'] <- to_plot[to_plot$Type=='Static', 'freq']/sum(to_plot[to_plot$Type=='Static', 'freq'])
ggplot(to_plot, aes(x=Type, y=freq*100, fill=Methylation))+geom_bar(stat = 'identity')+plot_theme+xlab('CpG Class')+ylab('%of CpGs')+scale_fill_manual(values=c('Methylated'='#000000ff','Unmethylated'='#fcffa4ff'))



