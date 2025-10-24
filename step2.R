script_path = '/rtsess01/compute/juno/soldatov/luan/Epimutation_CpG/Figure1.R'
source(script_path, echo = FALSE)

library(pheatmap)

do_annotation <- function(object_seurat){
  annotation_col <- data.frame(object_seurat$LARRY)
  
  #matching the indices so that the barcodes names are shortened
  mapped_idx <- match(object_seurat$LARRY, larry_tab$LARRY_barcode)
  
  annotation_col$mapping <- mapped_idx
  colnames(annotation_col)[1] <- "LARRY_barcode"
  annotation_col$Cell_type <- object_seurat$CellType
  annotation_col <- annotation_col[-1]
  colnames(annotation_col)[1] <- "Clone"
  return (annotation_col)
}
larry_tab <- table(larry$LARRY)
larry_tab <- data.frame(larry_tab)
colnames(larry_tab)[1] <- "LARRY_barcode"

annotation_dynamic <- do_annotation(larry_dynamic)
annotation_static <- do_annotation(larry_static)
annotation_static$Clone <- factor(annotation_static$Clone)
annotation_dynamic$Clone <- factor(annotation_dynamic$Clone)

annotation_static$Clone <- 
pdf("./Figures/hm_dynamic.pdf")

pheatmap(larry_dynamic[["DNAm"]]@counts, 
         annotation_col = annotation_dynamic,
         show_colnames = FALSE)

dev.off()

pdf("./Figures/hm_static.pdf")

pheatmap(larry_static[["DNAm"]]@counts, 
         annotation_col = annotation_static,
         show_colnames = FALSE)

dev.off()
