library(Seurat)
library(ggplot2)
library(ggExtra)
library(grid)
library(RColorBrewer)
library(ggsci)
library(patchwork)
library(Matrix)
library(fields)
library(KernSmooth)
library(ROCR)
library(parallel)
library(viridis)
library(ggpubr)

load("../output/integration/pIA_WT_674/dhx37_adarb1/data.integrated.pIA_WT_674.Rdata")

reS <- seq(from = .1, to = 1, by = .1)
myDims <- 1:10

data.integrated <- FindNeighbors(object = data.integrated, 
                                    reduction = "integrated.rpca", 
                                    dims = myDims, graph.name = "snn_rpca")
data.integrated <- FindClusters(object = data.integrated,
                                   graph.name = "snn_rpca",
                                   resolution = reS)

for(g.b in grep("^snn_rpca_res.", colnames(data.integrated@meta.data), value = TRUE)){
  cl_col <- colorRampPalette(brewer.pal(8, name = "Set1"))(length(levels(as.factor(data.integrated@meta.data[[g.b]]))))
  png(paste0("../output/integration/pIA_WT_674/dhx37_adarb1/cluster_characterization/cluster_projected_",g.b,".png"),width=1000,height=1000)
  par(mfrow=c(1,1))
  print(DimPlot(object = data.integrated, 
                reduction = "umap_rpca", 
                group.by = g.b, 
                label = TRUE, 
                cols = cl_col,pt.size=3))
  dev.off()
  graphics.off()
  
  png(paste0("../output/integration/pIA_WT_674/dhx37_adarb1/cluster_characterization/basic_metrics_",g.b,".png"),width=1000,height=1000)
  par(mfrow=c(1,1))
  print(VlnPlot(object = data.integrated, features = c("nCount_RNA", "nFeature_RNA", "percent_mito", "percent_ribo"),
                group.by = g.b, 
                cols = cl_col,
                ncol = 2,
                pt.size = 0))
  dev.off()
  graphics.off()
}


#going deeper in res0.8 clusters
#caracterizing the 3 main clusters
#resolution = 0.8
#DEG analysis in between clusters
table(data.integrated$sample,data.integrated$snn_rpca_res.0.8)



t <- as.data.frame(table("cluster" = data.integrated$snn_rpca_res.0.8))
png(paste0("../output/integration/pIA_WT_674/dhx37_adarb1/cluster_characterization/res0.8/cluster_projected_res0.8_nbcells.png"),width=1000,height=1000)
par(mfrow=c(1,1))
cl_col <- colorRampPalette(brewer.pal(8, name = "Set1"))(length(levels(as.factor(data.integrated@meta.data[["snn_rpca_res.0.8"]]))))
DimPlot(data.integrated, 
        reduction = "umap_rpca",
        group.by = "snn_rpca_res.0.8",
        label = TRUE, 
        label.size = 6,pt.size=3)+
  scale_color_manual(
    values = cl_col,
    labels = paste0(t$cluster, " - ", t$Freq)
  )
dev.off()
graphics.off()

universe <- rownames(GetAssayData(object = data.integrated, assay = "RNA", layer = "counts"))
rs <- MatrixGenerics::rowSums2(GetAssayData(object = data.integrated, assay = "RNA", layer = "counts"))
table(rs > 100)
universe <- universe[rs > 100]

Idents(object = data.integrated) <- data.integrated$snn_rpca_res.0.8
data.integrated2 <- PrepSCTFindMarkers(data.integrated)
markers <- FindAllMarkers(object = data.integrated2,
                          logfc.threshold = .5, 
                          min.pct = .25, 
                          features = universe)
levels(markers$cluster) <- paste("cl", levels(markers$cluster), sep = "_")
table(markers$avg_log2FC>=1, markers$cluster)

ntop <- 12
top_markers <- markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > .8) %>%
  slice_head(n = ntop) %>%
  ungroup()


png('../output/integration/pIA_WT_674/dhx37_adarb1/cluster_characterization/res0.8/TopMarkers_clusters_res0.8.png',width=3000,height=3000)
par(mfrow=c(1,1))
print(DoHeatmap(object = data.integrated2, features = top_markers$gene, group.by = "snn_rpca_res.0.8", group.colors = cl_col) + 
        NoLegend() + theme(text = element_text(size = 40)))

dev.off()
graphics.off()

### Projecting cluster `ntop` top genes onto the umap space
for(cl in levels(top_markers$cluster)){
  cat("Cluster:", cl, "\n")
  png(paste0('../output/integration/pIA_WT_674/dhx37_adarb1/cluster_characterization/res0.8/TopMarkers_cluster_',cl,'_res0.8.png'),width=2000,height=2000)
  par(mfrow=c(1,1))
  print(
    FeaturePlot(
      object = data.integrated2,
      features = top_markers$gene[top_markers$cluster == cl],
      min.cutoff = "q5", 
      order = T,
      cols = c("lightgrey", "hotpink"),
      ncol = 4))
  dev.off()
  graphics.off()
}
