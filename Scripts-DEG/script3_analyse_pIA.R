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




#script to analyze pIA individually
load(file = "../output/step2/pIA/data_so_pIA_filt1_DBF.Rdata")

# Identify the most highly variable genes
topHVG<- head(VariableFeatures(data_so_filt1_DBF), 25)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_so_filt1_DBF)
plot2 <- LabelPoints(plot = plot1, points = topHVG, repel = TRUE)

png('../output/analyze/pIA/variable_genes_pIA.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(plot2)
dev.off()
graphics.off()

print(data_so_filt1_DBF[["pca"]], dims = 1:5, nfeatures = 30)

png('../output/analyze/pIA/ElbowPlot_pIA.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(ElbowPlot(object = data_so_filt1_DBF, ndims = 50))
dev.off()
graphics.off()


## Testing PCs
dfsct <- cbind(data_so_filt1_DBF@meta.data, data_so_filt1_DBF@reductions$pca@cell.embeddings[,1:12])

png('../output/analyze/pIA/pIA_testingPCs_nCountRNA.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(ggplot(dfsct, aes(x = PC_1, y = PC_2))+
  geom_point(aes(color=nCount_RNA))+
  scale_color_viridis()+
  theme_bw())
dev.off()
graphics.off()

png('../output/analyze/pIA/pIA_testingPCs_nFeature.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(ggplot(dfsct, aes(x = PC_1, y = PC_2))+
  geom_point(aes(color=nFeature_RNA))+
  scale_color_viridis(option = "inferno")+
  theme_bw())
dev.off()
graphics.off()

png('../output/analyze/pIA/pIA_testingPCs_mito.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(ggplot(dfsct, aes(x = PC_1, y = PC_2))+
  geom_point(aes(color=percent_mito))+
  scale_color_viridis(option = "magma")+
  theme_bw())
dev.off()
graphics.off()

png('../output/analyze/pIA/pIA_testingPCs_heatmap.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(DimHeatmap(data_so_filt1_DBF, dims = 1:15, cells = 500, balanced = TRUE, reduction = "pca"))
dev.off()
graphics.off()

png('../output/analyze/pIA/pIA_testingPCs_phase.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(DimPlot(object = data_so_filt1_DBF, reduction = "pca", group.by = "Phase",cols = c("#00AFBB", "#E7B800", "#FC4E07") ))
dev.off()
graphics.off()


#UMAP
png('../output/analyze/pIA/pIA_UMAP_basicmetrics.png',width=2000,height=2000)
par(mfrow=c(1,1))
plot1 <- FeaturePlot(data_so_filt1_DBF, reduction = "umap", features = "nCount_RNA",pt.size = c(5))+scale_color_viridis()
plot2 <- FeaturePlot(data_so_filt1_DBF, reduction = "umap", features = "nFeature_RNA",pt.size = c(5))+scale_color_viridis(option = "inferno")
plot3 <- FeaturePlot(data_so_filt1_DBF, reduction = "umap", features = "percent_mito",pt.size = c(5))+scale_color_viridis(option = "magma")
plot4 <- FeaturePlot(data_so_filt1_DBF, reduction = "umap", features = "percent_ribo",pt.size = c(5),)+scale_color_viridis(option = "mako")

print(ggarrange(plot1, plot2, plot3, plot4,
          ncol = 2, nrow = 2))
dev.off()
graphics.off()

png('../output/analyze/pIA/pIA_UMAP_phase.png',width=3000,height=1000)
par(mfrow=c(1,1))
print(DimPlot(data_so_filt1_DBF, reduction = "umap",group.by = "Phase", cols = c("#00AFBB", "#E7B800", "#FC4E07"), split.by = "Phase", pt.size=5))
dev.off()
graphics.off()

#caracterizing the 3 main clusters
#resolution = 0.2
#DEG analysis in between clusters
universe <- rownames(GetAssayData(object = data_so_filt1_DBF, assay = "RNA", layer = "counts"))
rs <- MatrixGenerics::rowSums2(GetAssayData(object = data_so_filt1_DBF, assay = "RNA", layer = "counts"))
table(rs > 100)
universe <- universe[rs > 100]

Idents(object = data_so_filt1_DBF) <- data_so_filt1_DBF$RNA_snn_res.0.2
markers <- FindAllMarkers(object = data_so_filt1_DBF,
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

cl_cols <- colorRampPalette(brewer.pal(8, name = "Set1"))(length(levels(data_so_filt1_DBF$RNA_snn_res.0.2)))

png('../output/analyze/pIA/TopMarkers_clusters_res0.2.png',width=2000,height=2000)
par(mfrow=c(1,1))
print(DoHeatmap(object = data_so_filt1_DBF, features = top_markers$gene, group.by = "RNA_snn_res.0.2", group.colors = cl_cols) + 
        NoLegend() + theme(text = element_text(size = 40)))
  
dev.off()
graphics.off()

### Projecting cluster `ntop` top genes onto the umap space
for(cl in levels(top_markers$cluster)){
  cat("Cluster:", cl, "\n")
  png(paste0('../output/analyze/pIA/TopMarkers_cluster_',cl,'_res0.2.png'),width=2000,height=2000)
  par(mfrow=c(1,1))
  print(
    FeaturePlot(
      object = data_so_filt1_DBF,
      features = top_markers$gene[top_markers$cluster == cl],
      min.cutoff = "q5", 
      order = T,
      cols = c("lightgrey", "hotpink"),
      ncol = 4))
  dev.off()
  graphics.off()
}


#Cheking ADARB1 and DHX37 expression
png('../output/analyze/pIA/ADARB1orDHX37.png',width=2000,height=1000)
par(mfrow=c(1,1))
plot1 <- FeaturePlot(
    object = data_so_filt1_DBF,
    features = c("ADARB1"),
    min.cutoff = "q5", 
    order = T,
    cols = c("lightgrey", "firebrick1"),pt.size=5)
plot2 <- FeaturePlot(
  object = data_so_filt1_DBF,
  features = c("DHX37"),
  min.cutoff = "q5", 
  order = T,
  cols = c("lightgrey", "lightseagreen"),pt.size=5)
print(ggarrange(plot1, plot2,
                ncol = 2,nrow=1))
dev.off()
graphics.off()