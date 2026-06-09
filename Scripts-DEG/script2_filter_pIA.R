

#filter data of pIA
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
library(DoubletFinder)
library(viridis)
library(ggpubr)
library(scDblFinder)

#load data from script1
load(file = "../../202407/output/step1/data_so_pIA.Rdata")

### nGenes~nUMIs scatter plots
png('../output/step2/pIA/nGenes_nUMI_pIA_outliers.png',width=1000,height=1000)
par(mfrow=c(1,1))
p_nUMI_nGenes <- ggplot(data_so@meta.data,aes(x = nCount_RNA, y = nFeature_RNA, color = outlier))+
  geom_point(alpha = .6, size = .5)+
  theme_minimal()+
  stat_smooth()+
  geom_rug()+
  scale_color_brewer(palette = "Dark2")+
  theme(legend.position = "bottom")
ggMarginal(p_nUMI_nGenes, type = "density")
dev.off()
graphics.off()

png('../output/step2/pIA/nGenes_nUMI_pIA_outliers_zoom.png',width=1000,height=1000)
par(mfrow=c(1,1))
ggplot(data_so@meta.data[data_so@meta.data$nCount_RNA<=2.5e3,],aes(x = nCount_RNA, y = nFeature_RNA, color = outlier))+
  geom_point(alpha = .6, size = .5)+
  theme_minimal()+
  scale_color_brewer(palette = "Dark2")+
  xlim(c(0,1e4))+
  scale_x_continuous(breaks = seq(from = 0, to = 1e4, by = 1e3),labels = seq(from = 0, to = 1e4, by = 1e3))+
  theme(panel.grid.minor = element_blank())
dev.off()
graphics.off()

png('../output/step2/pIA/nGenes_nUMI_pIA_mito_zoom.png',width=1000,height=1000)
par(mfrow=c(1,1))
percent_mito_cl_cols <- c("green1", "blue1", "orange1","red1")
ggplot(data_so@meta.data[data_so@meta.data$nCount_RNA<=2.5e3,],aes(x = nCount_RNA, y = nFeature_RNA, color = percent_mito_cl))+
  geom_point(alpha = .6, size = .5)+
  theme_minimal()+
  scale_color_manual(values = percent_mito_cl_cols)+
  xlim(c(0,1e4))+
  scale_x_continuous(breaks = seq(from = 0, to = 1e4, by = 1e3),labels = seq(from = 0, to = 1e4, by = 1e3))+
  theme(panel.grid.minor = element_blank())
dev.off()
graphics.off()


###Setting thresholds
minGenes <- 400
minUMIs <- 750
minmito <- 0
maxmito <- 10 #or 5 ?
maxGenes <- max(data_so$nFeature_RNA)
maxUMIs <- 1e4

### percentage mito ~ nUMIS scatter plot

mito_viol <- ggplot(data_so@meta.data, aes(x = "", y = percent_mito))+
  geom_jitter(alpha = .5, height = 0, width = .5, size = .5)+
  geom_violin( fill = NA, color = "indianred")+
  geom_boxplot(width = .25, outlier.colour = "orange", outlier.size = .2)+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  xlab("")


p_mito_umi <- ggplot(data_so@meta.data, aes(x = nCount_RNA, y = percent_mito, color = percent_mito))+
  geom_point(alpha = .5, size = .5)+
  scale_colour_viridis_b()+
  geom_vline(xintercept = c(minUMIs, maxUMIs), linetype = "dashed")+
  geom_hline(yintercept = c(5,10), linetype = "dashed")+
  guides(color = "none")

png('../output/step2/pIA/mito_pIA.png',width=1000,height=1000)
par(mfrow=c(1,1))
mito_viol + (mito_viol+ylim(c(0,20))) + p_mito_umi + plot_layout(widths = c(1,1,10))
dev.off()
graphics.off()

table(data_so$nCount_RNA > minUMIs & data_so$nCount_RNA < maxUMIs)
table(data_so$nFeature_RNA > minGenes & data_so$nFeature_RNA < maxGenes)
table(data_so$percent_mito > minmito & data_so$percent_mito < maxmito)

table(
  (data_so$nCount_RNA > minUMIs & data_so$nCount_RNA < maxUMIs) &
    (data_so$nFeature_RNA > minGenes & data_so$nFeature_RNA < maxGenes) &
    (data_so$percent_mito > minmito & data_so$percent_mito < maxmito)
)

### Subsetting seurat object

data_so_filt1 <- subset(data_so, 
                        subset = (nCount_RNA > minUMIs & nCount_RNA < maxUMIs) &
                          (nFeature_RNA > minGenes & nFeature_RNA < maxGenes) &
                          (percent_mito > minmito & percent_mito < maxmito))
cat("Number of cells removed:", ncol(data_so) - ncol(data_so_filt1))


### Find doublets
data_so_filt1 <- NormalizeData(data_so_filt1)
data_so_filt1 <- FindVariableFeatures(data_so_filt1, selection.method = "vst", nfeatures = 2000)
data_so_filt1 <- ScaleData(data_so_filt1,vars.to.regress = c("S.Score",  "G2M.Score"))
data_so_filt1 <- RunPCA(data_so_filt1)
data_so_filt1 <- RunUMAP(data_so_filt1, dims = 1:10)

png('../output/step2/pIA/clusters_phase.png',width=1000,height=1000)
par(mfrow=c(1,1))
DimPlot(data_so_filt1, reduction = "umap",
        group.by = "Phase", cols = c("#00AFBB", "#E7B800", "#FC4E07"))
dev.off()
graphics.off()
png('../output/step2/pIA/UMAP_basic_metrics.png',width=2000,height=2000)
plt1 <- FeaturePlot(data_so_filt1, reduction = "umap", 
                    features = "nCount_RNA")+scale_color_viridis()
plt2 <- FeaturePlot(data_so_filt1, reduction = "umap", 
                    features = "nFeature_RNA")+scale_color_viridis(option = "inferno")
plt3 <- FeaturePlot(data_so_filt1, reduction = "umap", 
                    features = "percent_mito")+scale_color_viridis(option = "magma")
plt4 <- FeaturePlot(data_so_filt1, reduction = "umap", 
                    features = "percent_ribo")+scale_color_viridis(option = "mako")
print(ggarrange(plt1, plt2, plt3, plt4,
          ncol = 2, nrow = 2))
dev.off()
graphics.off()

reS <- seq(from = .1, to = 1, by = .1)
myDims <- 1:10
data_so_filt1 <- FindNeighbors(object = data_so_filt1, 
                               dims = myDims, )
data_so_filt1 <- FindClusters(object = data_so_filt1, 
                              resolution = reS)

for(g.b in grep("^RNA_snn_res.", colnames(data_so_filt1@meta.data), value = TRUE)){
  cl_col <- colorRampPalette(brewer.pal(8, name = "Set1"))(length(levels(data_so_filt1@meta.data[[g.b]])))
  png(paste0("../output/step2/pIA/cluster_projected_",g.b,".png"),width=1000,height=1000)
  par(mfrow=c(1,1))
  print(DimPlot(object = data_so_filt1, 
          reduction = "umap", 
          group.by = g.b, 
          label = TRUE, 
          cols = cl_col))
  dev.off()
  graphics.off()
  
  png(paste0("../output/step2/pIA/basic_metrics_",g.b,".png"),width=1000,height=1000)
  par(mfrow=c(1,1))
  print(VlnPlot(object = data_so_filt1, features = c("nCount_RNA", "nFeature_RNA", "percent_mito", "percent_ribo"),
          group.by = g.b, 
          cols = cl_col,
          ncol = 2,
          pt.size = 0))
  dev.off()
  graphics.off()
}

cnt_matrix <- as.SingleCellExperiment(data_so_filt1, assay = "RNA")
class_scDbl <- scDblFinder(cnt_matrix)
table(truth=class_scDbl@colData$RNA_snn_res.0.1, call=class_scDbl$scDblFinder.class)
table(truth=class_scDbl@colData$RNA_snn_res.0.2, call=class_scDbl$scDblFinder.class)

data_so_filt1$scdblfinder.class <- class_scDbl$scDblFinder.class

png('../output/step2/pIA/clusters_doublets_scDblFinder.png',width=1000,height=1000)
par(mfrow=c(1,1))
DimPlot(data_so_filt1, reduction = "umap",
              group.by = "scdblfinder.class", cols = c("black", "red"),pt.size=2)
dev.off()
graphics.off()


#saving filtered data
save(data_so_filt1, file = "../output/step2/pIA/data_so_pIA_filt1.Rdata")

data_so_filt1_DBF <- subset(data_so_filt1, scdblfinder.class=="singlet")
dim(data_so_filt1)
dim(data_so_filt1_DBF)
save(data_so_filt1_DBF, file = "../output/step2/pIA/data_so_pIA_filt1_DBF.Rdata")
