
#testing different integration of pIA and WT
library(Seurat)
library(ggplot2)
library(ggExtra)
library(grid)
library(RColorBrewer)
library(ggsci)
library(patchwork)
library(viridis)
library(ggpubr)
library(tidyr)
library(glmGamPoi)



#fusion data and additional QC
load("../output/step2/pIA/data_so_pIA_filt1_DBF.Rdata")
cell_names <- paste("pIA",colnames(data_so_filt1_DBF),sep="_")
pIA <- RenameCells(data_so_filt1_DBF, new.names = cell_names)

load("../output/step2/WT/data_so_WT_filt1_DBF.Rdata")
cell_names <- paste("WT",colnames(data_so_filt1_DBF),sep="_")
WT <- RenameCells(data_so_filt1_DBF, new.names = cell_names)

load("../output/step2/674/data_so_674_filt1_DBF.Rdata")
cell_names <- paste("R674Q",colnames(data_so_filt1_DBF),sep="_")
R674Q <- RenameCells(data_so_filt1_DBF, new.names = cell_names)


#fusion of cells expressing ADARB1 or DHX37
pIA_filter <- subset(x = pIA, subset = (ADARB1 > 0 | DHX37 > 0))
WT_filter <- subset(x = WT, subset = (ADARB1 > 0 | DHX37 > 0))
R674Q_filter <- subset(x = R674Q, subset = (ADARB1 > 0 | DHX37 > 0))

data.combined1 <- merge(x=pIA_filter, y = WT_filter)
data.combined <- merge(x=data.combined1, y = R674Q_filter)

reS <- c(.2,.4,.6,.8)
myDims <- 1:20
data.combined <- SCTransform(object = data.combined, 
                             assay = "RNA",
                             vars.to.regress = c("S.Score",  "G2M.Score"))
data.combined <- RunPCA(object = data.combined, 
                        npcs = 50, 
                        assay = "SCT")
data.combined <- RunUMAP(object = data.combined, 
                         dims = myDims, 
                         reduction = "pca", 
                         reduction.name = "umap")

data.integrated <- IntegrateLayers(object = data.combined, 
                                   orig.reduction = "pca",
                                   method = RPCAIntegration, 
                                   new.reduction = "integrated.rpca", 
                                   normalization.method = "SCT")
data.integrated[["RNA"]] <- JoinLayers(data.integrated[["RNA"]])

#Visualization after integration
data.integrated <- FindNeighbors(data.integrated, reduction = "integrated.rpca", dims = myDims)
data.integrated <- FindClusters(data.integrated, resolution = reS)
data.integrated <- RunUMAP(data.integrated, dims = myDims, reduction = "integrated.rpca",reduction.name = "umap_rpca")

data.integrated@meta.data$cell <- rownames(data.integrated@meta.data)
data.integrated@meta.data <- separate(data.integrated@meta.data,col=cell,
                                      into=c("sample","cell"),sep="_")

sample_cols <- c("firebrick3", "dodgerblue2","gold")
rpca_corr <- DimPlot(object = data.integrated, group.by = "sample", 
                     reduction = "umap_rpca", 
                     cols = sample_cols,pt.size = 5,split.by="sample")+
  ggtitle("rPCA Integration")+
  theme(plot.title = element_text(face = "bold", hjust = .5))+
  NoAxes()+
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .1)+
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .1)
png('../output/integration/pIA_WT_674/dhx37_adarb1/integration_UMAP_condition_split.png',width=3000,height=1000)
par(mfrow=c(1,1))
print(rpca_corr)
dev.off()
graphics.off()
rpca_corr <- DimPlot(object = data.integrated, group.by = "sample", 
                     reduction = "umap_rpca", 
                     cols = sample_cols,pt.size = 3)+
  ggtitle("rPCA Integration")+
  theme(plot.title = element_text(face = "bold", hjust = .5))+
  NoAxes()+
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .1)+
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .1)
png('../output/integration/pIA_WT_674/dhx37_adarb1/integration_UMAP_condition.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(rpca_corr)
dev.off()
graphics.off()

png('../output/integration/pIA_WT_674/dhx37_adarb1/UMAP_basic_metrics.png',width=2000,height=2000)
plt1 <- FeaturePlot(data.integrated, reduction = "umap_rpca", 
                    features = "nCount_RNA",pt.size=5)+scale_color_viridis()
plt2 <- FeaturePlot(data.integrated, reduction = "umap_rpca", 
                    features = "nFeature_RNA",pt.size=5)+scale_color_viridis(option = "inferno")
plt3 <- FeaturePlot(data.integrated, reduction = "umap_rpca", 
                    features = "percent_mito",pt.size=5)+scale_color_viridis(option = "magma")
plt4 <- FeaturePlot(data.integrated, reduction = "umap_rpca", 
                    features = "percent_ribo",pt.size=5)+scale_color_viridis(option = "mako")
ggarrange(plt1, plt2, plt3, plt4,
          ncol = 2, nrow = 2)
dev.off()
graphics.off()

png('../output/integration/pIA_WT_674/dhx37_adarb1/UMAP_phase.png',width=1000,height=1000)
par(mfrow=c(1,1))
print(DimPlot(data.integrated, reduction = "umap_rpca",group.by = "Phase", 
        cols = c("#00AFBB", "#E7B800", "#FC4E07"),pt.size=5))
dev.off()
graphics.off()

#Cheking ADARB1 and DHX37 expression
png('../output/integration/pIA_WT_674/dhx37_adarb1/ADARB1orDHX37.png',width=2000,height=1000)
par(mfrow=c(1,1))
plot1 <- FeaturePlot(
  object = data.integrated,
  features = c("ADARB1"),
  min.cutoff = "q5", 
  order = T,
  reduction = "umap_rpca",
  cols = c("lightgrey", "firebrick1"),pt.size=5)
plot2 <- FeaturePlot(
  object = data.integrated,
  features = c("DHX37"),
  min.cutoff = "q5", 
  order = T,
  reduction = "umap_rpca",
  cols = c("lightgrey", "lightseagreen"),pt.size=5)
print(ggarrange(plot1, plot2,
                ncol = 2,nrow=1))
dev.off()
graphics.off()

data.pos <- subset(x = data.integrated, subset = (ADARB1 > 0 | DHX37 > 0))
data.neg <- subset(x = data.integrated, subset = (ADARB1 == 0 & DHX37 == 0))
data.integrated@meta.data$transfected.cells <- ifelse(colnames(data.integrated) %in% colnames(data.pos), "transfected_cells", "untransfected_cells")

png('../output/integration/pIA_WT_674/dhx37_adarb1/positive_cells.png',width=3000,height=1000)
par(mfrow=c(1,1))
DimPlot(data.integrated, reduction = "umap_rpca",group.by = "transfected.cells", 
        cols = c("limegreen", "gray35"),split.by="sample",pt.size=5)
dev.off()
graphics.off()

save(data.integrated, file = "../output/integration/pIA_WT_674/dhx37_adarb1/data.integrated.pIA_WT_674.Rdata")
