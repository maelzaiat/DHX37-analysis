library(Seurat)
library(DESeq2)


load("../output/integration/pIA_WT_674/dhx37_adarb1/cluster_characterization/res0.8/data.integrated.pIA_WT_674.Rdata")

pseudo_data <- AggregateExpression(data.integrated, assays = "RNA", return.seurat = T, group.by = c("sample", "snn_rpca_res.0.8"))
head(pseudo_data)
Cells(pseudo_data)
pseudo_data$cond.cluster <- paste(pseudo_data$sample, pseudo_data$snn_rpca_res.0.8, sep = "_")


Idents(pseudo_data) <- "sample"
#focusing on cluster expressing adar or DHX37 = cluster 6
bulk.de.PIAvsWT <- FindMarkers(object = pseudo_data, 
                            ident.1 = "pIA", 
                            ident.2 = "WT",
                            test.use = "DESeq2")
bulk.de.PIAvsWT$Gene <- rownames(bulk.de.PIAvsWT)
write.table(bulk.de.PIAvsWT, "../output/pseudobulk/bulk.de.PIAvsWT.txt",col.names = T, row.names = F, sep=";", quote=F)

bulk.de.PIAvs674 <- FindMarkers(object = pseudo_data, 
                               ident.1 = "pIA", 
                               ident.2 = "R674Q",
                               test.use = "DESeq2")
bulk.de.PIAvs674$Gene <- rownames(bulk.de.PIAvs674)
write.table(bulk.de.PIAvs674, "../output/pseudobulk/bulk.de.PIAvs674.txt",col.names = T, row.names = F, sep=";", quote=F)

bulk.de.WTvs674 <- FindMarkers(object = pseudo_data, 
                                ident.1 = "WT", 
                                ident.2 = "R674Q",
                                test.use = "DESeq2")
bulk.de.WTvs674$Gene <- rownames(bulk.de.WTvs674)
write.table(bulk.de.PIAvs674, "../output/pseudobulk/bulk.de.WTvs674.txt",col.names = T, row.names = F, sep=";", quote=F)
