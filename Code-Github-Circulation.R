##WGCNA
#Figure 1B, Figure S2
getwd()
setwd('D:/R')
install.packages('tidyverse')
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("GEOquery")
BiocManager::install(c('Matrix','mgcv'))
s
library(GEOquery)
library(dplyr)
gset <- getGEO('GSE51483',destdir = '.',getGPL = F)
gset <- gset[[1]]
pdata <- pData(gset)
group_list <- c(rep('Mouse E8.5 whole heart tissue',3),rep('Mouse E9.5 left ventricle tissue',3),
                rep('Mouse E9.5 right ventricle tissue',3),rep('Mouse E12.5 left ventricle tissue',3),
                rep('Mouse E12.5 right ventricle tissue',3),rep('Mouse E14.5 left ventricle tissue',3),
                rep('Mouse E14.5 right ventricle tissue',3),rep('Mouse E18.5 left ventricle tissue',3),
                rep('Mouse E18.5 right ventricle tissue',3),rep('Mouse left ventricle tissue at 3 days after birth',3),
                rep('Mouse right ventricle tissue at 3 days after birth',3),rep('Adult mouse left ventricle tissue',3),
                rep('Adult mouse right ventricle tissue',3))
group_list <- factor(group_list)
exprSet <- exprs(gset)
boxplot(exprSet[,-c(1:6)],outline=FALSE,notch=T,col=group_list,las=2,
        border='gray71',cex.axis=0.75)
library(limma)
exprSet <- normalizeBetweenArrays(exprSet)
boxplot(exprSet[,-c(1:6)],outline=FALSE,notch=T,col=group_list,las=2,
        border='gray71',cex.axis=0.75)
exprSet <- as.data.frame(exprSet)[,-seq(1,6)]
ex <- exprSet
qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) { ex[which(ex <= 0)] <- NaN
exprSet <- log2(ex)
print("log2 transform finished")}else{print("log2 transform not needed")}
install.packages('WGCNA')
library(WGCNA)
BiocManager::install('GO.db')
n
BiocManager::install('impute')
n
BiocManager::install('preprocessCore')
n
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
library(readxl)
expro <- read.csv(file = 'GSE51483-normal.csv')
mRNA <- expro[,-1]
rownames(mRNA) <- expro$X
expro <- mRNA
m.vars <- apply(expro,1,var)
head(m.vars)
expro.upper <- expro[which(m.vars>quantile(m.vars, probs = seq(0, 1, 0.25))[4]),]
dim(expro.upper)
write.csv(expro.upper,file = 'var-top25%.csv')
datExpr <- as.data.frame(t(expro.upper))
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)
gsg <- goodSamplesGenes(datExpr = datExpr,verbose = 3)
gsg$allOK
sampleTree <- hclust(dist(datExpr),method = 'average')
plot(sampleTree, main = "Sample clustering to detect outliers"
     , sub="", xlab="",cex.axis = 1)
samples <- read.csv('phenotype.txt',sep = '\t',row.names = 1)
powers <- c(c(1:10),seq(from=12,to=20,by=2))
sft <- pickSoftThreshold(datExpr,powerVector = powers,verbose = 5)
par(mfrow = c(1,2))
cex1=0.9
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=0.90,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
sft$powerEstimate
net <- blockwiseModules(datExpr, power = 12, maxBlockSize = 6000,
                        TOMType = "unsigned", minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        saveTOMs = TRUE,
                        saveTOMFileBase = "AS-green-FPKM-TOM",
                        verbose = 3)
table(net$colors)
mergedColors = labels2colors(net$colors)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],"Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
table(moduleColors)
MEs = net$MEs
geneTree = net$dendrograms[[1]]
save(MEs, moduleLabels, moduleColors, geneTree,
     file = "AS-green-FPKM-02-networkConstruction-auto.RData")
moduleLabelsAutomatic = net$colors
moduleColorsAutomatic = labels2colors(moduleLabelsAutomatic)
moduleColorsWW = moduleColorsAutomatic
MEs0 = moduleEigengenes(datExpr, moduleColorsWW)$eigengenes
MEsWW = orderMEs(MEs0)
modTraitCor <- cor(MEsWW,samples,use = 'p')
colnames(MEsWW)
modlues=MEsWW
modTraitP = corPvalueStudent(modTraitCor, nSamples)
sizeGrWindow(10,6)
textMatrix = paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
dim(textMatrix) = dim(modTraitCor)
par(mar = c(8, 8.5, 3, 3))
labeledHeatmap(Matrix = modTraitCor, xLabels = colnames(samples), yLabels = names(MEsWW), cex.lab = 0.5,  yColorWidth=0.01, 
               xColorWidth = 0.03,
               ySymbols = colnames(modlues), colorLabels = FALSE, colors = blueWhiteRed(50), 
               textMatrix = textMatrix, setStdMargins = FALSE, cex.text = 0.5, zlim = c(-1,1)
               , main = paste("Module-trait relationships"))
lnames <- load(file = '.RData')
TOM <- TOMsimilarityFromExpr(datExpr,power = 12)
modules <- c('black','brown','green')
modules <- c('grey','pink','red','yellow')
modules <- c('blue')
modules <- c('turquoise')
probes = names(datExpr)
inModule = is.finite(match(moduleColors, modules))
modProbes = probes[inModule]
modTOM = TOM[inModule, inModule]
dimnames(modTOM) = list(modProbes, modProbes)
cyt = exportNetworkToCytoscape(modTOM,
                               edgeFile = paste("AS-green-FPKM-One-step-CytoscapeInput-edges-", paste(modules, collapse="-"), ".txt", sep=""),
                               nodeFile = paste("AS-green-FPKM-One-step-CytoscapeInput-nodes-", paste(modules, collapse="-"), ".txt", sep=""),
                               weighted = TRUE,
                               threshold = 0.02,
                               nodeNames = modProbes,                               
                               nodeAttr = moduleColors[inModule])
dissTOM = 1-TOMsimilarityFromExpr(datExpr, power = 12)
plotTOM = dissTOM^7
diag(plotTOM) = NA
sizeGrWindow(9,9)
TOMplot(plotTOM, geneTree, moduleColors, main = "Network heatmap plot, all genes")

##Mfuzz
#Figure 1D, Figure S3B
setwd('D:\\R')
BiocManager::install('Mfuzz')
getwd()
a
library(Mfuzz)
data <- read.delim('P1728.txt',row.names = 1,check.names = FALSE)
data <- as.matrix(data)
mfuzz_class <- new('ExpressionSet',exprs = data)
mfuzz_class <- filter.NA(mfuzz_class,thres = 0.25)
mfuzz_class <- fill.NA(mfuzz_class, mode = 'mean')
mfuzz_class <- filter.std(mfuzz_class, min.std = 0)
mfuzz_class <- standardise(mfuzz_class)
wss <- (nrow(data)-1) * sum(apply(data, 2, var))
for (i in 2:20) {
  wss[i] <- kmeans(data, centers=i,iter.max=100,  nstart=25)$tot.withinss
}
plot(1:20, wss, type="b", xlab="Number of Clusters", ylab="Within groups sum of squares")
cluster_num <- 10
mfuzz_cluster <- mfuzz(mfuzz_class, c = cluster_num, m = mestimate(mfuzz_class))
mfuzz.plot2(mfuzz_class, cl = mfuzz_cluster, mfrow = c(2, 5), centre = TRUE, x11=F, centre.lwd = 0.2)
mfuzz_cluster$size
gene_cluster <- mfuzz_cluster$cluster
gene_cluster <- cbind(data[names(gene_cluster), ], gene_cluster)
write.csv(gene_cluster, 'cluster-mfuzz.csv')

##single cell RNA-Seq
#Figure S6F, S6G (HiPSC-CM)
heart <- Read10X(data.dir = 'hips')
hips <- CreateSeuratObject(counts = heart)
hips[['percent.mt']] <- PercentageFeatureSet(hips,pattern = '^MT-')
VlnPlot(hips, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
hips <- subset(hips, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 10)
hips <- NormalizeData(hips, normalization.method = "LogNormalize", scale.factor = 10000)
hips <- FindVariableFeatures(hips, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(hips)
hips <- ScaleData(hips, features = all.genes)
hips <- RunPCA(hips, features = VariableFeatures(object = hips))
ElbowPlot(hips)
hips <- FindNeighbors(hips, dims = 1:20)
hips <- FindClusters(hips, resolution = 0.2)
table(hips@meta.data$seurat_clusters)
hips <- RunUMAP(hips, dims = 1:20)
DimPlot(hips, reduction = "umap")
VlnPlot(hips,features = c('CDC20','SPG20','AURKB','CDK1','PCNA','CDC6'))
FeaturePlot(hips,features = c('CDC20','SPG20','AURKB','CDK1','PCNA','CDC6'))
cluster.markers <- FindAllMarkers(hips, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(cluster.markers,file = 'cluster0-4.csv')
library(dplyr)
top10.markers <- cluster.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(hips, features = top10.markers$gene)
cluster0.markers <- FindMarkers(hips, ident.1 = 0, ident.2 = 1, only.pos = TRUE, min.pct = 0.25)
cluster0.markers2 <- FindMarkers(hips, ident.1 = 1, ident.2 = 0, only.pos = TRUE, min.pct = 0.25)

#Figure S6A, S6C (P1/8 Sham/MI)
dir=c('P1ShamD1','P1MID1','P8ShamD1','P8MID1')
names(dir) <- c('P1ShamD1','P1MID1','P8ShamD1','P8MID1')
scRNAlist <- list()
for(i in 1:length(dir)){
  counts <- Read10X(data.dir = dir[i])
  scRNAlist[[i]] <- CreateSeuratObject(counts, min.cells=1)
}
for (i in 1:length(scRNAlist)) {
  scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
  scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]], selection.method = "vst",nfeatures = 2000)
}
features <- SelectIntegrationFeatures(object.list = scRNAlist)
heart.anchors <- FindIntegrationAnchors(object.list = scRNAlist,anchor.features = features)
scheart <- IntegrateData(anchorset = heart.anchors)
dim(scheart)
head(scheart@assays)
DefaultAssay(scheart) <- 'RNA'
scheart <- subset(scheart, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 30)
scheart <- ScaleData(scheart,verbose = FALSE)
scheart <- RunPCA(scheart,npcs = 30,verbose = FALSE)
scheart <- RunUMAP(scheart,reduction = 'pca',dims = 1:30)
scheart <- FindNeighbors(scheart,reduction = 'pca',dims = 1:30)
scheart <- FindClusters(scheart,resolution = 0.1)
table(scheart@meta.data$seurat_clusters)
DimPlot(scheart,reduction = 'umap',label = TRUE,repel = TRUE)
DefaultAssay(scheart) <- 'RNA'
FeaturePlot(scheart,features = c('Myh6'))
new.cluster.ids <- c('CM','','CM','','','CM','', '','CM')
names(new.cluster.ids) <- levels(scheart)
scheart <- RenameIdents(scheart,new.cluster.ids)
DimPlot(scheart,reduction = 'umap',label = TRUE,repel = TRUE)
Cells.sub <- subset(scheart, idents='CM')
dim(Cells.sub)
single_CM <- NormalizeData(Cells.sub, normalization.method = "LogNormalize", scale.factor = 10000)
single_CM <- FindVariableFeatures(single_CM, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(single_CM)
single_CM <- ScaleData(single_CM, features = all.genes)
single_CM <- RunPCA(single_CM, features = VariableFeatures(object = single_CM))
ElbowPlot(single_CM)
single_CM <- FindNeighbors(single_CM, dims = 1:10) 
single_CM <- FindClusters(single_CM, resolution = 0.15)
table(single_CM@meta.data$seurat_clusters) 
single_CM <- RunUMAP(single_CM, dims = 1:10)
DimPlot(single_CM, reduction = "umap")
FeaturePlot(single_CM,features = 'Myh6')
new.cluster.ids2 <- c('CM1','CM2','CM3','CM4','CM5')
names(new.cluster.ids2) <- levels(single_CM)
single_CM <- RenameIdents(single_CM,new.cluster.ids2)
DimPlot(single_CM,reduction = 'umap',label = TRUE,repel = TRUE)
DimPlot(single_CM,reduction = 'umap',group.by = 'orig.ident')
table(Idents(single_CM),single_CM@meta.data$orig.ident) 
FeaturePlot(single_CM,features = c('Cdk1','Top2a','Cdc20','Kif11'))
CM.markers <- FindAllMarkers(single_CM, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(CM.markers,file = 'five cluster markers.csv')
library(dplyr)
top10.markers <- CM.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(single_CM, features = top10.markers$gene)
CM.marker5_1 <- FindMarkers(single_CM, ident.1 = 'CM5', ident.2 = 'CM1', min.pct = 0.25, only.pos = FALSE)
write.csv(CM.marker5_1,file = 'CM5 vs CM1.csv')
CM.marker5_1_2 <- FindMarkers(single_CM, ident.1 = 'CM5', ident.2 = 'CM1', min.pct = 0.25, only.pos = TRUE)
write.csv(CM.marker5_1,file = 'CM5 vs CM1_only pos true.csv')
CM.marker1 <- FindMarkers(single_CM, ident.1 = 'CM1', ident.2 = 'CM5', min.pct = 0.25, only.pos = TRUE)
write.csv(CM.marker1,file = 'CM1 vs CM5.csv')
CM.marker2 <- FindMarkers(single_CM, ident.1 = 'CM5', ident.2 = 'CM2', min.pct = 0.25, only.pos = TRUE)
write.csv(CM.marker2,file = 'CM5 vs CM2.csv')
CM.marker2_2 <- FindMarkers(single_CM, ident.1 = 'CM2', ident.2 = 'CM5', min.pct = 0.25, only.pos = TRUE)
write.csv(CM.marker2_2,file = 'CM2 vs CM5.csv')

#Aurkb-tdtomato mice
dir=c('D1negetive','D1positive','D3negetive','D3positive')
names(dir) <- c('D1negetive','D1positive','D3negetive','D3positive')
scRNAlist <- list()
for(i in 1:length(dir)){
  counts <- Read10X(data.dir = dir[i])
  scRNAlist[[i]] <- CreateSeuratObject(counts, min.cells=1)
}
for (i in 1:length(scRNAlist)) {
  scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
  scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]], selection.method = "vst",nfeatures = 2000)
}
features <- SelectIntegrationFeatures(object.list = scRNAlist)
heart.anchors <- FindIntegrationAnchors(object.list = scRNAlist,anchor.features = features)
scheart <- IntegrateData(anchorset = heart.anchors)
DefaultAssay(scheart) <- 'RNA'
dim(scheart)
library(scDblFinder)
library(scDblFinder)
library(scDblFinder)
library(ggplot2)
library(patchwork)
library(dplyr)
scheart[["percent.mt"]] <- PercentageFeatureSet(scheart, pattern = "^mt-")
VlnPlot(scheart, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)
FeatureScatter(scheart, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
cell_rank <- rank(-scheart$nCount_RNA)
ggplot(data.frame(Rank = cell_rank, nCount_RNA = scheart$nCount_RNA), aes(x = Rank, y = nCount_RNA)) +geom_point(size = 0.5, alpha = 0.5)
nfeature_threshold_high <- quantile(scheart$nFeature_RNA, probs = 0.99)
min_genes <- 200             
max_mt_percent <- 30 
scheart[["qc_status"]] <- "Pass"
scheart$qc_status[scheart$nFeature_RNA < min_genes] <- "Low_genes"
scheart$qc_status[scheart$nFeature_RNA > nfeature_threshold_high] <- "High_genes"
scheart$qc_status[scheart$percent.mt > max_mt_percent] <- "High_MT"
qc_stats <- table(scheart$qc_status)
for (metric in names(qc_stats)) {
  cat(metric, ":", qc_stats[metric], "cells (", 
      round(100 * qc_stats[metric]/ncol(scheart), 2), "%)\n")
}
scheart_filtered <- subset(scheart, subset = qc_status == "Pass")
VlnPlot(scheart, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0)
VlnPlot(scheart_filtered, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0)
FeatureScatter(scheart, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
FeatureScatter(scheart_filtered, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") 
qc_summary_df <- data.frame(
  Status = names(qc_stats),
  Count = as.numeric(qc_stats),
  Percentage = round(100 * as.numeric(qc_stats)/ncol(scheart), 2)
)
qc_summary_df <- qc_summary_df[order(qc_summary_df$Count, decreasing = TRUE), ]
ggplot(qc_summary_df, aes(x = reorder(Status, -Count), y = Count, fill = Status)) +
  geom_bar(stat = "identity")+theme_minimal()
saveRDS(scheart_filtered,file = 'scheart_aurkb-QC.rds')
scheart_filtered <- NormalizeData(scheart_filtered, 
                                  normalization.method = "LogNormalize", 
                                  scale.factor = 10000)
scheart_filtered <- FindVariableFeatures(scheart_filtered,selection.method = "vst", nfeatures = 2000)
scheart_filtered <- ScaleData(scheart_filtered,features = rownames(scheart_filtered))
sce <- as.SingleCellExperiment(scheart_filtered)
sce <- scDblFinder(sce)
scheart_filtered$scDblFinder.class <- sce$scDblFinder.class
scheart_filtered$scDblFinder.score <- sce$scDblFinder.score
doublet_stats <- table(scheart_filtered$scDblFinder.class)
scheart_final <- subset(scheart_filtered, subset = scDblFinder.class == "singlet")
ggplot(data.frame(Score = scheart_filtered$scDblFinder.score), 
       aes(x = Score)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "black")
library(clustree)
library(ggpubr)
scheart_final <- readRDS("scheart_quality_filtered.rds")
scheart_final$group <- ifelse(grepl("negetive", scheart_final$orig.ident, ignore.case = TRUE), 
                              "negetive", "positive")
scheart_final$timepoint <- ifelse(grepl("D1", scheart_final$orig.ident), "D1", "D3")
scheart_final$sample_group <- paste0(scheart_final$timepoint, "_", scheart_final$group)
group_table <- table(Group = scheart_final$group, Timepoint = scheart_final$timepoint)
group_data <- as.data.frame(table(Group = scheart_final$group, Timepoint = scheart_final$timepoint))
colnames(group_data) <- c("Group", "Timepoint", "Count")=
ggplot(group_data, aes(x = Timepoint, y = Count, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge", color = "black") +
  geom_text(aes(label = Count), position = position_dodge(width = 0.9), vjust = -0.5) +
  scale_fill_manual(values = c("negetive" = "blue", "positive" = "red"))+theme_minimal()
scheart_final <- NormalizeData(scheart_final, 
                               normalization.method = "LogNormalize", 
                               scale.factor = 10000)
scheart_final <- FindVariableFeatures(scheart_final, 
                                      selection.method = "vst", 
                                      nfeatures = 2000)
top10 <- head(VariableFeatures(scheart_final), 10)
var_plot <- VariableFeaturePlot(scheart_final)
var_plot <- LabelPoints(plot = var_plot, points = top10, repel = TRUE)
all_genes <- rownames(scheart_final)
scheart_final <- ScaleData(scheart_final, features = all_genes)
scheart_final <- RunPCA(scheart_final, features = VariableFeatures(object = scheart_final))
pca_plots <- list()
ElbowPlot(scheart_final, ndims = 50)
DimHeatmap(scheart_final, dims = 1:9, cells = 500, balanced = TRUE)
pct <- scheart_final[["pca"]]@stdev / sum(scheart_final[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
pcs <- min(co1, co2, 50) 
scheart_final <- FindNeighbors(scheart_final, dims = 1:pcs)
test_resolutions <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5)
scheart_final <- FindClusters(scheart_final, resolution = test_resolutions, verbose = FALSE)
clustree_plot <- clustree(scheart_final, prefix = "RNA_snn_res.")
chosen_resolution <- 0.1
scheart_final <- FindClusters(scheart_final, resolution = chosen_resolution, verbose = TRUE)
scheart_final <- RunUMAP(scheart_final, dims = 1:pcs, verbose = FALSE)
DimPlot(scheart_final, reduction = "umap", label = TRUE, label.size = 4, pt.size = 0.5)
cluster_counts <- table(Idents(scheart_final))
FeaturePlot(scheart_final,features = c("Myh6",'Tnnt2'))
scheart_final$celltypes <- recode(scheart_final$RNA_snn_res.0.1,'0'='Cardiomyocytes',
                                  '1'='Cardiomyocytes','7'='Cardiomyocytes')
table(scheart_final$celltypes)
cardiomyocytes <- subset(scheart_final, subset = celltypes == "Cardiomyocytes")
Idents(cardiomyocytes) <- "group"
cm_de_genes <- FindMarkers(cardiomyocytes,
                           ident.1 = "positive",  
                           ident.2 = "negetive",  
                           min.pct = 0.1,
                           logfc.threshold = 0.25,
                           test.use = "wilcox")
write.csv(cm_de_genes,file = 'positive-negative-wilcoxon.csv')
install.packages("D:/R/DESeq2_1.50.2.zip", repos = NULL, type = "win.binary")
library(DESeq2)
cardiomyocytes$sample_id <- cardiomyocytes$orig.ident
pseudobulk_counts <- AggregateExpression(
  cardiomyocytes,
  assays = "RNA",              
  slot = "counts",             
  group.by = c("sample_id"),   
  return.seurat = FALSE        
)
pseudobulk_matrix <- pseudobulk_counts$RNA
sample_info <- data.frame(
  sample_id = colnames(pseudobulk_matrix),
  row.names = colnames(pseudobulk_matrix)
)
sample_info$group <- ifelse(grepl("negetive", sample_info$sample_id), "negetive", "positive")
sample_info$timepoint <- ifelse(grepl("D1", sample_info$sample_id), "D1", "D3")
sample_info$group <- factor(sample_info$group, levels = c("negetive", "positive"))
sample_info$timepoint <- factor(sample_info$timepoint)
dds <- DESeqDataSetFromMatrix(
  countData = pseudobulk_matrix,
  colData = sample_info,
  design = ~ group 
)
keep <- rowSums(counts(dds) >= 10) >= 2 
dds <- dds[keep, ]
dds <- DESeq(dds, quiet = FALSE)
res <- results(dds, contrast = c("group", "positive", "negetive"))
res <- as.data.frame(res)
write.csv(res,file = 'positive-negative-pseudobulk.csv')
cardiomyocytes <- NormalizeData(cardiomyocytes, normalization.method = "LogNormalize", scale.factor = 10000)
cardiomyocytes <- FindVariableFeatures(cardiomyocytes, selection.method = "vst", nfeatures = 2000)
cardiomyocytes <- ScaleData(cardiomyocytes, features = rownames(cardiomyocytes))
cardiomyocytes <- RunPCA(cardiomyocytes, features = VariableFeatures(object = cardiomyocytes))
pca_std <- cardiomyocytes[["pca"]]@stdev
pct <- pca_std / sum(pca_std) * 100
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
cm_pcs <- ifelse(is.na(co1) & is.na(co2), 20, min(co1, co2, 30, na.rm = TRUE))
test_resolutions <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5)
cardiomyocytes <- FindClusters(cardiomyocytes, resolution = test_resolutions, verbose = FALSE)
clustree(cardiomyocytes, prefix = "RNA_snn_res.") 
cardiomyocytes <- FindClusters(cardiomyocytes, resolution = 0.2)
cardiomyocytes <- RunUMAP(cardiomyocytes, dims = 1:cm_pcs)
DimPlot(cardiomyocytes, reduction = "umap", label = TRUE, pt.size = 1) 
DimPlot(cardiomyocytes, reduction = "umap", group.by = "orig.ident", pt.size = 1) 
DimPlot(cardiomyocytes, reduction = "umap", group.by = "group", pt.size = 1)
cm_subcluster_markers <- FindAllMarkers(cardiomyocytes, 
                                        only.pos = TRUE, 
                                        min.pct = 0.25, 
                                        logfc.threshold = 0.25,
                                        test.use = "wilcox")
write.csv(cm_subcluster_markers, file = "cardiomyocytes_subcluster_markers.csv", row.names = FALSE)
table(Idents(cardiomyocytes), cardiomyocytes$orig.ident)
FeaturePlot(cardiomyocytes,features = c('Ube2c','Cdca8','Birc5','Cdca3'))