#######ji et al
library("data.table")
library("Matrix")
library("Seurat")
# Load the datasets - ji_et_al #
ji_et_al<-read.delim("/home/csynacheri/sc/multimodal_jietal/GSE144236_cSCC_counts.txt",header=T, sep = "\t")
ji_et_al_meta<-read.delim("/home/csynacheri/sc/multimodal_jietal/GSE144236_patient_metadata_new.txt",header=T, sep = "\t")
ji_et_al_meta_seu <- CreateSeuratObject(counts = ji_et_al, project = "jietal", min.cells = 0, min.features = 0, meta.data = ji_et_al_meta)
#saveRDS(ji_et_al_meta_seu, "/your/path/here/ji_et_al_meta_seu.rds")


ji_et_al_meta_seu$tum.norm[ji_et_al_meta_seu$tum.norm=='Normal'] <- 'NORMAL'
ji_et_al_meta_seu$tum.norm[ji_et_al_meta_seu$tum.norm=='Tumor'] <- 'cSCC'
ji_et_al_meta_seu$tum.normal<-ji_et_al_meta_seu$tum.norm
ji_et_al_meta_seu$tum.norm<-NULL
ji_et_al_meta_seu$project<-'jietal'

ji_et_al_meta_seu[["percent.mt"]] <- PercentageFeatureSet(ji_et_al_meta_seu, pattern = "^MT-")
ji_et_al_meta_seu <- subset(ji_et_al_meta_seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
ji_et_al_meta_seu <- NormalizeData(ji_et_al_meta_seu)

ji_et_al_meta_seu <- FindVariableFeatures(ji_et_al_meta_seu, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(ji_et_al_meta_seu), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(ji_et_al_meta_seu)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2

all.genes <- rownames(ji_et_al_meta_seu)
ji_et_al_meta_seu <- ScaleData(ji_et_al_meta_seu, features = all.genes)

ji_et_al_meta_seu <- RunPCA(ji_et_al_meta_seu, features = VariableFeatures(object = ji_et_al_meta_seu))
DimPlot(ji_et_al_meta_seu, reduction = "pca")

ji_et_al_meta_seu <- FindNeighbors(ji_et_al_meta_seu, dims = 1:10)
ji_et_al_meta_seu <- FindClusters(ji_et_al_meta_seu, resolution = 0.5)

ji_et_al_meta_seu <- RunUMAP(ji_et_al_meta_seu, dims = 1:10)

DimPlot(ji_et_al_meta_seu, reduction = "umap")
DimPlot(ji_et_al_meta_seu, reduction = "umap", group.by = "patient")

ji_et_al_meta_seu.markers <- FindAllMarkers(ji_et_al_meta_seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
ji_et_al_meta_seu.markers %>%
    group_by(cluster) %>%
    slice_max(n = 2, order_by = avg_log2FC)

############## schutz et al 
EH1  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735856_825-6.rds")
EH2  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735857_865-7.rds")
EH3  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735858_Burow-874.rds")
BD1  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735859_483-0.rds")
BD2  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735860_290-A.rds")
BD3  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735861_290-B.rds")
cSCC1  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735862_cSCC_599.rds")
cSCC2  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735863_650-8.rds")
cSCC3  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735864_719-9.rds")
cSCC4  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735865_743-6.rds")
cSCC5  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/GSM6735866_800-9.rds")

# UMAP plot visualizing cell types identified in UVR-protected healthy skin (n = 3 patients), 
#chronically UVR-exposed healthy skin (n = 3 patients), BD (n = 3 patients) and cSCC (n = 5 patients) samples. 

head(cSCC5)
typeof(cSCC5)
names(cSCC5)


EH1$sample <- 'S1'
EH1$tum.normal <- 'NORMAL'
EH1$patient <- 'P1'
EH1$project <- 'schutzetal'

EH2$sample <- 'S2'
EH2$tum.normal <- 'NORMAL'
EH2$patient <- 'P2'
EH2$project <- 'schutzetal'

EH3$sample <- 'S3'
EH3$tum.normal <- 'NORMAL'
EH3$patient <- 'P3'
EH3$project <- 'schutzetal'


BD1$sample <- 'S4'
BD1$tum.normal <- 'BD'
BD1$patient <- 'P4'
BD1$project <- 'schutzetal'

BD2$sample <- 'S5'
BD2$tum.normal <- 'BD'
BD2$patient <- 'P5'
BD2$project <- 'schutzetal'

BD3$sample <- 'S6'
BD3$tum.normal <- 'BD'
BD3$patient <- 'P5'
BD3$project <- 'schutzetal'

cSCC1$sample <- 'S7'
cSCC1$tum.normal <- 'cSCC'
cSCC1$patient <- 'P6'
cSCC1$project <- 'schutzetal'

cSCC2$sample <- 'S8'
cSCC2$tum.normal <- 'cSCC'
cSCC2$patient <- 'P7'
cSCC2$project <- 'schutzetal'

cSCC3$sample <- 'S9'
cSCC3$tum.normal <- 'cSCC'
cSCC3$patient <- 'P8'
cSCC3$project <- 'schutzetal'

cSCC4$sample <- 'S10'
cSCC4$tum.normal <- 'cSCC'
cSCC4$patient <- 'P19'
cSCC4$project <- 'schutzetal'

cSCC5$sample <- 'S11'
cSCC5$tum.normal <- 'cSCC'
cSCC5$patient <- 'P10'
cSCC5$project <- 'schutzetal'

schutzetal_seu <- merge(x = cSCC5, y = c(cSCC4, cSCC3, cSCC2, cSCC1, BD3, BD2, BD1, EH3, EH2, EH1), add.cell.ids = c("s11", "s10", "s9","s8", "s7", "s6","s5", "s4", "s3","s2","s1"))


schutzetal_seu[["percent.mt"]] <- PercentageFeatureSet(schutzetal_seu, pattern = "^MT-")
schutzetal_seu <- subset(schutzetal_seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
schutzetal_seu <- NormalizeData(schutzetal_seu)

schutzetal_seu <- FindVariableFeatures(schutzetal_seu, selection.method = "vst", nfeatures = 2000)

#transfer annotation
schutz.anchors <- FindTransferAnchors(reference = ji_et_al_meta_seu, query = schutzetal_seu, 
    dims = 1:30)
predictions <- TransferData(anchorset = schutz.anchors, refdata = ji_et_al_meta_seu$level1_celltype, 
    dims = 1:30)
pred_sub <- subset(predictions, select = c("predicted.id"))
names(pred_sub)[names(pred_sub) == "predicted.id"] <- "level1_celltype"
schutzetal_seu <- AddMetaData(schutzetal_seu, metadata = pred_sub)


predictions <- TransferData(anchorset = schutz.anchors, refdata = ji_et_al_meta_seu$level2_celltype, 
    dims = 1:30)
pred_sub <- subset(predictions, select = c("predicted.id"))
names(pred_sub)[names(pred_sub) == "predicted.id"] <- "level2_celltype"
schutzetal_seu <- AddMetaData(schutzetal_seu, metadata = pred_sub)


predictions <- TransferData(anchorset = schutz.anchors, refdata = ji_et_al_meta_seu$level3_celltype, 
    dims = 1:30)
pred_sub <- subset(predictions, select = c("predicted.id"))
names(pred_sub)[names(pred_sub) == "predicted.id"] <- "level3_celltype"
schutzetal_seu <- AddMetaData(schutzetal_seu, metadata = pred_sub)


saveRDS(schutzetal_seu, "/home/csynacheri/sc/functionally_schutzetal/schutz_seu_obj.rds")
schutzetal_seu  <- readRDS("/home/csynacheri/sc/functionally_schutzetal/schutz_seu_obj.rds")

#SaveH5Seurat(schutzetal_seu, filename='/home/csynacheri/sc/functionally_schutzetal/schutz_seu_obj.h5Seurat', overwrite = TRUE)
#brain2 <- LoadH5Seurat("anterior1.h5Seurat")

########zou et al
P1_S1_AK_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788491_S1_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P1_S1_AK_seu$sample <- 'S1'
P1_S1_AK_seu$tum.normal <- 'AK'
P1_S1_AK_seu$patient <- 'P1'

P1_S2_NORMAL_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788492_S2_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P1_S2_NORMAL_seu$sample <- 'S2'
P1_S2_NORMAL_seu$tum.normal <- 'NORMAL'
P1_S2_NORMAL_seu$patient <- 'P1'

P2_S3_AK_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788493_S3_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P2_S3_AK_seu$sample <- 'S3'
P2_S3_AK_seu$tum.normal <- 'AK'
P2_S3_AK_seu$patient <- 'P2'

P2_S4_SCCIS_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788494_S4_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P2_S4_SCCIS_seu$sample <- 'S4'
P2_S4_SCCIS_seu$tum.normal <- 'SCCIS'
P2_S4_SCCIS_seu$patient <- 'P2'

P2_S5_NORMAL_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788495_S5_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P2_S5_NORMAL_seu$sample <- 'S5'
P2_S5_NORMAL_seu$tum.normal <- 'NORMAL'
P2_S5_NORMAL_seu$patient <- 'P2'

P3_S6_AK_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788496_S6_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P3_S6_AK_seu$sample <- 'S6'
P3_S6_AK_seu$tum.normal <- 'AK'
P3_S6_AK_seu$patient <- 'P3'

P3_S7_NORMAL_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788497_S7_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P3_S7_NORMAL_seu$sample <- 'S7'
P3_S7_NORMAL_seu$tum.normal <- 'NORMAL'
P3_S7_NORMAL_seu$patient <- 'P3'

P4_S8_cSCC_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788498_S8_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P4_S8_cSCC_seu$sample <- 'S8'
P4_S8_cSCC_seu$tum.normal <- 'cSCC'
P4_S8_cSCC_seu$patient <- 'P4'

P4_S9_NORMAL_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788499_S9_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P4_S9_NORMAL_seu$sample <- 'S9'
P4_S9_NORMAL_seu$tum.normal <- 'NORMAL'
P4_S9_NORMAL_seu$patient <- 'P4'

P5_S10_cSCC_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788500_S10_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P5_S10_cSCC_seu$sample <- 'S10'
P5_S10_cSCC_seu$tum.normal <- 'cSCC'
P5_S10_cSCC_seu$patient <- 'P5'

P5_S11_NORMAL_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788501_S11_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P5_S11_NORMAL_seu$sample <- 'S11'
P5_S11_NORMAL_seu$tum.normal <- 'NORMAL'
P5_S11_NORMAL_seu$patient <- 'P5'

P6_S12_cSCC_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788502_S12_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P6_S12_cSCC_seu$sample <- 'S12'
P6_S12_cSCC_seu$tum.normal <- 'cSCC'
P6_S12_cSCC_seu$patient <- 'P6'

P6_S13_NORMAL_seu <- CreateSeuratObject(counts = Read10X_h5('/home/csynacheri/sc/sc_sequencing_zouetal/h5_files/GSM5788503_S13_filtered_feature_bc_matrix.h5', use.names = TRUE, unique.features = TRUE), project = "zouetal", min.cells = 0, min.features = 0)
P6_S13_NORMAL_seu$sample <- 'S13'
P6_S13_NORMAL_seu$tum.normal <- 'NORMAL'
P6_S13_NORMAL_seu$patient <- 'P6'



zouetal_seu <- merge(x = P6_S13_NORMAL_seu, y = c(P6_S12_cSCC_seu, P5_S11_NORMAL_seu, P5_S10_cSCC_seu, P4_S9_NORMAL_seu, P4_S8_cSCC_seu, P3_S7_NORMAL_seu, P3_S6_AK_seu, P2_S5_NORMAL_seu, P2_S4_SCCIS_seu, P2_S3_AK_seu, P1_S2_NORMAL_seu, P1_S1_AK_seu), add.cell.ids = c("P6_S13_NORMAL", "P6_S12_cSCC", "P5_S11_NORMAL","P5_S10_cSCC", "P4_S9_NORMAL", "P4_S8_cSCC","P3_S7_NORMAL", "P3_S6_AK", "P2_S5_NORMAL","P2_S4_SCCIS", "P2_S3_AK", "P1_S2_NORMAL", "P1_S1_AK"))


zouetal_seu$project <-'zouetal'



zouetal_seu[["percent.mt"]] <- PercentageFeatureSet(zouetal_seu, pattern = "^MT-")
zouetal_seu <- subset(zouetal_seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
zouetal_seu <- NormalizeData(zouetal_seu)

zouetal_seu <- FindVariableFeatures(zouetal_seu, selection.method = "vst", nfeatures = 2000)

#########transfer annotation and integration
zou.anchors <- FindTransferAnchors(reference = ji_et_al_meta_seu, query = zouetal_seu, 
    dims = 1:30)
predictions <- TransferData(anchorset = zou.anchors, refdata = ji_et_al_meta_seu$level1_celltype, 
    dims = 1:30)
pred_sub <- subset(predictions, select = c("predicted.id"))
names(pred_sub)[names(pred_sub) == "predicted.id"] <- "level1_celltype"
zouetal_seu <- AddMetaData(zouetal_seu, metadata = pred_sub)


predictions <- TransferData(anchorset = zou.anchors, refdata = ji_et_al_meta_seu$level2_celltype, 
    dims = 1:30)
pred_sub <- subset(predictions, select = c("predicted.id"))
names(pred_sub)[names(pred_sub) == "predicted.id"] <- "level2_celltype"
zouetal_seu <- AddMetaData(zouetal_seu, metadata = pred_sub)


predictions <- TransferData(anchorset = zou.anchors, refdata = ji_et_al_meta_seu$level3_celltype, 
    dims = 1:30)
pred_sub <- subset(predictions, select = c("predicted.id"))
names(pred_sub)[names(pred_sub) == "predicted.id"] <- "level3_celltype"
zouetal_seu <- AddMetaData(zouetal_seu, metadata = pred_sub)




#rename patient id
zouetal_seu$patient_id<-paste0(zouetal_seu$patient, "_", zouetal_seu$orig.ident)
ji_et_al_meta_seu$patient_id<-paste0(ji_et_al_meta_seu$patient, "_", ji_et_al_meta_seu$project)

schutzetal_seu$patient_id<-paste0(schutzetal_seu$patient, "_", schutzetal_seu$project)

zouetal_seu$patient_id2<-paste0(zouetal_seu$patient_id,"_",zouetal_seu$tum.normal)
schutzetal_seu$patient_id2<-paste0(schutzetal_seu$patient_id,"_",schutzetal_seu$tum.normal)
ji_et_al_meta_seu$patient_id2<-paste0(ji_et_al_meta_seu$patient_id,"_",ji_et_al_meta_seu$tum.normal)

#integration
zouetal_seu_list <- SplitObject(zouetal_seu, split.by = "patient_id2") 
schutzetal_seu_list <- SplitObject(schutzetal_seu, split.by = "patient_id2") 
ji_et_al_meta_seu_list <- SplitObject(ji_et_al_meta_seu, split.by = "patient_id2") 
all_objects <- c(zouetal_seu_list, ji_et_al_meta_seu_list, schutzetal_seu_list)

length(zouetal_seu_list)
length(schutzetal_seu_list)
length(ji_et_al_meta_seu_list)
length(all_objects)

names(zouetal_seu_list)
names(schutzetal_seu_list)
names(ji_et_al_meta_seu_list)

table(paste0(zouetal_seu$patient_id,"_",zouetal_seu$tum.normal))
table(paste0(schutzetal_seu$patient_id,"_",schutzetal_seu$tum.normal))
table(paste0(ji_et_al_meta_seu$patient_id,"_",ji_et_al_meta_seu$tum.normal))


# [1] "P6_zouetal_NORMAL" "P6_zouetal_cSCC"   "P5_zouetal_NORMAL"
# [4] "P5_zouetal_cSCC"   "P4_zouetal_NORMAL" "P4_zouetal_cSCC"  
# [7] "P3_zouetal_NORMAL" "P3_zouetal_AK"     "P2_zouetal_NORMAL"
#[10] "P2_zouetal_SCCIS"  "P2_zouetal_AK"     "P1_zouetal_NORMAL"
#[13] "P1_zouetal_AK"    
# [14] "P10_schutzetal_cSCC"  "P9_schutzetal_cSCC"   "P8_schutzetal_cSCC"  
# [17] "P7_schutzetal_cSCC"   "P6_schutzetal_cSCC"   "P5_schutzetal_BD"    
# [20] "P4_schutzetal_BD"     "P3_schutzetal_NORMAL" "P2_schutzetal_NORMAL"
#[24] "P1_schutzetal_NORMAL"
# [25] "P1_jietal_cSCC"    "P1_jietal_NORMAL"  "P2_jietal_cSCC"   
# [4] "P2_jietal_NORMAL"  "P3_jietal_cSCC"    "P3_jietal_NORMAL" 
# [7] "P4_jietal_cSCC"    "P4_jietal_NORMAL"  "P5_jietal_cSCC"   
#[10] "P5_jietal_NORMAL"  "P6_jietal_cSCC"    "P6_jietal_NORMAL" 
#[13] "P7_jietal_cSCC"    "P7_jietal_NORMAL"  "P8_jietal_cSCC"   
#[16] "P8_jietal_NORMAL"  "P9_jietal_cSCC"    "P9_jietal_NORMAL" 
#[19] "P10_jietal_cSCC"   "P10_jietal_NORMAL"




all_objects <- lapply(X = all_objects, FUN = function(x) {
    x <- NormalizeData(x)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
    x <- ScaleData(x, verbose = FALSE)
    x <- RunPCA(x, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = all_objects)
all.anchors <- FindIntegrationAnchors(object.list = all_objects, normalization.method = "LogNormalize", anchor.features = features, dims = 1:30, reduction = "rpca", k.anchor = 20, reference = c(1,4,8,11,14,19,22,25,28,31,33))
#έτρεξα αυτο
#1st way
##features <- SelectIntegrationFeatures(object.list = all_objects)
##all.anchors <- FindIntegrationAnchors(object.list = all_objects, normalization.method = "SCT", anchor.features = features, dims = 1:30, reduction = "rpca", k.anchor = 20, reference = c(1,4,8,11,14,19,22,25,28,31,33))
#και μου έβγαλε:
#Error: Object 1 assay - RNA has not been processed by PrepSCTIntegration. Please run PrepSCTIntegration prior to FindIntegrationAnchors if using assays generated by SCTransform. 
#και μετά έτρεξα:
#zouetal_seu_list <- lapply(X = zouetal_seu_list, FUN = SCTransform)
#schutzetal_seu_list <- lapply(X = schutzetal_seu_list, FUN = SCTransform)
#i_et_al_meta_seu_list <- lapply(X = ji_et_al_meta_seu_list, FUN = SCTransform)



#2nd way
##features <- SelectIntegrationFeatures(object.list = all_objects)
##all.anchors <- FindIntegrationAnchors(object.list = all_objects, anchor.features = features)


all.combined$project[all.combined$project== ] <- 'cSCC'

all.combined <- IntegrateData(anchorset = all.anchors)
DefaultAssay(all.combined) <- "integrated"

library(ggplot2)
library(cowplot)
# Run the standard workflow for visualization and clustering
all.combined <- ScaleData(all.combined, verbose = FALSE)
all.combined <- RunPCA(all.combined, npcs = 30, verbose = FALSE)
all.combined <- RunUMAP(all.combined, reduction = "pca", dims = 1:30)
all.combined <- FindNeighbors(all.combined, reduction = "pca", dims = 1:30)
all.combined <- FindClusters(all.combined, resolution = 0.5)

p1 <- DimPlot(all.combined, reduction = "umap", group.by = "tum.normal", split.by = "project")
p1 <- DimPlot(all_combined, reduction = "umap",raster=FALSE, group.by = "level3_celltype", split.by = "project")
ggsave(plot=p1,  file='/home/csynacheri/sc/INTEGRATED_celltype.pdf')
p2 <- DimPlot(all.combined, reduction = "umap", label = TRUE, repel = TRUE)






