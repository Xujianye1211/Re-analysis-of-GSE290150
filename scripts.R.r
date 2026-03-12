################################################
rm(list = ls())
library(Seurat)
### Read10X
data <- Read10X(data.dir = "data/")
dim(data)   
rownames(data)[1:5]
colnames(data)[1:5] 
# 
data <- t(data)
# 
cell_full_names <- colnames(data)
# 
cell_split <- strsplit(cell_full_names, "\\.")
barcodes <- sapply(cell_split, function(x) x[1])
groups   <- sapply(cell_split, function(x) x[2])
# 
colnames(data) <- barcodes
# 
rownames(data) <- make.unique(rownames(data))
colnames(data) <- make.unique(colnames(data))
# 
scobj <- CreateSeuratObject(counts = data,min.cells = 3, 
                            min.features = 200)
#
scobj$group <- groups
# 
scobj$group <- ifelse(grepl("Sham_Normothermia", scobj$group, ignore.case = TRUE), 
                      "Sham", 
                      ifelse(grepl("TBI_Normothermia", scobj$group, ignore.case = TRUE), 
                             "TBI", 
                             "other"))

#
scobj$group <- factor(scobj$group, levels = c("Sham", "TBI"))
# 3
table(scobj$group)
######
scobj <- subset(scobj, subset = group %in% c("Sham", "TBI"))
#########################################################################################
library(Seurat)
library(harmony)
###
scobj[["percent.mt"]] <- PercentageFeatureSet(scobj, pattern = "^mt-")
### 
metadata <- scobj@meta.data
### 
VlnPlot(scobj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
### 
scobj <- subset(scobj, subset = nFeature_RNA > 500 & nFeature_RNA < 2500 & percent.mt < 5)
###################
scobj <- NormalizeData(scobj)
scobj <- FindVariableFeatures(scobj)
scobj <- ScaleData(scobj, vars.to.regress = c("percent.mt"))
scobj <- RunPCA(scobj, verbose=F)
### 
scobj <- RunHarmony(scobj,reduction = "pca",group.by.vars = "group",reduction.save = "harmony")
scobj <- RunUMAP(scobj, reduction = "harmony", dims = 1:30,reduction.name = "umap")
p2 <- DimPlot(scobj, reduction = "umap",group.by = "group")
p2
scobj <- FindNeighbors(scobj, reduction = "harmony", dims = 1:30)
###
scobj <- FindClusters(scobj, resolution = seq(0.1,1.2,0.1))
###
metadata <- scobj@meta.data
library(clustree)
clustree(scobj)
###
scobj@meta.data$seurat_clusters <- scobj@meta.data$RNA_snn_res.0.2
Idents(scobj) <- "seurat_clusters"
### 
DimPlot(scobj, reduction = "umap", label = T)
### 
saveRDS(scobj,file = "output/unannotaion.rds")
#########################################################################################
library(Seurat)
scobj <- readRDS(file = "output/annotation.rds")
DimPlot(scobj, reduction = "umap", label = T)
# 
all_markers <- FindAllMarkers(object = scobj)
saveRDS(all_markers,file = "output/all_markers.rds")
library(dplyr)
top_markers <- all_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC))%>%
  slice(1:30) %>%
  ungroup()
# 
head(Idents(scobj))
Idents(scobj) <- "seurat_clusters"
scobj <- RenameIdents(scobj,
                      "0"="Astrocyte",
                      "1"="Microglia",
                      "2"="Endothelial cell",
                      "3"= "Microglia",
                      "4"= "Neuron",
                      "5"= "Neuron",
                      "6"= "Pericyte",
                      "7"= "Endothelial cell",
                      "8"= "Astrocyte",
                      "9"= "Ependymal cell",
                      "10"= "Choroid plexus",
                      "11"= "OPC",
                      "12"= "Macrophage",
                      "13"= "Neuron",
                      "14"= "Neutrophil",
                      "15"= "Macrophage",
                      "16"= "Fibroblast",
                      "17"= "Fibroblast",
                      "18"= "Neuron"
)

head(Idents(scobj))
###
metadata <- scobj@meta.data
scobj@meta.data$celltype = Idents(scobj)
DimPlot(scobj, reduction = "umap", label = F)
saveRDS(scobj,file = "output/annotation.rds")
#########################################################################################
library(decontX)
library(dplyr)
subset_data=scobj
DimPlot(scobj,label =TRUE,label.size =7,repel =TRUE,group.by ="group")
# 
counts <- GetAssayData(scobj, assay = "RNA", layer = "counts")
#
library(decontX)
# 
decontX_results <-decontX(counts)
str(decontX_results)
# 
scobj$Contamination=decontX_results$contamination
head(scobj@meta.data)
#
library(ggplot2)
FeaturePlot(scobj,
            features = 'Contamination',
            raster=FALSE   
) +
  scale_color_viridis_c()+
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())+
  xlab('UMAP_1')+
  ylab('UMAP_2')
# 
low_con_scobj = scobj[,scobj$Contamination < 0.2]
# 
low_con_scobj
scobj
#
subset_data = low_con_scobj %>%
  Seurat::NormalizeData(verbose = FALSE) %>% 
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50, verbose = FALSE)
ElbowPlot(subset_data, ndims = 50)
VlnPlot(subset_data, features = c("nFeature_RNA","nCount_RNA","percent.mt"), ncol =3)
#
library(harmony)
subset_data <- RunHarmony(subset_data, group.by.vars="group", plot_convergence = TRUE) 
subset_data <- subset_data %>% 
  RunUMAP(reduction="harmony", dims=1:15) %>% 
  FindNeighbors(dims=1:15, reduction="harmony") %>% 
  FindClusters()
VlnPlot(subset_data, features = c("nFeature_RNA","nCount_RNA","percent.mt"), ncol = 3)
#
DimPlot(subset_data,label = TRUE,label.size = 7)
#
DimPlot(subset_data,label = TRUE,label.size = 5,group.by = 'celltype',repel = TRUE)
head(subset_data)
FeaturePlot(subset_data,features = "Ttr",split.by = "group")
#########################################################################################
subendo <- subset(scobj, subset = celltype %in% c("Neuron"))
markers <- FindMarkers(
  subendo,
  group.by = "group",
  ident.1 = "TBI",
  ident.2 = "Sham",
  min.pct = 0.03,       
  logfc.threshold = 0.25
)
# 
top10 <- head(markers[order(-abs(markers$avg_log2FC)), ], 10)
top10_genes <- rownames(top10)
library(pheatmap)
# 
top10_ordered <- head(markers[order(-abs(markers$avg_log2FC)), ], 10)
top10_genes <- rownames(top10_ordered)

# 
avg_expr <- AverageExpression(
  subendo,
  group.by = "group",
  features = top10_genes
)$RNA

#
avg_expr <- avg_expr[top10_genes, ]
###
library(ggplot2)
library(ggrepel)
# 
markers$gene <- rownames(markers)
# 
markers$highlight <- ifelse(markers$gene %in% top10_genes, "Top10", "Other")

# 
ggplot(markers, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(aes(color = avg_log2FC), alpha = 0.8, size = 2) +
  scale_color_gradient2(low = "#4575B4", mid = "gray", high = "#D73027", midpoint = 0) +
  geom_text_repel(
    data = subset(markers, highlight == "Top10"),
    aes(label = gene),
    size = 5, max.overlaps = 10
  ) +
  theme_minimal() +
  labs(
    x = "Log2 Fold Change", y = "-Log10 Adjusted P-value"
  ) +
  theme(legend.position = "none")
###
markers$gene <- rownames(markers)
markers$highlight <- ifelse(markers$gene %in% top10_genes, "Top10", "Other")
markers$is_Ttr <- ifelse(markers$gene == "Ttr", TRUE, FALSE)

#
ggplot(markers, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(aes(color = avg_log2FC), alpha = 0.8, size = 2) +
  scale_color_gradient2(low = "#4575B4", mid = "gray", high = "#D73027", midpoint = 0) +
  
  geom_text_repel(
    data = subset(markers, highlight == "Top10" & gene != "Ttr"),
    aes(label = gene),
    size = 5, max.overlaps = 10
  ) +
  
  geom_text_repel(
    data = subset(markers, gene == "Ttr"),
    aes(label = gene),
    size = 5, color = "red", max.overlaps = 10
  ) +
  
  theme_minimal() +
  labs(
    x = "Log2 Fold Change", y = "-Log10 Adjusted P-value"
  ) +
  theme(legend.position = "none")
#########################################################################################

raw_counts <- GetAssayData(subendo, slot = "counts")
subendo <- CreateSeuratObject(
  counts = raw_counts,
  meta.data = subendo@meta.data
)
##NormalizeData & ScaleData
subendo <- NormalizeData(subendo)
subendo <- FindVariableFeatures(subendo)
subendo <- ScaleData(subendo, vars.to.regress = c("percent.mt"))
subendo <- RunPCA(subendo, verbose=F)
### 
ElbowPlot(subendo)
###
subendo <- FindNeighbors(subendo, dims = 1:20)
### 
subendo <- FindClusters(subendo, resolution = seq(0.1,1.2,0.1))
### 
metadata <- subendo@meta.data
library(clustree)
clustree(subendo)
### 
subendo@meta.data$seurat_clusters <- subendo@meta.data$RNA_snn_res.0.1
Idents(subendo) <- "seurat_clusters"
####
subendo<-RunUMAP(object=subendo,dims=1:20)
DimPlot(subendo,reduction="umap",label=T,split.by = "group")

FeaturePlot(subendo,features = "Ttr",split.by = "group")
#########################################################################################
scobj<-subset_data
subendo <- subset(scobj, subset = celltype %in% c("Neuron"))
# 
Ttr_positive_cells <- WhichCells(subendo, expression = Ttr > 0)
sub_Ttr_positive <- subset(subendo, cells = Ttr_positive_cells)
# 
Ttr_expr <- FetchData(sub_Ttr_positive, vars = c("Ttr", "group")) 
# 
table(Ttr_expr$group)
# 
sham_expr <- Ttr_expr$Ttr[Ttr_expr$group == "Sham"]
tbi_expr  <- Ttr_expr$Ttr[Ttr_expr$group == "TBI"]
# 
t_test_result <- t.test(sham_expr, tbi_expr)
print(t_test_result)
#
library(ggplot2)
# 
y_max <- max(Ttr_expr$Ttr)
y_offset <- 0.05 * y_max 

x_center <- mean(as.numeric(factor(Ttr_expr$group))) - 0.3 # 通常为1.5

# 
ggplot(Ttr_expr, aes(x = group, y = Ttr, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point", shape = 20, size = 3, color = "black") +
  annotate("text", 
           x = x_center, 
           y = y_max * 1.2 + y_offset, 
           label = paste0("p = ", signif(t_test_result$p.value, 3)),
           size = 8) +
  theme(
    panel.background = element_blank(),       
    plot.background = element_blank(),        
    axis.title.x = element_blank(),           
    axis.title.y = element_blank(),           
    axis.text.x  = element_blank(),           
    axis.ticks.x = element_blank(),           
    axis.line.x  = element_line(color = "black", size = 0.5),  
    axis.line.y  = element_line(color = "black", size = 0.5), 
    axis.text.y = element_text(size = 14),    
    legend.text  = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = c(0.1, 0.9),
    legend.justification = c(0, 1)
  )












