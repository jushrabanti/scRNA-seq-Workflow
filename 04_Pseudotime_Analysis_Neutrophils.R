

################################################################################

#####   Pseudotime Trajectroy Analysis of Neutrophil Maturation States    ######

################################################################################



#############   Required Libraries   #############   

library(Seurat)
library(matrixStats)
library(dplyr)
library(ggplot2)
library(SingleR)
library(monocle3)
library(SeuratWrappers)



#############   Load Seurat Object of Neutrophils   #############


Neutro_0.9 = readRDS("neu_rcl_35_r0.9.rds")



#############   Merge Clusters Representing of Mature Neutrophils   #############


Neutro_0.9$seurat_clusters = as.character(Neutro_0.9$seurat_clusters)  ## required to keep the cluster numbers as it is

Neutro_0.9$New_Clusters = as.factor(ifelse(Neutro_0.9$seurat_clusters == 5, "5_9",
              (ifelse(Neutro_0.9$seurat_clusters == 9, "5_9", Neutro_0.9$seurat_clusters))))



#############   Pseudotime Trajectroy Analysis by Condition   #############


Idents(Neutro_0.9) = "Condition"

Control = subset(Neutro_0.9, idents = "Ctrl")
Endo = subset(Neutro_0.9, idents = "Endo")



#############   Control Group   #############


Idents(Control) = "New_Clusters"



#####   Convert seurat object to cell_data_set object by as.cell_data.set()


cds_con = as.cell_data_set(Control)
fData(cds_con)$gene_short_name = rownames(fData(cds_con))

#####   assign partitions

recreate.partition = c(rep(1, length(cds_con@colData@rownames)))
names(recreate.partition) = cds_con@colData@rownames
recreate.partition = as.factor(recreate.partition)
cds_con@clusters$UMAP$partitions = recreate.partition

#####   Assign the cluster info

list_cluster = Control@active.ident
cds_con@clusters$UMAP$clusters = list_cluster

#####   Assign UMAP coordinate - cell embeddings

cds_con@int_colData@listData$reducedDims$UMAP = Control@reductions$umap@cell.embeddings

#####   Learn trajecctory graph 

cds_con = learn_graph(cds_con, use_partition = FALSE)

#####   set Cluster 5_9 as root cells

cds_con = order_cells(cds_con, reduction_method = "UMAP",
                      root_cells = colnames(cds_con[ ,clusters(cds_con) == "5_9"]))

#####   cells ordered by pseudotime

pseudotime(cds_con)
cds_con$monocle3_psuedotime = pseudotime(cds_con)
data.pseudo_Con = as.data.frame(colData(cds_con))

saveRDS(data.pseudo_Con, "data.pseudo_Con.rds")


#############   Bar Plot of Cluster Distribution by Median Pseudotime   #############    


a = ggplot(data.pseudo_Con, aes(monocle3_psuedotime, 
                            reorder(New_Clusters, monocle3_psuedotime, median),
                            fill = Condition_Day)) +
  scale_fill_manual(values = c("skyblue", "cornflowerblue")) +
  geom_boxplot(outlier.size = 0.1, size = 0.1) + 
  theme(legend.position = "top") +
  labs(x = "Pseudotime", y = "Clusters Ordered by Median of Pseudotime") +
  xlim(0, 13) +
  theme(panel.background = element_blank(),
        plot.title = element_blank(),         
        axis.text.x = element_text(size = 6), 
        axis.text.y = element_text(size = 6), 
        axis.title.x = element_text(size = 6),
        axis.title.y = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 6),
        legend.key.size = unit(0.1, "cm"))

a



#############   Endo Group   #############

Idents(Endo) = "New_Clusters"

#####   Convert seurat object to cell_data_set object by as.cell_data.set()

cds_endo = as.cell_data_set(Endo)
fData(cds_endo)$gene_short_name = rownames(fData(cds_endo))

#####   assign partitions

recreate.partition = c(rep(1, length(cds_endo@colData@rownames)))
names(recreate.partition) = cds_endo@colData@rownames
recreate.partition = as.factor(recreate.partition)
cds_endo@clusters$UMAP$partitions = recreate.partition

#####   Assign the cluster info

list_cluster = Endo@active.ident
cds_endo@clusters$UMAP$clusters = list_cluster

#####   Assign UMAP coordinate - cell embeddings

cds_endo@int_colData@listData$reducedDims$UMAP = Endo@reductions$umap@cell.embeddings

#####   Learn trajecctory graph 

cds_endo = learn_graph(cds_endo, use_partition = FALSE)

#####   set Cluster 5_9 as root cells

cds_endo = order_cells(cds_endo, reduction_method = "UMAP",
                       root_cells = colnames(cds_endo[ ,clusters(cds_endo) == "5_9"]))

#####   cells ordered by monocle3 pseudotime

cds_endo$monocle3_psuedotime = pseudotime(cds_endo)
data.pseudo_Endo = as.data.frame(colData(cds_endo))

saveRDS(data.pseudo_Endo, "data.pseudo_Endo.rds")


#############   Bar Plot of Cluster Distribution by Median Pseudotime   #############   

#####   Examine the maximum values of pseudotime


summary(data.pseudo_Endo$monocle3_psuedotime)
summary(data.pseudo_Con$monocle3_psuedotime)


b = ggplot(data.pseudo_Endo, aes(monocle3_psuedotime, 
                             reorder(New_Clusters, monocle3_psuedotime, median),
                             fill = Condition_Day)) +
  scale_fill_manual(values = c("orange", "#CC6666")) +
  geom_boxplot(outlier.size = 0.1, size = 0.1) + 
  theme(legend.position = "top") +
  labs(x = "Pseudotime", y = "Clusters Ordered by Median Pseudotime") +
  xlim(0, 13) +
  theme(panel.background = element_blank(),
                     plot.title = element_blank(),         
                     axis.text.x = element_text(size = 6), 
                     axis.text.y = element_text(size = 6), 
                     axis.title.x = element_text(size = 6),
                     axis.title.y = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 6),
        legend.key.size = unit(0.1, "cm"))
b



#############   Merge Bar Plots: Control and Endo Groups   #############   


Median_Pseudotime_by_Condition = a + b
Median_Pseudotime_by_Condition

tiff("Median_Pseudotime_by_Condition.tif", res = 600, width = 4, height = 2, units = "in")
Median_Pseudotime_by_Condition 
dev.off()     



#############   Rename Clusters by Pseudotime Stage: "Mature", "Transitioning", "Aged"   #############   


Idents(Neutro_0.9) = "seurat_clusters"

Neutro_0.9$PseudoT = ifelse(Neutro_0.9$New_Clusters %in% c(0, 2, 3, 4, 10), "Aged",
                                 ifelse(Neutro_0.9$New_Clusters == 1, "Transitioning", "Mature"))

Neutro_0.9$PseudoT = factor(Neutro_0.9$PseudoT, levels = c("Mature", "Transitioning", "Aged"))
class(Neutro_0.9$PseudoT)

DimPlot(Neutro_0.9, group.by = "PseudoT", label = T)
table(Neutro_0.9$New_Clusters, Neutro_0.9$PseudoT)

saveRDS(Neutro_0.9, "Neutro_Pseudotime.rds")





