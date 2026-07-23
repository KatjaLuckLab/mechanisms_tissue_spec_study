library("DOSE")
library("reticulate")
library("enrichplot")
library("ggplot2")
library("clusterProfiler")
library("org.Hs.eg.db")
library("GOSemSim")
library("AnnotationHub")

setwd("~/NDD_project/gene_exp/datasets/gtex/analyses/gtex_data_ndd_genes_analysis/cluster_analysis_in_R_v2")

# Load all groups of interest
np <- import("numpy") # i had to restart the R session for this to work, not sure why
ndd_genes <- np$load("ndd_genes_list_entrez_id.npy")
brain_upreg_genes <- np$load("v2_brain_upregulated_entrez_id.npy")
uniformly_expressed_genes <- np$load("v2_uniformly_expressed_entrez_id.npy")
cluster_1_genes <- np$load("v2_cluster_1_entrez_id.npy")
cluster_2_3_genes <- np$load("v2_cluster_2_3_genes_without_pink_entrez_id.npy")
cluster_2_3_genes_with_pink <- np$load("v2_cluster_2_3_genes_with_pink_entrez_id.npy")

# First cluster 1 vs cluster 2_3, DO, and all three GO:

genes_list <- list()
genes_list$cluster_1 <- cluster_1_genes
genes_list$cluster_2_3 <- cluster_2_3_genes

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_DO_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, ont='CC', OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=8)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_CC_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, ont='BP', OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=5)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_BP_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, ont='MF', OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=3)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_MF_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')


# Cluster 1 vs cluster 2_3_with_pink, DO, and all three GO:

genes_list <- list()
genes_list$cluster_1 <- cluster_1_genes
genes_list$cluster_2_3 <- cluster_2_3_genes_with_pink

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_with_pink_DO_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, ont='CC', OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=8)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_with_pink_CC_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, ont='BP', OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=5)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_with_pink_BP_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, ont='MF', OrgDb = org.Hs.eg.db)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=3)
ggsave(path = "plots/cluster_comparison", filename = "cluster_1_vs_cluster_2_3_with_pink_MF_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')


# Uniformly expressed with upregulated in the brain

genes_list <- list()
genes_list$uniform_exp <- uniformly_expressed_genes
genes_list$brain_upreg <- brain_upreg_genes

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, OrgDb = org.Hs.eg.db, ont='CC')
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck)
ggsave(path = "plots/cluster_comparison", filename = "uniformly_expressed_vs_upregulated_in_the_brain_CC_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, OrgDb = org.Hs.eg.db, ont='BP')
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=4)
ggsave(path = "plots/cluster_comparison", filename = "uniformly_expressed_vs_upregulated_in_the_brain_BP_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichGO, OrgDb = org.Hs.eg.db, ont='MF')
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck, showCategory=3)
ggsave(path = "plots/cluster_comparison", filename = "uniformly_expressed_vs_upregulated_in_the_brain_MF_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')

#---

ck <- compareCluster(geneCluster = genes_list, fun = enrichDO)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

dot <- dotplot(ck)
ggsave(path = "plots/cluster_comparison", filename = "uniformly_expressed_vs_upregulated_in_the_brain_DO_dotplot.png", dot, width = 10, height = 5, dpi = 300, units = "in", device='png')


### Now network plots! 
#1. The one with the gene labels
#2. The one with the groups - CNETPLOT
#3. The one with the significance

# CNETPLOT

genes_list <- list()
genes_list$uniformly_expressed <- uniformly_expressed_genes
genes_list$upregulated_in_the_brain <- brain_upreg_genes

ck <- compareCluster(geneCluster = genes_list, fun = enrichDO)
ck <- setReadable(ck, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

cnet <- cnetplot(ck, cex_label_gene=0)
ggsave(path = "plots/cluster_comparison", filename = "2_groups_comparison_DO_network.png", cnet, width = 10, height = 5, dpi = 300, units = "in", device='png', bg = 'white')

### DENDROGRAM - to see how the disorders associated with NDDs are clustering!

general_ndd_enrichment <- enrichDO(ndd_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE) #universe 

edox2 <- pairwise_termsim(general_ndd_enrichment)
p1 <- treeplot(edox2, nCluster=5, fontsize=3)
ggsave(path = "plots/cluster_comparison", filename = "dendrogram.pdf", p1 , width = 12, height = 5, dpi = 300, units = "in", device='pdf', bg = 'white')

