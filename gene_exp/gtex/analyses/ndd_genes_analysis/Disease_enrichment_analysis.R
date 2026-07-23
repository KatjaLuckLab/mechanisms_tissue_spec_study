library("DOSE")
library("reticulate")
#BiocManager::install("enrichplot", dependencies=TRUE) # needs to be done with sudo priviledges and I had to solve some bugs on the way
library("enrichplot")
library("ggplot2")

setwd("~/NDD_project/gene_exp/datasets/gtex/analyses/gtex_data_ndd_genes_analysis/cluster_analysis_in_R_v6")

# Load their list of genes, without filtering for any expression values:
data(geneList)
genes <- names(geneList) 
df <- data.frame(entrez_id = gene)
write.csv(df,file='DOSE_genes_list.csv') # I wanted to check in python if all of my NDD genes are in this list of 12 000 genes, and it turns out 85% of them are

# Load ndd genes:

np <- import("numpy")
ndd_genes <- np$load("ndd_genes_list_entrez_id.npy")

# Do the enrichment analysis, all NDD genes vs all genes:

general_ndd_enrichment <- enrichDO(ndd_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE) #universe 
general_ndd_enrichment <- data.frame(ID = general_ndd_enrichment$ID, Description = general_ndd_enrichment$Description, GeneRatio = general_ndd_enrichment$GeneRatio, BgRatio = general_ndd_enrichment$BgRatio, pvalue = general_ndd_enrichment$pvalue, p.adjust = general_ndd_enrichment$p.adjust, qvalue = general_ndd_enrichment$qvalue, geneID = general_ndd_enrichment$geneID, Count = general_ndd_enrichment$Count)
write.table(general_ndd_enrichment,file='general_ndd_enrichment.csv')

# Load the remaining groups of genes:

brain_upreg_genes <- np$load("v2_brain_upregulated_entrez_id.npy")
uniformly_expressed_genes <- np$load("v2_uniformly_expressed_entrez_id.npy")
cluster_1_genes <- np$load("v2_cluster_1_entrez_id.npy")
cluster_2_3_genes <- np$load("v2_cluster_2_3_genes_without_pink_entrez_id.npy")
cluster_2_3_genes_with_pink <- np$load("v2_pink_cluster_entrez_id.npy")

# Run the enrichment analysis for all these groups of genes, with the background being all genes:

brain_upreg_enrichment <- enrichDO(brain_upreg_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
brain_upreg_enrichment_general <- data.frame(ID = brain_upreg_enrichment$ID, Description = brain_upreg_enrichment$Description, GeneRatio = brain_upreg_enrichment$GeneRatio, BgRatio = brain_upreg_enrichment$BgRatio, pvalue = brain_upreg_enrichment$pvalue, p.adjust = brain_upreg_enrichment$p.adjust, qvalue = brain_upreg_enrichment$qvalue, geneID = brain_upreg_enrichment$geneID, Count = brain_upreg_enrichment$Count)
write.table(brain_upreg_enrichment_general,file='brain_upreg_enrichment_general_background.csv')

uniformly_expressed_enrichment <- enrichDO(uniformly_expressed_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
uniformly_expressed_enrichment_general <- data.frame(ID = uniformly_expressed_enrichment$ID, Description = uniformly_expressed_enrichment$Description, GeneRatio = uniformly_expressed_enrichment$GeneRatio, BgRatio = uniformly_expressed_enrichment$BgRatio, pvalue = uniformly_expressed_enrichment$pvalue, p.adjust = uniformly_expressed_enrichment$p.adjust, qvalue = uniformly_expressed_enrichment$qvalue, geneID = uniformly_expressed_enrichment$geneID, Count = uniformly_expressed_enrichment$Count)
write.table(uniformly_expressed_enrichment_general,file='uniformly_expressed_enrichment_general_background.csv')

cluster_1_enrichment <- enrichDO(cluster_1_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
cluster_1_enrichment_general <- data.frame(ID = cluster_1_enrichment$ID, Description = cluster_1_enrichment$Description, GeneRatio = cluster_1_enrichment$GeneRatio, BgRatio = cluster_1_enrichment$BgRatio, pvalue = cluster_1_enrichment$pvalue, p.adjust = cluster_1_enrichment$p.adjust, qvalue = cluster_1_enrichment$qvalue, geneID = cluster_1_enrichment$geneID, Count = cluster_1_enrichment$Count)
write.table(cluster_1_enrichment_general,file='cluster_1_enrichment_general_background.csv')

cluster_2_3_enrichment <- enrichDO(cluster_2_3_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
cluster_2_3_enrichment_general <- data.frame(ID = cluster_2_3_enrichment$ID, Description = cluster_2_3_enrichment$Description, GeneRatio = cluster_2_3_enrichment$GeneRatio, BgRatio = cluster_2_3_enrichment$BgRatio, pvalue = cluster_2_3_enrichment$pvalue, p.adjust = cluster_2_3_enrichment$p.adjust, qvalue = cluster_2_3_enrichment$qvalue, geneID = cluster_2_3_enrichment$geneID, Count = cluster_2_3_enrichment$Count)
write.table(cluster_2_3_enrichment_general,file='cluster_2_3_enrichment_general_background.csv')

cluster_2_3_with_pink_enrichment <- enrichDO(cluster_2_3_genes_with_pink, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
cluster_2_3_with_pink_enrichment_general <- data.frame(ID = cluster_2_3_with_pink_enrichment$ID, Description = cluster_2_3_with_pink_enrichment$Description, GeneRatio = cluster_2_3_with_pink_enrichment$GeneRatio, BgRatio = cluster_2_3_with_pink_enrichment$BgRatio, pvalue = cluster_2_3_with_pink_enrichment$pvalue, p.adjust = cluster_2_3_with_pink_enrichment$p.adjust, qvalue = cluster_2_3_with_pink_enrichment$qvalue, geneID = cluster_2_3_with_pink_enrichment$geneID, Count = cluster_2_3_with_pink_enrichment$Count)
write.table(cluster_2_3_with_pink_enrichment_general,file='cluster_2_3_with_pink_enrichment_general_background.csv')


# Run the enrichment analysis for all these groups of genes, with the background being NDD genes:

brain_upreg_enrichment <- enrichDO(brain_upreg_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
brain_upreg_enrichment <- data.frame(ID = brain_upreg_enrichment$ID, Description = brain_upreg_enrichment$Description, GeneRatio = brain_upreg_enrichment$GeneRatio, BgRatio = brain_upreg_enrichment$BgRatio, pvalue = brain_upreg_enrichment$pvalue, p.adjust = brain_upreg_enrichment$p.adjust, qvalue = brain_upreg_enrichment$qvalue, geneID = brain_upreg_enrichment$geneID, Count = brain_upreg_enrichment$Count)
write.table(brain_upreg_enrichment,file='brain_upreg_enrichment.csv')

uniformly_expressed_enrichment <- enrichDO(uniformly_expressed_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
uniformly_expressed_enrichment <- data.frame(ID = uniformly_expressed_enrichment$ID, Description = uniformly_expressed_enrichment$Description, GeneRatio = uniformly_expressed_enrichment$GeneRatio, BgRatio = uniformly_expressed_enrichment$BgRatio, pvalue = uniformly_expressed_enrichment$pvalue, p.adjust = uniformly_expressed_enrichment$p.adjust, qvalue = uniformly_expressed_enrichment$qvalue, geneID = uniformly_expressed_enrichment$geneID, Count = uniformly_expressed_enrichment$Count)
write.table(uniformly_expressed_enrichment,file='uniformly_expressed_enrichment.csv')

cluster_1_enrichment <- enrichDO(cluster_1_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
cluster_1_enrichment <- data.frame(ID = cluster_1_enrichment$ID, Description = cluster_1_enrichment$Description, GeneRatio = cluster_1_enrichment$GeneRatio, BgRatio = cluster_1_enrichment$BgRatio, pvalue = cluster_1_enrichment$pvalue, p.adjust = cluster_1_enrichment$p.adjust, qvalue = cluster_1_enrichment$qvalue, geneID = cluster_1_enrichment$geneID, Count = cluster_1_enrichment$Count)
write.table(cluster_1_enrichment,file='cluster_1_enrichment.csv')

cluster_2_3_enrichment <- enrichDO(cluster_2_3_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
cluster_2_3_enrichment <- data.frame(ID = cluster_2_3_enrichment$ID, Description = cluster_2_3_enrichment$Description, GeneRatio = cluster_2_3_enrichment$GeneRatio, BgRatio = cluster_2_3_enrichment$BgRatio, pvalue = cluster_2_3_enrichment$pvalue, p.adjust = cluster_2_3_enrichment$p.adjust, qvalue = cluster_2_3_enrichment$qvalue, geneID = cluster_2_3_enrichment$geneID, Count = cluster_2_3_enrichment$Count)
write.table(cluster_2_3_enrichment,file='cluster_2_3_enrichment.csv')

cluster_2_3_with_pink_enrichment <- enrichDO(cluster_2_3_genes_with_pink, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
cluster_2_3_with_pink_enrichment <- data.frame(ID = cluster_2_3_with_pink_enrichment$ID, Description = cluster_2_3_with_pink_enrichment$Description, GeneRatio = cluster_2_3_with_pink_enrichment$GeneRatio, BgRatio = cluster_2_3_with_pink_enrichment$BgRatio, pvalue = cluster_2_3_with_pink_enrichment$pvalue, p.adjust = cluster_2_3_with_pink_enrichment$p.adjust, qvalue = cluster_2_3_with_pink_enrichment$qvalue, geneID = cluster_2_3_with_pink_enrichment$geneID, Count = cluster_2_3_with_pink_enrichment$Count)
write.table(cluster_2_3_with_pink_enrichment,file='cluster_2_3_with_pink_enrichment.csv')


# Plotting the results:

# had to first redefine the variables, it needs to be in the form of an S4 object
brain_upreg_enrichment <- enrichDO(brain_upreg_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
uniformly_expressed_enrichment <- enrichDO(uniformly_expressed_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
cluster_1_enrichment <- enrichDO(cluster_1_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
cluster_2_3_enrichment <- enrichDO(cluster_2_3_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)
cluster_2_3_with_pink_enrichment <- enrichDO(cluster_2_3_genes_with_pink, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", universe=ndd_genes, minGSSize=5, readable=TRUE)

dot <- dotplot(brain_upreg_enrichment, showCategory=10)
ggsave(path = "plots/DO_enrichment/ndd_background/", filename = "brain_upreg_enrichment_dotplot.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

# dot <- dotplot(uniformly_expressed_enrichment, showCategory=10)
# ggsave(path = "plots/DO_enrichment/ndd_background/", filename = "uniformly_expressed_enrichment_dotplot.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(cluster_1_enrichment, showCategory=10)
ggsave(path = "plots/DO_enrichment/ndd_background/", filename = "cluster_1_enrichment_dotplot.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

# dot <- dotplot(cluster_2_3_enrichment, showCategory=10)
# ggsave(path = "plots/DO_enrichment/ndd_background/", filename = "cluster_2_3_enrichment_dotplot.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(cluster_2_3_with_pink_enrichment, showCategory=10)
ggsave(path = "plots/DO_enrichment/ndd_background/", filename = "cluster_2_3_with_pink_enrichment_dotplot.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')


# and now for the background being all genes:

general_ndd_enrichment <- enrichDO(ndd_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE) #universe can be set to genes, or just left out, I think it gives us the same results
brain_upreg_enrichment_general <- enrichDO(brain_upreg_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
uniformly_expressed_enrichment_general <- enrichDO(uniformly_expressed_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
cluster_1_enrichment_general <- enrichDO(cluster_1_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
cluster_2_3_enrichment_general <- enrichDO(cluster_2_3_genes, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)
cluster_2_3_with_pink_enrichment_general <- enrichDO(cluster_2_3_genes_with_pink, ont="DO", pvalueCutoff = 0.05, pAdjustMethod="BH", minGSSize=5, readable=TRUE)

dot <- dotplot(general_ndd_enrichment, showCategory=10)
ggsave(path = "plots/DO_enrichment/general_background/", filename = "ndd_genes_enrichment_dotplot_general_background.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(brain_upreg_enrichment_general, showCategory=10)
ggsave(path = "plots/DO_enrichment/general_background/", filename = "brain_upreg_enrichment_dotplot_general_background.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(uniformly_expressed_enrichment_general, showCategory=10)
ggsave(path = "plots/DO_enrichment/general_background/", filename = "uniformly_expressed_enrichment_dotplot_general_background.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(cluster_1_enrichment_general, showCategory=10)
ggsave(path = "plots/DO_enrichment/general_background/", filename = "cluster_1_enrichment_dotplot_general_background.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(cluster_2_3_enrichment_general, showCategory=10)
ggsave(path = "plots/DO_enrichment/general_background/", filename = "cluster_2_3_enrichment_dotplot_general_background.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

dot <- dotplot(cluster_2_3_with_pink_enrichment_general, showCategory=10)
ggsave(path = "plots/DO_enrichment/general_background/", filename = "cluster_2_3_with_pink_enrichment_dotplot_general_background.png", dot, width = 10, height = 5, dpi = 150, units = "in", device='png')

# Semantic similarity analysis! (I will skip this for now)

# # first between cluster_1 and cluster 2_3, the background here has to be general because otherwise we have no significant results for cluster_1!!!
# 
# a <- c(cluster_1_enrichment_general$ID)
# b <- c(cluster_2_3_enrichment_general$ID)
# 
# sim <- doSim(a, b) # I did not specify measure parameter, I let them pick the default
# rownames(sim) <- c(cluster_1_enrichment_general$Description)
# colnames(sim) <- c(cluster_2_3_enrichment_general$Description)
# 
# simgraph <- simplot(sim, color.low="white", color.high="red", labs=TRUE, digits=2, labs.size=3, font.size=13, xlab="Kidney, liver and adrenal gland", ylab="Heart and skeletal muscle")
# ggsave(path = "plots/DO_enrichment/semantic_similarity", filename = "cluster_1_vs_cluster_2_3_general_background.png", simgraph, width = 10, height = 5, dpi = 150, units = "in", device='png')
# 
# # we can do the same thing, but with the genes!
# 
# # upregulated in the brain vs upregulated in the spine - could not do that because I have no significant results for the spine
# 
# # and now upregulated in the brain vs uniformly expressed, with the background being NDD genes
# 
# a <- c(brain_upreg_enrichment$ID)
# b <- c(uniformly_expressed_enrichment$ID)
# 
# sim <- doSim(a, b)
# rownames(sim) <- c(brain_upreg_enrichment$Description)
# colnames(sim) <- c(uniformly_expressed_enrichment$Description)
# 
# simgraph <- simplot(sim, color.low="white", color.high="red", labs=TRUE, digits=2, labs.size=2, font.size=8, xlab="Uniformly expressed", ylab="Upregulated in the brain")
# ggsave(path = "plots/DO_enrichment/semantic_similarity", filename = "upregulated_in_the_brain_vs_uniformly_expressed_ndd_background.png", simgraph, width = 10, height = 5, dpi = 150, units = "in", device='png')
# 
# # and now upregulated elsewhere vs uniformly expressed, with the background being all genes
# 
# a <- c(upregulated_elsewhere_excl_enrichment_general$ID)
# b <- c(uniformly_expressed_enrichment_general$ID)
# 
# sim <- doSim(a, b)
# rownames(sim) <- c(upregulated_elsewhere_excl_enrichment_general$Description)
# colnames(sim) <- c(uniformly_expressed_enrichment_general$Description)
# 
# simgraph <- simplot(sim, color.low="white", color.high="red", labs=TRUE, digits=2, labs.size=1, font.size=7, xlab="Uniformly expressed", ylab="Upregulated elsewhere")
# ggsave(path = "plots/DO_enrichment/semantic_similarity", filename = "upregulated_elsewhere_vs_uniformly_expressed_general_background.png", simgraph, width = 10, height = 5, dpi = 300, units = "in", device='png')

# I commented out whatever has no significant results!

