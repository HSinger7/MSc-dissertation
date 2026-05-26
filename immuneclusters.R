getwd()
workingDir= "/Users/lenyasinger/Desktop/UKDRI/Own WGCNA!/Keren-Shaul"
setwd(workingDir)
library(WGCNA)
library(readxl)
options(stringsAsFactors = FALSE)

#1. Data Processing 
KS_data="immuneclusters.csv" 
KS_data=read.csv(KS_data, row.names = 1, check.names = FALSE)
dim(KS_data)
names(KS_data)

KS_data_expr = as.data.frame(t(KS_data)) #now have genes as column names 

gsg=goodSamplesGenes(KS_data_expr, verbose=3)
gsg$allOK 
if (!gsg$allOK) {
  KS_data_expr = KS_data_expr[gsg$goodSamples, gsg$goodGenes]
}

sampleTree = hclust(dist(KS_data_expr), method = "average")
sizeGrWindow(12,9)
par(cex=0.6)
par(mar = c(0,4,2,0)) 
plot(sampleTree, main= "Sample clustering to detect outliers", sub="", xlab="", 
     cex.lab = 1.5, cex.axis= 1.5, cex.main = 2)

'#find the appropriate height for the cut
#Dynamic Tree Cut Method 
install.packages("lme4")
library(lme4)
install.packages("dynamicTreeCut")
library(dynamicTreeCut)
hc = hclust(dist(KS_data_expr))
h_dynamic = max(hc$height[which(diff(sort(hc$height))>0.1)])
print(paste("Dynamic Tree Cut h:", round(h_dynamic,2)))                         #this was 71.28 
abline(h=h_dynamic, col="blue", lwd=2, lty=2)                                  #DTC-based lne 

#MAD Method = 
heights = hc$height
mad_height = mad(heights)
h_optimal = median(heights) + (2*mad_height)
print(paste("MAD-based h:", round(h_optimal, 2)))                            #this was 115.28 
abline(h = h_optimal, col = "red", lwd = 2, lty = 2)'                         #MAD-based line 

#using the blue one to keep all the clusters since I don't know which one DAB2 will be most important in! 

# Determine cluster under the line
clust = cutreeStatic(sampleTree, cutHeight = 71.28, minSize = 10)
table(clust)
keepSamples = (clust==0) #this cluster had the most samples (all of them lol)
datExpr = KS_data_expr[keepSamples, ]
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)

#Coefficient of variance --> reduce number of genes to most variable ones
gene_means = apply(datExpr, 2, mean, na.rm=TRUE)
gene_sds = apply(datExpr, 2, sd, na.rm=TRUE)
CV = (gene_sds/gene_means)*100
filtered_genes = names(CV)[CV>=5]
filtered_genes <- intersect(filtered_genes, colnames(datExpr))
datExpr_filtered <- datExpr[, filtered_genes]
sorted_genes = names(sort(CV[filtered_genes], decreasing = TRUE))
top_variable_genes = sorted_genes[1:min(15000, length(sorted_genes))]           
datExpr_final = datExpr[, top_variable_genes]
dim(datExpr_final)  


#2. Network construction? 
#Soft-threshold powers 
powers = c(c(1:10), seq(from = 12, to=20, by=2))
sft = pickSoftThreshold(datExpr_final, powerVector = powers, verbose = 5)      
sizeGrWindow(9, 5)
par(mfrow = c(1,2))
cex1 = 0.9

# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red");
# this line corresponds to using an R^2 cut-off of h
abline(h=0.90,col="red")

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")

sft$fitIndices[,1:2] # --> or 3, to see the exact values of which power reaches threshold first
# so you're not just going off of vibes (increase accuracy)

softPower = 5 #none of them reach 0.9 but 5 is where it starts to curve 
adjacency = adjacency(datExpr_final, power = softPower)                         
TOM = TOMsimilarity(adjacency) #this takes forever to run 
dissTOM = 1-TOM   

# Call the hierarchical clustering function
geneTree = hclust(as.dist(dissTOM), method = "average")
# Plot the resulting clustering tree (dendrogram)
sizeGrWindow(12,9)
plot(geneTree, xlab="", sub="", main = "Gene clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04)

#3. Module identification using dynamic tree cut:
minModuleSize = 30  
dynamicMods = cutreeDynamic(dendro = geneTree, distM = dissTOM,
                            deepSplit = 2, pamRespectsDendro = FALSE,
                            minClusterSize = minModuleSize);
table(dynamicMods)
dynamicColors = labels2colors(dynamicMods)
table(dynamicColors)

# Plot the dendrogram and colors underneath
sizeGrWindow(8,6)
plotDendroAndColors(geneTree, dynamicColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")

#6. identify which module DAB2 is in 
geneNames = colnames(datExpr_final) #make sure this is colnames since genes are column names
dab2_index = which(geneNames == "Dab2")
dab2_module = dynamicColors[dab2_index]
print(paste("DAB2 is in module:", dab2_module)) #it's in green! 

#7. Identify significant genes (renamed geneNames to probes bc that's what Dervis had)
probes = colnames(datExpr_final)
inModule = (dynamicColors == dab2_module)
modProbes = probes[inModule]
modColors = dynamicColors[inModule]
length(modProbes) #1110 

'Ran this to find Dab2s positioning --> 270 
IMConn = softConnectivity(datExpr_final[,modProbes])
names(IMConn) = modProbes
IMConn["Dab2"]
ranked = sort(IMConn, decreasing = TRUE)
which(names(ranked) == "Dab2")'

IMConn = softConnectivity(datExpr_final[, modProbes])
nTop = 300
topIndices = order(IMConn, decreasing = TRUE)[1:nTop]
topProbes = modProbes[topIndices]
topColors = modColors[topIndices]
length(topProbes) #should be 300 if this worked 
length(topColors) #should also be 300 

modTOM = TOM[inModule, inModule]
dimnames(modTOM) = list(modProbes, modProbes)
topTOM=modTOM[topProbes, topProbes]

#FIND TOP DAB MOST CONNECTED IN R  
dab2neighbors = modTOM["Dab2", ]
dab2neighbors_sorted = sort(dab2neighbors, decreasing = TRUE)
names(dab2neighbors_sorted)
View(dab2neighbors_sorted)

#make graph 
library(tidyverse)
dab2_df = data.frame(
  gene = names(dab2neighbors_sorted), 
  weight = as.numeric(dab2neighbors_sorted))

dab2_df_top = dab2_df %>%
  filter(gene != "Dab2") %>%
  slice_max(order_by = weight, n=50) %>% #changed this from 50 (for table) or 1100 for peritable 
  arrange(weight)

dab2_df_top$gene <- factor(dab2_df_top$gene, levels = dab2_df_top$gene)

ggplot(dab2_df_top, aes(x = "DAB2 connectivity", y = gene, fill = weight)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  labs(
    title = "Top 50 Genes Co-expressed with DAB2 across all \n immune clusters, from Keren-Shaul et al. (2017)",
    x = "",
    y = "Gene name",
    fill = "Strength of connectivity"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

#which immunecluster is DAB2 most highly expressed in?
dab2_expr = datExpr[, "Dab2"]   # vector of DAB2 expression across 10 clusters
names(dab2_expr) = rownames(datExpr)  # Make sure clusters have rownames

# Which cluster has the highest DAB2 expression?
highest_DAB2_expression_cluster = names(which.max(dab2_expr))
dab2_expr
highest_DAB2_expression_cluster

#save the genes from the top cluster into its own dataframe
dab2_peri_genes = datExpr[highest_DAB2_expression_cluster, , drop = FALSE]
dab2_peri_genes_t = data.frame(
  gene = colnames(dab2_peri_genes), 
  expression = as.numeric(dab2_peri_genes[1,]))

#dab2_peri_genes_sorted = dab2_peri_genes_t[order(dab2_peri_genes_t$expression, decreasing = TRUE)]


#TOP 50 GENES IN CLUSTER BY EXPRESSION 
dab2_peri_genes_top50 = dab2_peri_genes_t[order(dab2_peri_genes_t$expression, decreasing = TRUE), ][1:50, ]
View(dab2_peri_genes_top50) 

dab2_peri_genes_top50$gene = factor(
  dab2_peri_genes_top50$gene, 
  levels = rev(dab2_peri_genes_top50$gene[order(dab2_peri_genes_top50$expression, decreasing = TRUE)]
))
#which(dab2_peri_genes_top50 == "Dab2") --> Dab2 is in position 266/34016 
 
ggplot(dab2_peri_genes_top50, aes(x = expression, y = gene, fill = expression)) +
  geom_col(color = "white") +
  #geom_text(aes(label = round(expression,2)), position = position_nudge(x=2.5) ,  colour = "red")+
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  labs(
    title = "Top 50 Genes in Perivascular Macrophage cluster, sorted by expression \n from Keren-Shaul et al. (2017)", 
    x = "",
    y = "Gene name",
    fill = "Expression (UMI)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 13),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(), 
       )


#trying something new 
dab2_df_top_p = dab2_df %>%
  filter(gene != "Dab2") %>%
  slice_max(order_by = weight, n=1100) %>% #changed this from 50 (for table) or 1100 for peritable 
  arrange(weight)


dab2_peri_connectivity <- merge(
  dab2_df_top_p,     # from TOM
  dab2_peri_genes_t,         # perivascular expression
  by = "gene"
)

# 3. Sort by perivascular expression, highest first
dab2_peri_connectivity_sorted <- dab2_peri_connectivity[order(-dab2_peri_connectivity$expression), ]
top_50_dab2xperi_expression = dab2_peri_connectivity_sorted[1:50, ]

#sort by connectivity, highest first 
dab2_peri_connectivity_sorted_w <- dab2_peri_connectivity[order(-dab2_peri_connectivity$weight), ]
top_50_dab2xperi_weight = dab2_peri_connectivity_sorted_w[1:50, ]

#slay this worked ^ lets get plotting bitch!!!!!! 
library(ggplot2)
library(ggrepel)

#overlap dataset 
ggplot(top_50_dab2xperi_expression, aes(x = expression, y = weight)) +
  geom_point(color = "steelblue", size = 3, alpha = 0.8) +
  geom_text_repel(aes(label = gene), size = 3, max.overlaps = 15) +  # labels for clarity
  theme_minimal() +
  labs(
    title = "Top 50 Genes Overlapping DAB2 Connectivity & Perivascular Expression",
    x = "Perivascular Expression (average UMI count)",
    y = "TOM Connectivity to DAB2"
  ) +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 12)
  )







#GENE ONTOLOGY TIME! 
library(tidyr)
library(tibble)
library(dplyr)
library(tidyverse)
if (!requireNamespace("org.Mm.eg.db", quietly = TRUE))
  BiocManager::install("org.Mm.eg.db", force = TRUE)
library(org.MM.eg.db)
library(dplyr)

module_genes = dab2_peri_genes_t[[1]] #genes in module 
background_genes = colnames(datExpr_final) #all genes 

#BiocManager::install("gprofiler2", force = TRUE)

gostres <- gost(query = module_genes, 
                organism = "mmusculus", ordered_query = FALSE, 
                multi_query = FALSE, significant = TRUE, exclude_iea = FALSE, 
                measure_underrepresentation = FALSE, evcodes = TRUE, 
                user_threshold = 0.05, correction_method = "g_SCS", 
                domain_scope = "annotated", custom_bg = background_genes, 
                numeric_ns = "", sources = NULL, as_short_link = FALSE, highlight = TRUE)
names(gostres)
head(gostres$result)

publish_gosttable(
  gostres,
  highlight_terms = NULL,
  use_colors = TRUE,
  show_columns = c("source", "term_name", "term_size", "intersection_size", "intersection"),
  ggplot = TRUE
)

results = gostres$result
colnames(results)
results[, c("term_name", "intersection_size", "intersection")]

# View first few pathways + genes
results[, c("term_name", "intersection")]

# If you want them as actual vectors instead of a single string:
results$intersection_genes <- strsplit(results$intersection, ",")


ggplot(results, aes(x = reorder(term_name, -log10(p_value)), 
                    y = -log10(p_value), 
                    fill = intersection_size)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = intersection_size), vjust = 2, hjust=2, colour = "white")+
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  coord_flip() +
  labs(
    title = "Top Enriched Pathways with DAB2 (Keren-Shaul et al., 2017)",
    x = "Pathway",
    y = "-log10(p-value)",
    fill = "Gene Count"
  ) +
  theme_minimal(base_size = 12)


'''#ranked bar 
library(tidyr)
top_50_long <- top_50_dab2xperi_expression %>%
  pivot_longer(cols = c(expression, weight),
               names_to = "metric", values_to = "value")

ggplot(top_50_long, aes(x = reorder(gene, value), y = value, fill = metric)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +
  coord_flip() +  # flip so genes are readable
  scale_fill_manual(values = c("expression" = "steelblue", "weight" = "orange")) +
  theme_minimal() +
  labs(
    title = "Top 50 Genes — Perivascular Expression & DAB2 Connectivity",
    x = "Gene",
    y = "Value",
    fill = "Metric"
  )


#heatmap --> i dont like it there is huge variability 
library(reshape2)
top_50_melt <- melt(top_50_dab2xperi_expression, id.vars = "gene")

ggplot(top_50_melt, aes(x = variable, y = reorder(gene, value), fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  theme_minimal() +
  labs(
    title = "Heatmap of Perivascular Expression & DAB2 Connectivity",
    x = "Metric",
    y = "Gene"
  )'''