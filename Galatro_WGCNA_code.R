getwd()
workingDir= "/Users/lenyasinger/Desktop/UKDRI/Own WGCNA!/Galatro (2024)"
setwd(workingDir)
library(WGCNA)
library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(tidyverse)
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db", force = TRUE)
library(org.Hs.eg.db)

options(stringsAsFactors = FALSE)

#1. Data Processing 
Gal_data="GSE99074.csv" 
Gal_data=read.csv(Gal_data, row.names = 1, check.names = FALSE)
dim(Gal_data)
names(Gal_data)
View(Gal_data)

LenDatExpr=as.data.frame(t(Gal_data))
names(LenDatExpr)
View(LenDatExpr)
#rownames(LenDatExpr)=LenDatExpr[,1]
#LenDatExpr=LenDatExpr[,-1] 
#names(LenDatExpr) 

#check that there aren't excessive missing values 
gsg=goodSamplesGenes(LenDatExpr, verbose=3)
gsg$allOK #TRUE = all genes have passed the cuts

#2. Sample Clustering & Outlier Detection
sampleTree = hclust(dist(LenDatExpr), method = "average")
sizeGrWindow(12,9)
par(cex=0.6)
par(mar = c(0,4,2,0)) 
plot(sampleTree, main= "Sample clustering to detect outliers", sub="", xlab="", 
     cex.lab = 1.5, cex.axis= 1.5, cex.main = 2)

#find the appropriate height for the cut
#Dynamic Tree Cut Method 
install.packages("lme4")
library(lme4)
install.packages("dynamicTreeCut")
library(dynamicTreeCut)
hc = hclust(dist(LenDatExpr))
h_dynamic = max(hc$height[which(diff(sort(hc$height))>0.1)])
print(paste("Dynamic Tree Cut h:", round(h_dynamic,2)))                         #this was 542.17
abline(h=h_dynamic, col="blue", lwd=2, lty=2)                                  #DTC-based lne 

#MAD Method = 
heights = hc$height
mad_height = mad(heights)
h_optimal = median(heights) + (2*mad_height)
print(paste("MAD-based h:", round(h_optimal, 2)))                            #this was 308.33 
abline(h = h_optimal, col = "red", lwd = 2, lty = 2)                            # MAD-based line


# Determine cluster under the line
clust = cutreeStatic(sampleTree, cutHeight = 308.33, minSize = 10)
table(clust)
keepSamples = (clust==1) #this cluster had the most samples
datExpr = LenDatExpr[keepSamples, ]
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)

#Coefficient of variance --> reduce number of genes to most variable ones
gene_means = apply(datExpr, 2, mean, na.rm=TRUE)
gene_sds = apply(datExpr, 2, sd, na.rm=TRUE)
CV = (gene_sds/gene_means)*100
filtered_genes = names(CV)[CV>=5]
datExpr_filtered = datExpr[, filtered_genes]
sorted_genes = names(sort(CV[filtered_genes], decreasing = TRUE))
top_variable_genes = sorted_genes[1:min(15000, length(sorted_genes))]           
datExpr_final = datExpr_filtered[, top_variable_genes]           
dim(datExpr_final)                                                              #picks the 15000 genes with highest CV

#2. Network construction? 
#Soft-threshold powers 
powers = c(c(1:10), seq(from = 12, to=20, by=2))
sft = pickSoftThreshold(datExpr_final, powerVector = powers, verbose = 5)       #takes some time to run bc it works on all 15000 genes   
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
# so you're not just going off of visuals (increase accuracy)

softPower = 6 #none of them reach 0.9 but 6 is where it starts to curve 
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

#4. Module Eigengenes 
MEList = moduleEigengenes(datExpr_final, colors = dynamicColors)
MEs = MEList$eigengenes
# Calculate dissimilarity of module eigengenes
MEDiss = 1-cor(MEs);
# Cluster module eigengenes
METree = hclust(as.dist(MEDiss), method = "average");
# Plot the result
sizeGrWindow(7, 6)
plot(METree, main = "Clustering of module eigengenes",
     xlab = "", sub = "")
MEDissThres = 0.25                                     #correlation above 0.75 will be will be merged
# Plot the cut line into the dendrogram
abline(h=MEDissThres, col = "red")

merge = mergeCloseModules(datExpr_final, dynamicColors, cutHeight = MEDissThres, verbose = 3)

# The merged module colors
mergedColors = merge$colors;
# Eigengenes of the new merged modules:
mergedMEs = merge$newMEs;
sizeGrWindow(12, 9)
#pdf(file = "Plots/geneDendro-3.pdf", wi = 9, he = 6)
plotDendroAndColors(geneTree, cbind(dynamicColors, mergedColors),
                    c("Dynamic Tree Cut", "Merged dynamic"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)

#6. identify which module DAB2 is in 
geneNames = colnames(datExpr_final) #make sure this is colnames since genes are column names
dab2_ensembl_id = "ENSG00000153071"
dab2_index = which(geneNames == "ENSG00000153071")
dab2_module = dynamicColors[dab2_index]
print(paste("DAB2 is in module:", dab2_module))
if (length(dab2_index)== 0) {
  stop(paste("Error: DAB2 is not found in this dataset. Sorry!"))
}

#6.5. identify which module LRP6 is in 
#Jan 27th = adding this to look at LRP6 
geneNames = colnames(datExpr_final) #make sure this is colnames since genes are column names
lrp6_ensembl_id = "ENSG00000070018"
lrp6_index = which(geneNames == "ENSG00000070018")
lrp6_module = dynamicColors[lrp6_index]
print(paste("LRP6 is in module:", lrp6_module)) #GREEN ! 
if (length(lrp6_index)== 0) {
  stop(paste("Error: LRP6 is not found in this dataset. Sorry!"))
}

#DAB2 = ENSG00000153071 
#LRP6 = ENSG00000070018

#7. Identify significant genes (renamed geneNames to probes bc that's what Dervis had)
probes = colnames(datExpr_final)
inModule = (dynamicColors == dab2_module)
modProbes = probes[inModule]
modColors = dynamicColors[inModule]
length(modProbes) #102 

#7.5 = renaming this for LRP6 
probes = colnames(datExpr_final)
inModule = (dynamicColors == lrp6_module)
modProbes = probes[inModule]
modColors = dynamicColors[inModule]
length(modProbes) #636  

#8. Ran this to find Dab2s positioning --> 89th 
IMConn = softConnectivity(datExpr_final[,modProbes])
nTop = 102
topIndices = order(IMConn, decreasing = TRUE)[1:nTop]
topProbes = modProbes[topIndices]
topColors = modColors[topIndices]
length(topProbes) #should be 102 if this worked 
length(topColors) #should also be 102 

names(IMConn) = modProbes
IMConn["ENSG00000153071"]
ranked = sort(IMConn, decreasing = TRUE)
which(names(ranked) == "ENSG00000153071") #89/102 

modTOM = TOM[inModule, inModule]
dimnames(modTOM) = list(modProbes, modProbes)
topTOM=modTOM[topProbes, topProbes]


#8.5 = ran this to find LRP6's positioning --> 
IMConn = softConnectivity(datExpr_final[,modProbes])
nTop = 636
topIndices = order(IMConn, decreasing = TRUE)[1:nTop]
topProbes = modProbes[topIndices]
topColors = modColors[topIndices]
length(topProbes) #should be 636 if this worked --> might be too many and need to change to top 100 
length(topColors) #should also be 636 

names(IMConn) = modProbes
IMConn["ENSG00000070018"]
ranked = sort(IMConn, decreasing = TRUE)
which(names(ranked) == "ENSG00000070018") #514/636 --> practically, what does this mean?  

modTOM = TOM[inModule, inModule]
dimnames(modTOM) = list(modProbes, modProbes)
topTOM=modTOM[topProbes, topProbes]

#9. FIND TOP DAB MOST CONNECTED IN R  
dab2neighbors = modTOM["ENSG00000153071", ]
dab2neighbors_sorted = sort(dab2neighbors, decreasing = TRUE)
names(dab2neighbors_sorted)
View(dab2neighbors_sorted)

saveRDS(dab2neighbors_sorted, file = "dab2neighbors_sorted")

#9.5 find LRP6 most connected in R 
lrp6neighbors = modTOM["ENSG00000070018", ]
lrp6neighbors_sorted = sort(lrp6neighbors, decreasing = TRUE)
names(lrp6neighbors_sorted)
View(lrp6neighbors_sorted)

#saveRDS(lrp6neighbors_sorted, file = "lrp6neighbors_sorted")

#rename from ENSGIDs to actual gene names (Melissa code)
#rm(list = ls())

# Your original counts matrix, Entrez IDs as rownames
'''library(tidyr)
library(tibble)
library(dplyr)
library(tidyverse)
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db", force = TRUE)
library(org.Hs.eg.db)
library(dplyr)'''

# Step 1: Your counts matrix, with Entrez IDs as rownames
# (Make sure counts is loaded and rownames(counts) are Entrez IDs)
#dab2neighbors_sorted = readRDS("dab2neighbors_sorted")
#ensembl_ids <- names(dab2neighbors_sorted)
ensembl_ids <- names(lrp6neighbors_sorted) #adding new lines for lrp6 - comment out as needed
all_genes_renamed = names(datExpr_final[0,])

# Step 2: Map Entrez IDs to gene symbols
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = ensembl_ids,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

all_gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = all_genes_renamed,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

# Step 3: Add gene symbols as a column to counts data frame
#counts_df <- as.data.frame(dab2neighbors_sorted) #dab2 
counts_df <- as.data.frame(lrp6neighbors_sorted) #lrp6
counts_df$gene_symbol <- gene_symbols

all_genes_df = as.data.frame(all_gene_symbols)
all_genes_df$all_genes_symbols = all_gene_symbols

# Step 4: Remove rows where gene symbol is NA (no mapping)
counts_df <- counts_df[!is.na(counts_df$gene_symbol), ]
all_genes_df = all_genes_df[!is.na(all_genes_df$all_gene_symbols), ]

new_genes_id <- row.names(all_genes_df)
new_genes_id <- as.data.frame(new_genes_id)
new_all_genes_id <- cbind(all_genes_df, new_genes_id)

all_gene_names <- as.vector(new_all_genes_id$all_gene_symbols)

# Step 5: Collapse duplicate gene symbols by summing counts
counts_collapsed <- counts_df %>%
  group_by(gene_symbol) %>%
  summarise(across(everything(), sum))

# Step 6: Set gene_symbol as rownames and remove the gene_symbol column
counts_mat <- as.data.frame(counts_collapsed)
rownames(counts_mat) <- counts_mat$gene_symbol
counts_mat$gene_symbol <- NULL

# Now counts_mat has unique gene symbols as rownames and summed counts

# Step 7: Check the result
head(counts_mat)
dim(counts_mat)
View(counts_mat)

#final vector of all gene names (new from ensg)  is "all_gene_names"

#10.Make graphs (DAB2)
#library(tidyverse)
#counts_mat = counts_mat[,1]

dab2_df = data.frame(
  gene = rownames(counts_mat), 
  weight = counts_mat[[1]])

#dab2_df_top = load("dab2_df")
library(ggplot2)
dab2_df_top = dab2_df %>%
  filter(gene != "DAB2") %>%
  slice_max(order_by = weight, n=50) %>% #50 for graph, #102 FOR GENE ONTOLOGY 
  arrange(weight)

dab2_df_top$gene <- factor(dab2_df_top$gene, levels = dab2_df_top$gene)

ggplot(dab2_df_top, aes(x = "DAB2 connectivity", y = gene, fill = weight)) +
  geom_tile(color = "white") +
  #geom_text(aes(label = weight), colour = "white") +
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  labs(
    title = "Top 50 Genes Co-expressed with DAB2 \n (Galatro et al., 2017)",
    x = "",
    y = "Gene name",
    fill = "Strength of connectivity"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

#Gene ontology time!!! 
module_genes = dab2_df_top[[1]] #genes in module 
background_genes = all_gene_names #all genes 

#BiocManager::install("gprofiler2", force = TRUE)
library(gprofiler2)
gostres <- gost(query = module_genes, 
                organism = "hsapiens", ordered_query = FALSE, 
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
  #filename = "Galatro-2017-GPROFILER.png",
  ggplot = TRUE
)

results = gostres$result
colnames(results)
results[, c("term_name", "intersection_size", "intersection")]

# View first few pathways + genes
results[, c("term_name", "intersection")]

# If you want them as actual vectors instead of a single string:
results$intersection_genes <- strsplit(results$intersection, ",")

res_path1 = results$intersection_genes[[1]]
res_path2 = results$intersection_genes[[2]]
res_path3 = results$intersection_genes[[3]]
res_path4 = results$intersection_genes[[4]]



ggplot(results, aes(x = reorder(term_name, -log10(p_value)), 
                        y = -log10(p_value), 
                        fill = intersection_size)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = intersection_size), vjust = 2, hjust=2, colour = "white")+
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  coord_flip() +
  labs(
    title = "Top Enriched Pathways with DAB2 (Galatro et al, 2017)",
    x = "Pathway",
    y = "-log10(p-value)",
    fill = "Gene Count"
  ) +
  theme_minimal(base_size = 12)


#10.5: Make Graphs for LRP6 
lrp6_df = data.frame(
  gene = rownames(counts_mat), 
  weight = counts_mat[[1]])

#dab2_df_top = load("dab2_df")
library(ggplot2)
lrp6_df_top = lrp6_df %>%
  filter(gene != "LRP6") %>%
  slice_max(order_by = weight, n=50) %>% #50 for graph, #102 FOR GENE ONTOLOGY 
  arrange(weight)

lrp6_df_top$gene <- factor(lrp6_df_top$gene, levels = lrp6_df_top$gene)

ggplot(lrp6_df_top, aes(x = "LRP6 connectivity", y = gene, fill = weight)) +
  geom_tile(color = "white") +
  #geom_text(aes(label = weight), colour = "white") +
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  labs(
    title = "Top 20 Genes Co-expressed with LRP6 \n (Galatro et al., 2017)",
    x = "",
    y = "Gene name",
    fill = "Strength of connectivity"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

#Gene ontology time!!! 
module_genes = lrp6_df_top[[1]] #genes in module 
background_genes = all_gene_names #all genes 

#BiocManager::install("gprofiler2", force = TRUE)
library(gprofiler2)
gostres <- gost(query = module_genes, 
                organism = "hsapiens", ordered_query = FALSE, 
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
  show_columns = c("term_name", "term_size", "intersection_size", "intersection"), #removed 'source' column
  #filename = "Galatro-2017-GPROFILER.png",
  ggplot = TRUE
)

results = gostres$result
colnames(results)
results[, c("term_name", "intersection_size", "intersection")]

# View first few pathways + genes
results[, c("term_name", "intersection")]

# If you want them as actual vectors instead of a single string:
#results$intersection_genes <- strsplit(results$intersection, ",")

ggplot(results, aes(x = reorder(term_name, -log10(p_value)), 
                    y = -log10(p_value), 
                    fill = intersection_size)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = intersection_size), vjust = 2, hjust=2, colour = "white")+
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  coord_flip() +
  labs(
    title = "Top Enriched Pathways with LRP6 and \n its 20 most connected genes (Galatro et al, 2017)",
    x = "Pathway",
    y = "-log10(p-value)",
    fill = "Gene Count"
  ) +
  theme_minimal(base_size = 12)

'#EXPORT TO CYTOSCAPE 
modules = "floralwhite"
cyt = exportNetworkToCytoscape(modTOM, 
                               edgeFile = paste("June_1_CytoscapeInput-edges-", paste(modules, collapse="-"), ".txt", sep=""), 
                               nodeFile = paste("June_1_CytoscapeInput-nodes-", paste(modules, collapse="-"), ".txt", sep=""), 
                               weighted = TRUE, 
                               threshold = 0.02, 
                               nodeAttr = dynamicColors[inModule])'

