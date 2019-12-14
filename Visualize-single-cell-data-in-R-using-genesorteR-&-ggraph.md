There are many ways to visualize single cell RNA-Seq and ATAC-Seq data. The most popular ones are 1) dimensionality reduction algorithms like [UMAP](https://umap-learn.readthedocs.io/en/latest/) and 2) as networks where similar cells are connected to each other. The latter approach is implemented in the [scanpy](https://scanpy.readthedocs.io/en/stable/) python package, which seems to default to using the [ForceAtlas2](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0098679) network layout algorithm for the [PAGA draw_graph () method](https://scanpy.readthedocs.io/en/stable/api/scanpy.tl.paga.html). 

In this tutorial, we will explore a somewhat different way to visualize the results of single cell data analysis. The main motivation is to produce somewhat less overwhelming, easier to interpret plots. Also, we would like to highlight the single cell clustering results, since most downstream analyses focuses on the cell cluster level rather than on the single cell level.

The main idea is to check the correlation between cell clusters. We can then "convert" a correlation matrix into a network representation of relationships between cell clusters. Once we have a network, we can use network layout algorithms to visualize the results.

Let's get going...

# What do we need?

We will use four main R packages: 
- [Seurat](https://satijalab.org/seurat/) (to process and cluster data)
- [genesorteR](https://github.com/mahmoudibrahim/genesorteR) (to build the correlation network)
- [igraph](https://igraph.org/r/) and [ggraph](https://github.com/thomasp85/ggraph) (to visualize the cluster correlation network). 

Please check the installation instructions for these packages on their websites.

We will use example data for this tutorial, which you can download [from here](https://dl.dropboxusercontent.com/s/7n1w95quu36sfgc/pbmc3k_filtered_gene_bc_matrices.tar.gz). Be sure to decompress the file before proceeding to Step One.

If you already have your own data that you clustered with Seurat or any other method, you can proceed directly to Step Two.


# Step One: Cluster Cells

First, we load the raw scRNA-Seq expression matrix in R and cluster it using Seurat. This part follows exactly the tutorial [here](https://satijalab.org/seurat/v3.1/pbmc3k_tutorial.html) (is a shorter version of it actually) up to the clustering part. 

```R
library(dplyr)
library(Seurat)

# Load the PBMC dataset
pbmc.data = Read10X(data.dir = "../filtered_gene_bc_matrices/hg19")

# Initialize the Seurat object with the raw (non-normalized) data
pbmc = CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)

#Mitochondrial reads percent
pbmc[["percent.mt"]] = PercentageFeatureSet(pbmc, pattern = "^MT-")

# QC cell filtering based on the number of genes detected and mitochondrial percent
pbmc = subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

#Normalize data
pbmc = NormalizeData(pbmc)

#Find highly variable genes
pbmc = FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)

#Linear Scaling of the data
all.genes = rownames(pbmc)
pbmc = ScaleData(pbmc, features = all.genes)

#Run dimensionality reduction based on the highly variable genes identified above
pbmc = RunPCA(pbmc, features = VariableFeatures(object = pbmc))

#Build a k-nearest neighbour cell-cell graph based on the top 10 PCA dimensions from the previous step
pbmc = FindNeighbors(pbmc, dims = 1:10)

#Cluster the cells (using the Louvain network community finding algorithm)
pbmc = FindClusters(pbmc, resolution = 0.5)
```
The result of this code is 2638 cells, split over 9 clusters. 

Seurat stores the normalized expression matrix at `pbmc@assays$RNA@data` as a sparse [dgCMatrix](https://stat.ethz.ch/R-manual/R-devel/library/Matrix/html/dgCMatrix-class.html). It stores the cluster labels at `Idents(pbmc)`. We need those two things as input to genesorteR in Step Two.


# Step Two: Build Cell Cluster Correlation Network

We start by running genesorteR's main function `sortGenes`. This function combines the gene expression matrix and the cell clustering information to produce a specificity score for each gene in each cell cluster. This score expresses the expression level and uniqueness of the gene to this cluster. It is wicked fast even for large cell numbers!

```R
library(genesorteR)

#calculate gene-cluster specificity scores
sg = genesorteR::sortGenes(pbmc@assays$RNA@data, Idents(pbmc))
```

The specificity scores are stored in `sg$specScore`. 

Next, we can define highly variable genes between cell clusters, and use those genes to correlate clusters by specificity scores.

```R
#get highly variable genes between cell clusters
pv = genesorteR::getPValues(sg)
hvg = names(which(apply(pv$adjpval, 1, function(x) any(x < 0.05))))

#calculate cluster correlations based on highly variable genes
pc = genesorteR::plotCorrelationHeat(sg, markers = hvg, outs = TRUE)$corr

#set diagonal entries to 0 (network lingo: no self-loops)
diag(pc) = 0

#set negative entries to 0 (if two clusters' correlation is below 0.1, they are not connected. You can experiment with different cutoffs.)
pc[pc < 0.1] = 0
```

The `plotCorrelationHeat()` function will produce a heatmap like the one below showing the relationships between the cell clusters. We will now convert this matrix to a graph (for all practical purposes here, "graph" means "network").


![Single cell cluster correlation network](https://dl.dropboxusercontent.com/s/wawa15msqe9pfh3/correlation_heatmap.png?dl=0)

# Step Three: Visualize the Correlation Network

The matrix stored in `pc` is essentially a weighted [adjacency matrix](https://en.wikipedia.org/wiki/Adjacency_matrix), which defines a network. We will need this as input to igraph and ggraph in Step Three.

We will convert `pc` into an igraph object, since ggraph understands igraph objects. Then we will use ggraph to layout and plot the network. ggraph works with [ggplot](https://ggplot2.tidyverse.org/)-like syntax.

```R
library(igraph)
library(ggraph)


#create an igraph network object from the weighted adjacency matrix stored in pc
net = igraph::graph_from_adjacency_matrix(pc, weighted = TRUE)

#remove multiple edges (meaning keep only one connection between each two cell clusters)
net = igraph::simplify(net, edge.attr.comb = "max")

#let's give the clusters names (identified in the Seurat tutorial)
cluster_name = c("Naive T", "Memory T", "CD14+ Mono", "B", "CD8+ T", "FCGR3A+ Mono", "NK", "DC", "Platelet")

#Some information to use in our plots
Correlation = E(net)$weight
Percent_of_Cells = as.vector(sg$classProb*100)
 
#plot network with ggraph
set.seed(111)
lay = ggraph::create_layout(net, layout = "fr")
ggraph(lay) + 
  geom_edge_link(aes(alpha = Correlation), edge_colour = "gray") + 
  geom_node_point(aes(size = Percent_of_Cells), colour = "black") + 
  geom_node_text(aes(label = cluster_name), repel=TRUE) +
  theme(panel.background = element_blank())
```  
![Single cell cluster correlation network](https://dl.dropboxusercontent.com/s/etepq9uup9t6ybt/corrNet_bw.png?dl=0)

We can also color the clusters by some other information. Here we can use the major immune cell types

```R
#we define the type of each cluster manually
cluster_type = c("Lymphoid","Lymphoid","Myeloid","Lymphoid","Lymphoid","Myeloid","Lymphoid","Myeloid","Myeloid")

#we give each type a different color
cluster_type_color = c("steelblue","tomato")[match(cluster_type,c("Lymphoid","Myeloid"))]
```

Now we plot the network again but with Lymphoid/Myeloid colors

```R
set.seed(111)
lay = create_layout(net, layout = "fr")
ggraph(lay) + 
  geom_edge_link(aes(alpha = Correlation), edge_colour = "gray") + 
  geom_node_point(aes(size = Percent_of_Cells), colour = cluster_type_color) + 
  geom_node_text(aes(label = cluster_name), repel=TRUE) +
  theme(panel.background = element_blank())
```

![Single cell cluster two-color correlation network](https://dl.dropboxusercontent.com/s/fa3v38ofifl51xo/corrNet_color.png?dl=0)

## Hints

* you can also visualize average gene-cluster expression values or specificity scores of your genes on the same network

* There are many other ways to plot networks in R, check igraph's own plotting functions, [ggnet2](https://briatte.github.io/ggnet/) and [networkD3](https://christophergandrud.github.io/networkD3/) which makes interactive widgets!


## Questions or Corrections or Comments?

* send me an email [here](http://scr.im/jammpro) 
* reach out on [twitter](https://twitter.com/ur_fav_gene)

