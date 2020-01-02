In this tutorial, we will go through a straightforward pipeline to go from gene expression and cell clustering information to pathway enrichment and Gene Ontology annotation in large single cell RNA-Seq (scRNA-Seq). This is by no means the only pipeline, but it's one that works well, is rather fast even on large data (many clusters and tens-hundreds of thousands of cells) and is easy to understand.

We will use the [Tabula Muris data](https://tabula-muris.ds.czbiohub.org/), which include scRNA-Seq data from many different mouse tissue. 


Let's get going...

# What do we need?

We will use four main R packages: 
- [TabulaMurisData](https://bioconductor.org/packages/release/data/experiment/html/TabulaMurisData.html) (to download the Tabula Muris data from within R)
- [genesorteR](https://github.com/mahmoudibrahim/genesorteR) (to define gene ranking per single cell cluster)
- [msigdbr](https://cran.r-project.org/web/packages/msigdbr/index.html) (to load [MSigDB](http://software.broadinstitute.org/gsea/msigdb/index.jsp) annotations directly within R)
- [clusterProfiler](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html) (to calculate and plot gene set enrichment analysis results) 

Please check the installation instructions for these packages on their websites.

If you already have your own data where you have clustered single cells, you can proceed directly to Step Two.


# Step One: Load Tabula Muris Data

```R
#download the 10x droplet Tabula Muris Data (this might take some time if you hadn't downloaded it before)
library(TabulaMurisData)
tabula_muris = TabulaMurisDroplet(metadata = TRUE)
tabula_muris = tabula_muris[["EH1617"]]
```

The tabula_muris object will be a [SingleCellExperiment](https://bioconductor.org/packages/release/bioc/html/SingleCellExperiment.html) object. It can be subsetted as one would normally subset matrices. Raw count data can be accessed like so: `counts(tabula_muris)`, which will return a sparse dgCMatrix. 

```R
#let's check how many cells and genes
dim(tabula_muris) #there are 70118 cells (in columns) and 23341 genes (in rows)
```

the Tabula Muris data is annotated at multiple levels including the tissue (organ) from which the data was obtained (which you can access via `tabula_muris$tissue`) and the cell type (which you can access via `tabula_muris$cell_ontology_class`). 

Some cell types are found in multiple tissues but some are found only in one tissue. So to obtain unique cell types/tissue annotation, we can do the following:

```R
#remove cells without an annotated cell type. This removes 15253 cells
tabula_muris = tabula_muris[,-(which(is.na(tabula_muris$cell_ontology_class)))]

#concatenate tissue and cell type annotation to obtain unique cell type/tissue assignments
tabula_muris$cell_type = paste0(tabula_muris$cell_ontology_class, " - ", tabula_muris$tissue)

#This gives us 76 unique cell types:
length(unique(tabula_muris$cell_type))
#76
```

# Step Two: Define Gene Markers for Each Single Cell Cluster

Our next step is to find markers for each cell cluster, to do so we will use genesorteR. genesorteR relies on a straightforward idea to obtain a specificity score for each gene in each cell cluster, the score is higher when a gene is more unique to the cell cluster (expressed only in this cluster) and is also expressed very often in the cluster.

```R
#run the main function in the genesorteR package, sortGenes()
library(genesorteR)
sg = genesorteR::sortGenes(counts(tabula_muris), tabula_muris$cell_type, binarizeMethod = "naive")
```

sortGenes will return the specificity scores as a dgCMatrix here: `sg$specScore`, with each column representing one cell cluster and each row representing a gene. We can explore a bit the ranking of genes per cluster:

```R
#print the top 2 gene markers per cell clusters. Returns a list of character vectors.
genesorteR::plotTopMarkerHeat(sg, top_n = 2, plotheat = FALSE, outs = TRUE)

#now let's calculate the correlation between all the different clusters based on the expression of the top 100 marker genes per cluster
corr = genesorteR::plotCorrelationHeat(sg, markers = unlist(plotTopMarkerHeat(sg, top_n = 100, plotheat = FALSE, outs = TRUE)), displayNumbers=FALSE, outs = TRUE)
```

![Single cell cluster correlation heatmap](https://dl.dropboxusercontent.com/s/9h1reh6a3927902/corrheat.png?dl=0)

There is a reasonable ordering of clusters based on heirarchical clustering of their correlation matrix here: `corr$pheat$tree_row$order`. This ordering is relative to their alphabetical ordering which we can see here: `names(sg$classProb)`.

```R
#a nice ordering of the clusters can be checked here according to their correlation
names(sg$classProb)[corr$pheat$tree_row$order]
```

We can also plot the expression of these genes in each cluster. For this we will also use the genesorteR function `plotTopMarkerHeat`.


```R
#Now let's generate the heatmap with this cluster ordering, and also save the gene list to a variable
genesorteR::plotTopMarkerHeat(sg, top_n = 100, averageCells=10^6, gaps = FALSE, newOrder = corr$pheat$tree_row$order, outs = TRUE)

#averageCells=10^6 means every 10^6 will be averaged in one column. Using this very high number ensures that all cells in each cluster will be averaged in one column. 
#gaps = FALSE, means there will not be white gaps between the different clusters in the plot.
```

![Gene expression heatmap per cluster](https://dl.dropboxusercontent.com/s/lnpvid8jm71kzt2/gene_expression_heat.png?dl=0)

In this heatmap, every column is one cell cluster and every gene is one row. Gene expression is scaled for each gene to highlight differences in gene expression between clusters. 

# Step Three: Calculate and Plot Pathway Enrichment

Now that we saw how to quickly define a ranking for each gene per cluster using genesorteR, we can use this information to generate pathway enrichment analysis. We will use pathway information compiled by MSigDB through the msigdbr R package. Specifically, we will select the [KEGG pathway](https://www.genome.jp/kegg/pathway.html) gene sets. Check out [MSigDB homepage](http://software.broadinstitute.org/gsea/msigdb/index.jsp) and the package documentation for more information about the different gene sets available.


```R
#Get KEGG information from MSigDB
library(msigdbr)
msig = msigdbr::msigdbr(species = "Mus musculus", category = "C2")
msig = data.frame(msig$gs_name[which(msig$gs_subcat == "CP:KEGG")], msig$gene_symbol[which(msig$gs_subcat == "CP:KEGG")])

#now get the top 200 genes per cell cluster
topMarkerGenes = genesorteR::plotTopMarkerHeat(sg, top_n = 200, newOrder = corr$pheat$tree_row$order, outs = TRUE, plotheat = FALSE)

#now we will use the clusterProfiler to calculate enirchment for each cell cluster
library(clusterProfiler)

#calculate enrichment for all clusters at once
cp = clusterProfiler::compareCluster(geneCluster = topMarkerGenes, fun = "enricher", TERM2GENE = msig)

#plot the result as a dot plot, showing 4 terms per cell cluster (here the order of the clusters is the same as shown in the heatmaps above)
clusterProfiler::dotplot(cp, showCategory = 4, font.size = 8)
```

![Single cell pathway enrichment dotplot](https://dl.dropboxusercontent.com/s/eb4rucsl6bwacw4/dotplot.png?dl=0)



We can also plot the results as a heatmap of q-values.

```R
#filter results by q-value
qvalue_cutoff = 0.05
cp@compareClusterResult = cp@compareClusterResult[which(cp@compareClusterResult$qvalue < qvalue_cutoff),]

#reorganize the qvalue result in matrix form, single cell clusters in columns, pathways in rows
cp_mat = xtabs(qvalue ~ ID + Cluster, data = cp@compareClusterResult)

#transform q-value so that low values (highly significant) have higher numbers
cp_mat = -log10(cp_mat)
cp_mat[is.infinite(cp_mat)] = 0

#any q-value lower than 10e-4 is clamped to produce a more readable heatmap
cp_mat[cp_mat > 4] = 4

#plot the results using pheatmap (pheatmap will have been installed along with genesorteR)
pheatmap::pheatmap(cp_mat, color = colorRampPalette(c("white","steelblue"))(n=100), fontsize = 6.8)
```


![Single cell pathway enrichment heatmap](https://dl.dropboxusercontent.com/s/mnyk78gmyhq2bwv/qvalue_heat.png?dl=0)


## Hints

* clusterProfiler is an amazing package with many different ways to calculate enrichment, check out [its manual](https://yulab-smu.github.io/clusterProfiler-book/).

* Another popular package with many similar functionalities to clusterProfiler is [gProfiler2](https://cran.r-project.org/web/packages/gprofiler2/index.html).


## Questions or Corrections or Comments?

* send me an email [here](http://scr.im/jammpro) 
* reach out on [twitter](https://twitter.com/ur_fav_gene)