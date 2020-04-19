In this tutorial we will explore the differences between the gene-cell cluster specificity scores calculated by genesorteR (read the [pre-print](https://www.biorxiv.org/content/10.1101/676379v2) for how this is calculated) and TF-IDF. TF-IDF stands for [Term Frequency-Inverse Document Frequency](https://en.wikipedia.org/wiki/Tf%E2%80%93idf). It was proposed by [Karen Spärck Jones](https://en.wikipedia.org/wiki/Karen_Sp%C3%A4rck_Jones) as a way to score words by their importance in each document across a large number of documents. In single cell ATAC-Seq data (snATAC-Seq), TF-IDF is sometimes used to calculate a score for each open chromatin region or transcription factor motif in each cell. In that case, the analogy is that each open chromatin region is a term/word and each cell is a document. 

Here, we will use TF-IDF slightly differently. We will think of each cell **cluster** (rather than each individual cell) as a document and each feature (gene or open chromatin region) as a term. In that way, we will calculate TF-IDF scores for each gene in each cell cluster. We can then compare this to genesorteR's specificity scores which are also calculated for each gene in each cell cluster

We will use small example data that comes pre-loaded with genesorteR, originally from kidney [Tabula Muris scRNA-Seq data](https://tabula-muris.ds.czbiohub.org/).

Let's get going...

# What do we need?

- [genesorteR](https://github.com/mahmoudibrahim/genesorteR) (version 0.4.3 or later)

Please check the installation instructions on genesorteR's homepage.

# Step One: Load Example Tabula Muris Data

```R
library(genesorteR)

data(kidneyTabulaMuris)
ls(kidneyTabulaMuris)
```

The `kidneyTabulaMuris` variable is a list with two entries: `exp` contains the gene expression matrix and `cellType` is a character vector containing the cell type identities. In this example data we have 3 cell types from mouse kidneys.

We can run genesorteR `sortGenes` function and get a quick overview of gene ranking per cell type according to genesorteR's specificity scores.


```R
gs = sortGenes(kidneyTabulaMuris$exp, kidneyTabulaMuris$cellType, binarizeMethod="naive")

#now plot a heatmap of the expression of the top 10 marker genes per cell cluster
plotTopMarkerHeat(gs)
```

![Gene Marker Heatmap](https://dl.dropboxusercontent.com/s/6n2bh6rb8d9jwcn/marker_heat_1_small.png?dl=0)


As you can see from the heatmap, genesorteR's specificity score ranking combines frequency of gene expression per cell cluster and exclusivity of that gene's expression in that cell cluster. So there is some leeway both ways: a marker genes doesn't have to be absolutely exclusive to a cell cluster (ie. expressed really only in that cell cluster) or expressed in all cells in a cell cluster.


# Step Two: Compare Specificity Scores to TF-IDF Weights

The `sortGenes` function can also calculate TF-IDF weights per cell cluster. There are many formulas for calculating TF-IDF, genesorteR uses term frequency and inverse document frequency weights as described in [Wikipedia's Definition tables](https://en.wikipedia.org/wiki/Tf%E2%80%93idf#Definition).

```R
#calculate both specificity scores and TF-IDF weights
gs = sortGenes(kidneyTabulaMuris$exp, kidneyTabulaMuris$cellType, binarizeMethod="naive", TF_IDF = TRUE)
```
We will have TF-IDF weights for each gene in each cell cluster at `gs$tf_idf`. genesorteR's specificity scores are reported at `gs$specScore`. Let's plot a scatter plot of both scores against each other to see how they are related.

```R
#make a matrix of specificity scores and corresponding TF-IDF weights
sp_ti = cbind(as.vector(gs$specScore), as.vector(gs$tf_idf))
colnames(sp_ti) = c("Specificity Scores", "TF-IDF")
rownames(sp_ti) = rep(rownames(gs$specScore), 3)

#keep only entries that are not zero in either Spcificity Scores or TF-IDF
sp_ti = sp_ti[which(rowSums(sp_ti) > 0),]

#plot a simple scatter plot
plot(sp_ti, pch = 20, col = "#00000020")
```

![specificity score TF-IDF scatter plot](https://dl.dropboxusercontent.com/s/z5xsmhrmsm5lpkv/scatter_plot.png?dl=0)

That looks interesting! In general, TF-IDF will correlate with genesorteR specificity scores. We can observe two main differences between them:

- Specificity Scores look more "continuous" than TF-IDF weights (ie. it offers fine grain ranking compared to TF-IDF).

- There is a large group of genes where TF-IDF is zero, some of those genes have high genesorteR specificity scores. 

Both differences come from differences in the way those two scores are calculated. Both use term frequency to estimate "expression". But to estimate exclusivity to a cluster, genesorteR specificity scores use the posterior probability of observing a gene in a cell cluster, while TF-IDF uses inverse document frequency. This leads to the two key differences described above. How is so?

* Especially in data with small number of cell clusters, TF-IDF weights will look somewhat discrete because IDF is a direct function of the number of cell clusters. In contrast, specificity scores are not related to the number of clusters (at least not explicitly).

* More importantly, TF-IDF will be zero for any gene that is expressed in all cell clusters present in the data, even if it's expressed in all cells in one cluster and just one cell in each of the other clusters. That won't be the case with genesorteR's Specificity Scores; this gene will still have a high specificity score. Specificity Scores are not hugely affected by noise in the data: the gene's score will be lower than if it were absolutely exclusively expressed in one cluster but it will still be quite high. 

As the number of cell clusters increases (ie. the number of documents increases), these issues with TF-IDF may become less obvious but you can always observe that TF-IDF will punish expression noise too harshly. In general, it is well established that TF-IDF should be calculated when the number of documents is large (thousands to millions, or at least hundreds). In single cell data, the number of cell types is typically much smaller than that. Therefore, TF-IDF might not be very suitable for discovering marker genes in cell clusters. However, TF-IDF does very well when it summarizes genes in each single cell (when there are as many "documents" as there are cells: ~1000s).


Let's see this in action, if you select for genes that have 0 TF-IDF weight and, say, >0.7 specificity scores. How would their expression look like?

```R
#get a list of gene names where specificity score were >0.7 but TF-IDF was 0
ti_not = rownames(sp_ti)[which((sp_ti[,1] > 0.7) & (sp_ti[,2] == 0))]

#plot the expression of those genes
plotMarkerHeat(gs$inputMat, gs$inputClass, ti_not, clusterGenes = TRUE)
```

![Gene Marker Heatmap](https://dl.dropboxusercontent.com/s/c38jqdmsau8y0jx/marker_heat_2_small.png?dl=0)

As you can see, those genes are quite relevant and can be considered markers. Even as you decrease the specificity score cutoff to numbers say below 0.5, you can see that the genes become less "marker-ish" but still "differentially expressed". Of course, this is just simple example data, feel free to explore the differences with your own data or any other more complex data.



## Some "theoretical" differences:

* genesorteR's specificity scores are bound between 0 and 1. TF-IDF does not have this upper bound per se, it can have very high numbers. 

* The Specificity Score is 1 if and only if a gene is expressed in all cells in the cell cluster of interest and in none of the other cells belonging to other cell types. It is 0 if and only if a gene is not expressed in any cell in the cell cluster of interest but is expressed in other cell cluster(s).

* TF-IDF is 0 for a gene that is not exressed in any cell at all. Specificity Scores are not defined for those genes (because their overall frequency is zero), genesorteR excludes them from the get go before any calculation is done.


## Hints:

* TF-IDF (and specificity scores) will be affected by the way the data is binarized prior to calculation. Feel free to explore this using the `binarizeMethod` option in the `sortGenes` function.

* All analysis here was a discussion on scoring genes on the cell cluster level. genesorteR doesn't calculate TF-IDF for each individual cell, but many other R packages can do this including single cell ones like Seurat.


## Questions or Corrections or Comments?

* send me an email [here](http://scr.im/jammpro) 
* reach out on [twitter](https://twitter.com/ur_fav_gene)
