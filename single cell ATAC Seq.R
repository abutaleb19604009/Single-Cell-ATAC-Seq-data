
# install dependencies and prepare the environment
# Install/update BiocManager
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Configure Bioconductor 3.23
BiocManager::install(version = "3.23", ask = FALSE)

# Set repositories
options(repos = BiocManager::repositories())

# Install missing dependency
BiocManager::install(
  "sparseMatrixStats",
  force = TRUE,
  ask = FALSE,
  update = FALSE
)

packageVersion("sparseMatrixStats")

requireNamespace("sparseMatrixStats", quietly = TRUE)
install.packages('tidyverse')
-------------------------------------------------------------------------------

# load the necessary libraries
  
library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v75)
library(tidyverse)

#-------------------------------------------------------------------------------
# see what a fragment file look like, it is a big file, just load 10 rows
# https://support.10xgenomics.com/single-cell-atac/software/pipelines/latest/output/fragments

fragment_file <- read.delim('10k_pbmc_ATACv2_nextgem_Chromium_Controller_fragments.tsv.gz',
                            header = F, nrows = 10)
view(fragment_file)
head(fragment_file)

#-------------------------------------------------------------------------------
# load the count file
install.packages("hdf5r", type = "binary")
library(hdf5r)

counts <- Read10X_h5('10k_pbmc_ATACv2_nextgem_Chromium_Controller_filtered_peak_bc_matrix.h5')
counts[1:10,1:10]
#-----------------------------------------------------------------------------------------
# now create a chrome assay

chrom.assay <- CreateChromatinAssay(
  counts = counts,
  sep = c(':','-'),
  fragments = "10k_pbmc_ATACv2_nextgem_Chromium_Controller_fragments.tsv.gz",
  min.cells = 10,
  min.features = 200
)

# see the structure of chrom assay
str(chrom.assay)
#-------------------------------------------------------------------------------
# now load and view the metadata

metadatas <- read.csv('10k_pbmc_ATACv2_nextgem_Chromium_Controller_singlecell.csv',
                      header = T, row.names = 1)
view(metadatas)

# now create a seurat object

pbmc <- CreateSeuratObject(
  counts = chrom.assay,
  meta.data = metadatas,
  assay = 'ATAC'
)

#structure of the seurat object
str(pbmc)
#------------------------------------------------------------------------------

# now add annotation to the seurat object pbmc
pbmc@assays$ATAC@annotation

BiocManager::install('biovizBase', ask = FALSE, update = FALSE)
# extract annotation from the ensembel database 
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v75)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))

# add the annotation to the seurat object

Annotation(pbmc) <- annotations

#------------------------------------------------------------------------------
# perform QC
# calculate nucleosome signal score per cell
pbmc <- NucleosomeSignal(pbmc)

# now calculate TSS enrichment score per cell

pbmc <- TSSEnrichment(object = pbmc, fast = FALSE)

# add blacklist ratio and fraction of reads in the peak

pbmc$blacklist_ratio <- pbmc$blacklist_region_fragments / pbmc$peak_region_fragments

pbmc$fra_reads_in_pk <- pbmc$peak_region_fragments / pbmc$passed_filters * 100

# after the QC, lets inspect the metadata
view(pbmc@meta.data)

#--------------------------------------------------------------------------------
# visualizing the metadata
colnames(pbmc@meta.data)

a1<- DensityScatter(pbmc, x = 'nCount_ATAC', y ='TSS.enrichment', log_x = TRUE,
               quantiles = TRUE)
a2 <- DensityScatter(pbmc, x = 'nucleosome_signal', y = 'TSS.enrichment',
               log_x = TRUE, quantiles = TRUE)
a1 | a2

VlnPlot(pbmc, features = c('nFeature_ATAC','nCount_ATAC','TSS.enrichment',
                           'blacklist_ratio','fra_reads_in_pk','nucleosome_signal'), 
        pt.size = 0.1, ncol = 6)
#-------------------------------------------------------------------------------
# filtering poor quality cell and subsetting data

pbmc <- subset(x = pbmc,
               subset = nCount_ATAC >3000 &
                 nCount_ATAC < 30000 &
                 fra_reads_in_pk >15 &
                 blacklist_ratio < 0.05 &
                 nucleosome_signal < 4 &
                 TSS.enrichment >1
                 
                 )
#-------------------------------------------------------------------------------
# normalization and linear dimentionality reduction

# after filtering poor quality cells, next perform normalization

pbmc <- RunTFIDF(pbmc)

# find the variable features
pbmc <- FindTopFeatures(pbmc, min.cutoff = 'q0')

# now perform dimentionality reduction, same as pca in rna seq data
pbmc <- RunSVD(pbmc)
# the first component of the reduced dimention represent the technical variation
# rather than biological variation, we can check it with depthcar
DepthCor(pbmc) # here, first pc has very good correlation, that is technical

#------------------------------------------------------------------------------
# now data are in reduced dimention, lets perform
# Non-linear dimentionality reduction and clustering

pbmc <- RunUMAP(object = pbmc, reduction = 'lsi', dims = 2:30)
pbmc <- FindNeighbors(object = pbmc, reduction = 'lsi', dims = 2:30)
pbmc <- FindClusters(object = pbmc, algorithm = 3)

DimPlot(pbmc,label = TRUE)+NoLegend()
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# now we are going to lebel these generated clusters by comparing with scRNA seq

# 1. create gene activity matrix from the ATAC Seq data
gene.activity.pbmc <- GeneActivity(pbmc)
pbmc@assays
pbmc[['RNA']] <- CreateAssayObject(counts = gene.activity.pbmc)

# now normalize the RNA assa
pbmc <- NormalizeData(pbmc,
                      assay = 'RNA',
                      normalization.method = 'LogNormalize',
                      scale.factor = median(pbmc$nCount_ATAC))
#-------------------------------------------------------------------------------

# now visualize the activity of the canonical marker genes from scATAC
# set the default assay as RNA, because gene activity matrix is stored in RNAmatrix

DefaultAssay(pbmc) <- 'RNA'

# check the features plot
FeaturePlot(object = pbmc,
            features = c('CD3D','IL7R','CD8A','TREM1','CD79A','LYZ',
                         'CD14','FCGR3A','NKG7','FCER1A'), pt.size = 0.1,
            max.cutoff = 'q95', ncol = 4)
#-------------------------------------------------------------------------------
# now lets integrate sc RNA Seq data with the ATAC Seq data
# we must preprocess sc RNA Seq data before integration

pbmc_rna <- readRDS('pbmc_10k_v3.rds')
pbmc_rna <- UpdateSeuratObject(pbmc_rna)
view(pbmc_rna@meta.data)

# plot them together before integrating
p1 <- DimPlot(pbmc, reduction = 'umap')+NoLegend()+ggtitle('scATAC Seq')
p2 <- DimPlot(pbmc_rna, reduction = 'umap', group.by = 'celltype', repel = TRUE,
              label = TRUE)+ggtitle('scRNA Seq')+NoLegend()
p1 | p2

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# now lets perform the label transfer 
# Find transfer anchors

transfer.anchore <- FindTransferAnchors(reference = pbmc_rna,
                                        query = pbmc,
                                        reduction = 'pcaproject')
# Transfer cell-type labels

predict.level <- TransferData(anchorset = transfer.anchore,
                              refdata = pbmc_rna$celltype,
                              weight.reduction = pbmc[['lsi']],
                              dims = 2:30)
head(predict.level)

# Add predicted labels to the ATAC-seq object's metadata

pbmc <- AddMetaData(object = pbmc,
                    metadata = predict.level)

# now view the metadata

view(pbmc@meta.data)

# now visualize the both set of data

plot1 <- DimPlot(pbmc, reduction = 'umap', group.by ='predicted.id',
                 label = TRUE, repel = TRUE)+NoLegend()+ggtitle('scATAC SEQ')

plot2 <- DimPlot(object = pbmc_rna,group.by = 'celltype', label = TRUE,
                repel = TRUE)+NoLegend()+ggtitle('scRNA SEQ')
plot1 | plot2

#-------------------------------------------------------------------------------
# lets perform differential accessibility analysis

Idents(pbmc)
# set the predicted cell identity as identity of the cell type
