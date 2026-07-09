# Single cell ACTAC Seq analysis

# lets get the required dataset first
remotes::install_github("stuart-lab/signac", ref="develop")
install.packages("Matrix", type = "source")
install.packages("irlba", type = "source")
BiocManager::install("biovizBase")
BiocManager::install("EnsDb.Hsapiens.v75")

library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v75)
library(tidyverse)


# lets read the fragments file and counts data
# do not need to load the fragment file in the R, just need to mantion the file path 

counts <- Read10X_h5('10k_pbmc_ATACv2_nextgem_Chromium_Controller_filtered_peak_bc_matrix.h5')

# formation of chromatin assay files

chrom_assay <- CreateChromatinAssay(
  counts = Read10X_h5('10k_pbmc_ATACv2_nextgem_Chromium_Controller_filtered_peak_bc_matrix.h5'),
  sep = c(":", "-"),
  fragments = "10k_pbmc_ATACv2_nextgem_Chromium_Controller_fragments.tsv.gz",
  min.cells = 10,
  min.features = 200
)

# now read the matadata

metadata <- read.csv('10k_pbmc_ATACv2_nextgem_Chromium_Controller_singlecell.csv', header = T, row.names = 1)
view(metadata)

# now create a Seurat object using all info

pbmc_seurat <- CreateSeuratObject(
  counts = chrom_assay,
  meta.data = metadata,
  assay = 'ATAC'
)

str(pbmc_seurat)

# now adding the gene annotation data to the seurat object
# we need to pull the annotaion from the onsembel database

pbmc_seurat@assays$ATAC@annotation

annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v75)

# we need to add CHR prefix in the annotation data 

seqlevels(annotation)
seqlevels(annotation) <- paste0('chr', seqlevels(annotation))

# lets add this annotation object to the seurat object

Annotation(pbmc_seurat) <- annotation

# now check the annotatoion assay again

pbmc_seurat@assays$ATAC@annotation

# now Go for QC

#-------------------------------------------
# Before going qc, we need to understood 
# some matrics
scATAC-Seq Quality Control

# 1. Nucleosome Signal
# Measures nucleosome positioning based on fragment length distribution. 
# Lower values generally indicate better chromatin accessibility data.
# 

pbmc_seurat <- NucleosomeSignal(pbmc_seurat)

# 2. TSS Enrichment Score
# Measures read enrichment around transcription start sites. 
# Higher scores indicate higher-quality ATAC-seq data.
pbmc_seurat<- TSSEnrichment(pbmc_seurat, fast = FALSE)

# 3. Total Fragments in Peaks
# Counts the number of fragments mapped to accessible chromatin regions. 
# Higher counts reflect better sequencing depth.


# 4. Fraction of Fragments in Peaks (FRiP)
# Represents the proportion of reads falling within peaks. 
# Higher FRiP values indicate a stronger biological signal.
# 
# 5. Reads in Blacklist Regions
# Measures the fraction of reads mapping to problematic genomic regions. 
# Lower values indicate cleaner, higher-quality data.

# add blacklist ratio and 
pbmc_seurat$blacklist_ratio <- pbmc_seurat$blacklist_region_fragments / pbmc_seurat$peak_region_fragments

#fraction of reads in peak
pbmc_seurat$pct_in_peak <- (pbmc_seurat$peak_region_fragments / pbmc_seurat$passed_filters) * 100

# after doing pc calculation, lets view the meta data

view(pbmc_seurat@meta.data)

# lets visualize the qc
colnames(pbmc_seurat@meta.data)
DensityScatter(pbmc_seurat, x = "nCount_ATAC", y ="TSS.enrichment", log_x = TRUE, quantiles = TRUE)

# another desity plot of nucleosome signal vs tss enrichment

DensityScatter(pbmc_seurat, x = "nucleosome_signal", y = "TSS.enrichment", log_x = TRUE, quantiles = TRUE)

# lets visualize different matrics of meta data with violn plot

VlnPlot(object = pbmc_seurat, features =  c("nCount_ATAC","nFeature_ATAC","TSS.enrichment",
                                "nucleosome_signal"),pt.size = 0.1, ncol = 4)

#-------------------------------------------------------------------------------------------

# subset data based on qc visualization

pbmc_subset <- subset(pbmc_seurat,
                      subset = nCount_ATAC > 3000 &
                        nCount_ATAC < 30000 &
                        pct_in_peak > 15 & 
                        blacklist_ratio < 0.05 &
                        nucleosome_signal < 4 &
                        TSS.enrichment > 2)
VlnPlot(pbmc_subset,features =  c("nCount_ATAC","nFeature_ATAC","TSS.enrichment",
                                  "nucleosome_signal"),pt.size = 0.1, ncol = 4)

# Now normalization and linear dimentionality reduction

pbmc_subset <- RunTFIDF(pbmc_subset) # normalization

pbmc_subset <- FindTopFeatures(pbmc_subset, min.cutoff = 'q0') # find top features

# dimentionality reduction 

pbmc_subset <- RunSVD(pbmc_subset)

# sequencing depth vs reduced dimention can be visualized by dept correlation

DepthCor(pbmc_subset)

#----------------------------------------------------------------------------

# non linear dimentionality reduction and clustering

pbmc_subset <- RunUMAP(pbmc_subset, reduction = 'lsi', dims = 2:30)

pbmc_subset <- FindNeighbors(pbmc_subset, reduction = 'lsi', dims = 2:30)

pbmc_subset <- FindClusters(pbmc_subset, algorithm = 3)

DimPlot(
  pbmc_subset,
  label = TRUE
)+ NoLegend()


#------------------------------------------------------------------------------

# downstream analysis of single cell ATACSeq


