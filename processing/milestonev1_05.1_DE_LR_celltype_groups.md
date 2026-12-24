Running DE via MAST (GLM model) for celltype x group comparisons.

```R
library(GenomicRanges)
library(GenomeInfoDb)
library(amethyst)
library(Seurat)
library(rtracklayer)

library(parallel)
library(tidyr)
library(rhdf5)
library(data.table)
library(stringr)
library(dplyr)
library(progressr)
library(broom)
library(future)

library(presto)
library(skimr)
library(ggplot2)
library(patchwork)
options(scipen = 0)

```

Set up environment

```R
#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory

outdir="/data/rmulqueen/projects/scalebio_dcis/rna/"
setwd(outdir)

rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")
rna<-subset(rna,coarse_celltype!="suspected_doublet")
rna$celltype_group<-paste(rna$coarse_celltype,rna$Group,sep="_")
table(rna$celltype_group)
Idents(rna)<-rna$celltype_group

cell_types <- c("basal", "bcell", "cancer", "endothelial", "fibroblast", 
                "lumhr", "lumsec", "myeloid", "pericyte", "tcell")
groups <- c("DCIS", "HBCA", "IDC", "Synchronous")
covariates <- c("Age")

dir.create(paste0(outdir,"/","markers_one_vs_rest"), showWarnings = FALSE)
dir.create(paste0(outdir,"/","markers_one_vs_one"), showWarnings = FALSE)

options(future.globals.maxSize = 50 * 1024^3) 
plan("multicore", workers = 8) 

#one v rest in each cell type 
for (ct in cell_types) {
  for (g in groups) {
    target_ident <- paste(ct, g, sep = "_")
    other_groups <- groups[groups != g]
    reference_idents <- paste(ct, other_groups, sep = "_")
    markers <- FindMarkers( #just using presto and not regressing age
        object = rna,
        ident.1 = target_ident,
        ident.2 = reference_idents,
        latent.vars = covariates, 
        assay = "RNA",
        test.use = "LR" # using GLM based MAST to match met statistics 
      )

      markers$comparison<-"one_v_rest"
      markers$group_1<-target_ident
      markers$group_2<-"rest"
      write.table(markers, file = paste0(outdir,"/","markers_one_vs_rest","/",target_ident,".one_v_rest.de.tsv"),
                  sep = "\t", quote = FALSE, col.names = NA)
  }
}

#one v one for each celltype
for (ct in cell_types) {
  # Generate all unique non-redundant pairs of groups
  group_pairs <- combn(groups, 2, simplify = FALSE)
  for (pair in group_pairs) {
    g1 <- pair[1]
    g2 <- pair[2]
    if (ct == "cancer" && (g1 == "HBCA" || g2 == "HBCA")) next     # Skip pairs involving the empty HBCA pool in cancer cells
    ident1 <- paste(ct, g1, sep = "_")
    ident2 <- paste(ct, g2, sep = "_")

    # Run the one_v_one de
      markers <- FindMarkers(
        object = rna,
        ident.1 = ident1,
        ident.2 = ident2,
        latent.vars = covariates,
        assay = "RNA",
        test.use = "LR" # using GLM based MAST to match met statistics 
      )
      markers$comparison<-"one_v_one"
      markers$group_1<-ident1
      markers$group_2<-ident2
      write.table(markers, file = paste0(outdir,"/","markers_one_vs_one","/",ident1,".",ident2,".one_v_one.de.tsv"),
                  sep = "\t", quote = FALSE, col.names = NA)
  }
}

endo1=list(group1=c("endo_TEC"),group2=c("endo_artery","endo_capillary","endo_lymphatic","endo_unknown","endo_vein"))
endo2=list(group1=c("endo_artery","endo_capillary","endo_vein"),group2=c("endo_TEC","endo_lymphatic","endo_unknown"))

fibro=list(group_1=c("fibro_CAF"),group_2=c("fibro_major","fibro_matrix","fibro_prematrix","fibro_SFRP4"))
#find basal cells subtype?


```