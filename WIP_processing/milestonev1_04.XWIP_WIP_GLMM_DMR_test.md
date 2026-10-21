Trying out a GLMM for DMR

Note that fitting binom estimates is taking a long time and needs optimization.
Just going to use percent methylation with a coverage filter for now.
```R


set.seed(111)
options(future.globals.maxSize = 50 * 1024^3) 
library(amethyst)
library(data.table)
library(dplyr)
library(msigdbr)
library(fgsea)
library(ggplot2)
library(GenomicRanges)
library(Matrix)
library(parallel)
library(patchwork)
library(ComplexHeatmap)
library(circlize)
library(patchwork)
library(GeneOverlap)
library(RPhenograph)
library(matrixStats)
library(sparseMatrixStats)
library(irlba)
library(rtracklayer)

#run glmm across windows
library(glmmTMB)
library(dplyr)
library(purrr)
library(furrr)
library(Matrix)
library(tidyverse)
library(rhdf5)
library(parallel)
library(GenomicRanges)
options(scipen = 0)

plan(multisession, workers = 20) 

project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"
obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

#read in object from directory
threads=300
processing_folder="04_dmr_glmm"
wd=paste(sep="/",project_data_directory,processing_folder)
system(paste0("mkdir -p ",wd))
setwd(wd)
```

Generate count of met and unmet 2kbp+/- each TSS

```R
metadata <- obj@metadata

#read GTF for RNA annotation
gtf<-import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf$gene<-gtf$gene_name

print("Using GTF file to annotate gene locations...")
gtf_markers<- gtf %>% as.data.frame() %>% filter(type=="gene") %>% filter(gene_type=="protein_coding") 
gtf_markers<-gtf_markers %>% GRanges()

promoters_plus2kb<-GRanges(gtf_markers) %>% promoters(upstream=2000,downstream=2000)
promoters_plus2kb <- promoters_plus2kb[!duplicated(promoters_plus2kb$gene),]
#generate count of unmet c (t) and met c (c) per cell per gene

#loop through all cells and generate met and unmet counts per window
out<-mclapply(row.names(obj@metadata),function(cellid){
        print(paste("Calculating windows for cellid",cellid))
        h5_path<-obj@metadata[cellid,]$h5_path
        cell_dat <- h5read(h5_path ,paste0("/CG/",cellid))

        chrs   <- as.character(cell_dat$chr)
        starts <- as.integer(cell_dat$pos)
        ends   <- starts + 1
        ts     <- as.integer(cell_dat$t)
        cs     <- as.integer(cell_dat$c)
        cell_gr <- GRanges(seqnames = chrs, ranges = IRanges(start = starts, end = ends))

        overlaps<-suppressWarnings(GenomicRanges::findOverlaps(query=promoters_plus2kb,subject=cell_gr,select="all"))
        
        #use overlaps indexes for summing
        dt_hits <- data.table(
          bin_idx = promoters_plus2kb$gene[queryHits(overlaps)],
          t_val   = ts[subjectHits(overlaps)],
          c_val   = cs[subjectHits(overlaps)])

        binned_sums <- dt_hits[, .(t = sum(t_val), c = sum(c_val)), by = bin_idx]
        window_counts <- data.frame(
            cellid = cellid,
            window = binned_sums$bin_idx,
            t      = binned_sums$t,
            c      = binned_sums$c)
  return(window_counts)}, 
mc.cores=100)

all_binned_data <- rbindlist(out)

###now check filter and check variance per gene
#plot coverage per cell per gene as density plot. since all genes are uniform window size just treat them all the same for now.
plt<-ggplot()+geom_histogram(aes(x=all_binned_data$t+all_binned_data$c),bins=100)
ggsave(plt,file="promoter_coverage.pdf")
### require at least 10 Cs covered? then do variance check ignoring NAs

all_binned_data$perc<-all_binned_data$c/(all_binned_data$c+all_binned_data$t)
all_binned_data[all_binned_data$c+all_binned_data$t<5,]$perc<-NA

prom_met<-all_binned_data %>% pivot_wider(id_cols=cellid,names_from=window,values_from=perc) %>% column_to_rownames('cellid')

prom_met_mean<-setNames(nm=colnames(prom_met),unlist(mclapply(1:ncol(prom_met), function(x) mean(prom_met[,x], na.rm = TRUE),mc.cores=100)))
prom_met_var<-setNames(nm=colnames(prom_met),unlist(mclapply(1:ncol(prom_met), function(x) var(prom_met[,x], na.rm = TRUE),mc.cores=100)))
plt<-ggplot()+geom_point(aes(x=prom_met_mean,y=prom_met_var),alpha=0.1)+theme_minimal() + geom_hline(yintercept=0.1,color="red")+geom_vline(xintercept=0.25,color="red")+geom_vline(xintercept=0.75,color="red")
ggsave(plt,file="promoter_met_variation.pdf")


sum(prom_met_var > 0.05, na.rm=T)
#[1] 14996 genes

#which genes are also high variance in the RNA?
#replot with RNA variance per gene colored as well

#read RNA
library(Seurat)
library(sparseMatrixStats)

rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")
rna<-subset(rna,cells=row.names(rna@meta.data)[!(rna$coarse_celltype %in% c("suspected_doublet"))])
rna_mat=LayerData(rna, assay = "RNA", layer = "data")
rna_var=rowVars(rna_mat, na.rm = TRUE)

# Turn each named vector into a data frame
prom_met_mean <- data.frame(name = names(prom_met_mean), met_mean = prom_met_mean, row.names = NULL)
prom_met_var <- data.frame(name = names(prom_met_var), met_var = prom_met_var, row.names = NULL)
rna_var <- data.frame(name = names(rna_var), rna_var = rna_var, row.names = NULL)

# Merge all three by the name column
var_df <- prom_met_mean %>%
  full_join(prom_met_var, by = "name") %>%
  full_join(rna_var, by = "name")

var_df<-var_df[complete.cases(var_df),]
#plot RNA variance over methylation variance (by color)
var_df<-var_df[order(var_df$rna_var),]
plt<-ggplot(var_df)+geom_point(aes(x=met_mean,y=met_var,color=rna_var),alpha=1,size=0.01)+theme_minimal() + geom_hline(yintercept=0.05,color="red")+scale_color_gradient(low="grey",high="red")
ggsave(plt,file="promoter_met_variation.pdf")

#now we are going to impute missing values for cells 
#using same imputation function we used for clustering but return the final imputed matrix instead of PCA
prcomp_iterative <- function(x, n=10, n_iter=50, min_gain=0.001, ...) {
  mse <- rep(NA, n_iter)
  na_loc <- is.na(x)
  x[na_loc] = 0  # zero is our first guess

  for (i in 1:n_iter) {
    prev_imp <- x[na_loc]  # what we imputed in the previous round
    # PCA on the imputed matrix
    pr <- prcomp_irlba(x, center = F, scale. = F, n = n, ...)
    # impute missing values with PCA
    new_imp <- (pr$x %*% t(pr$rotation))[na_loc]
    x[na_loc] <- new_imp
    # compare our new imputed values to the ones from the previous round
    mse[i] = mean((prev_imp - new_imp) ^ 2)
    # if the values didn't change a lot, terminate the iteration
    gain <- mse[i] / max(mse, na.rm = T)
    if (gain < min_gain) {
      message(paste(c("\n\nTerminated after ", i, " iterations.")))
      break
    }
  }
  return(x) #changed this line to return imputed sites
}

#filter to variable met promoters
var_genes<-var_df %>% filter(met_var>0.05) %>% filter(rna_var>0.05) %>% select(name)
#7364
prom_met_imputed<-prcomp_iterative(x=prom_met[,unlist(var_genes)])
dim(prom_met_imputed)

prom_met_imputed<-1-prom_met_imputed #invert values to see if that tracks better with RNA
#make a suerat object for "met" with now complete data

met <- CreateSeuratObject(
        data = t(prom_met_imputed),
        counts = t(prom_met_imputed),
        assay = "RNA")
met<-AddMetaData(met,obj@metadata)    

#run CCA
#maybe I want to invert the data before finding transfer anchors?

#down to shared features, and downsample to 5k cells per celltype
rna<-subset(rna,downsample=5000,features=Features(met))


transfer.features <- SelectIntegrationFeatures(object.list = list(rna, met))
plan("sequential") #turning off parallel workers because its a pretty large data set

transfer.anchors <- FindTransferAnchors(
  reference = rna,
  query = met,
  features = transfer.features,
  reduction = 'cca',
  dims = 1:50
)

#instead of just transferring labels, going to impute variable RNA features
imputed_rna <- TransferData(
  anchorset = transfer.anchors,
  refdata = LayerData(rna, assay = "RNA", layer = "data")[Features(rna), ],
  weight.reduction = "cca"
)
met[["IMPUTED_RNA"]] <- imputed_rna

rna$tech <- "scRNA"
met$tech <- "scMET"
#run harmony

#check features
shared_features <- intersect(rownames(rna[["RNA"]]), rownames(met[["IMPUTED_RNA"]]))

rna_subset <- rna[shared_features, ]
met_subset <- met[shared_features, ]

# Rename met assay to match RNA for clean merging
DefaultAssay(met_subset) <- "IMPUTED_RNA"
met_subset <- RenameAssays(met_subset, IMPUTED_RNA = "RNA")

#try to coembed data via CCA from seurat
# Merge the objects

coembedded_seurat <- merge(rna_subset, y = met_subset)
DefaultAssay(coembedded_seurat) <- "RNA"
#dim reduction

# run rna embedding on merged data
coembedded_seurat <- ScaleData(coembedded_seurat, features = shared_features, do.center = TRUE, do.scale = FALSE)
coembedded_seurat <- RunPCA(coembedded_seurat, features = shared_features, verbose = TRUE)

plt<-ElbowPlot(coembedded_seurat,ndims=50)+geom_vline(color="red",xintercept=30)
ggsave(plt,file="coembedding.elbow.pdf")
library(harmony)

coembedded_seurat <- RunHarmony(
  object = coembedded_seurat,
  group.by.vars = "tech",
  reduction.use = "pca",
  assay.use = "RNA",
  project.dim = FALSE,
  verbose = TRUE
)

dims_use=16

plt<-ElbowPlot(coembedded_seurat,reduction="harmony",ndims=50)+geom_vline(color="red",xintercept=dims_use)
ggsave(plt,file="coembedding.harmony.elbow.pdf")

coembedded_seurat <- RunUMAP(coembedded_seurat, reduction = "harmony", dims = 1:dims_use)

# Verify the alignment visually
plt1<-DimPlot(coembedded_seurat, group.by = "celltype",split="tech")+ggtitle("Celltype")
plt2<-DimPlot(coembedded_seurat, group.by = "Group",split="tech")+ggtitle("Group")

ggsave(plt1/plt2,file=paste0("joint.embedding.",dims_use,".pdf"),width=20,height=20)













#add in metadata (do it through data.table)
setDT(all_binned_data)
setDT(metadata)

#index them
setkey(metadata, cellid) 

all_binned_data[metadata, `:=`(
  batch    = i.batch,
  method   = i.method,
  plate   = i.plate,
  Group    = i.Group,
  cg_cov = i.cg_cov,
  mcg_pct = i.mcg_pct,
  celltype = i.celltype

), on = .(cellid)]

setDF(all_binned_data)
#saveRDS(all_binned_data,file="04_GLMM.raw_counts.2kbp_up_and_down_TSS.rds")

all_binned_data <- as.data.table(all_binned_data)

# Convert columns to factors and apply sum coding
all_binned_data$celltype <- factor(all_binned_data$celltype,levels=names(celltype_col)[names(celltype_col) %in% all_binned_data$celltype])
contrasts(all_binned_data$celltype) <- contr.sum(levels(all_binned_data$celltype))
colnames(contrasts(all_binned_data$celltype)) <- levels(all_binned_data$celltype)[1:length(levels(all_binned_data$Group))-1]

all_binned_data$Group <- factor(all_binned_data$Group,levels=names(group_col))
contrasts(all_binned_data$Group) <- contr.sum(levels(all_binned_data$Group))
colnames(contrasts(all_binned_data$Group)) <- levels(all_binned_data$Group)[1:length(levels(all_binned_data$Group))-1]

#split full data set into list of genes
#filter to just one cell type then fit model per gene

all_binned_data_celltype<-all_binned_data[all_binned_data$celltype %in% c("basal"),]
window_list <- split(all_binned_data_celltype, all_binned_data_celltype$window)


#glmm for methylation, so if estimate is >0 it is more methylated, if <0 it is hypomethylated compared to global average
#also estimates are log ratio
#could also add global cg met and cov as covariates? or age?

glmm_results_list <- future_imap( 
  window_list[1:1000], #remove this index to make it all windows
  ~ {
    gene_name <- .y 
        message(paste0("Processing gene: ", gene_name))

    #if (nrow(.x) < 10) return(NULL) # require 100 cell measurements
    tryCatch({
      model <- glmmTMB(
        cbind(c, t) ~ Group + (1 | method/plate) + (1 | batch), #note that this is modelling methylation enrichment as positive values
        data = .x, 
        family = betabinomial
      )
      stats <- as.data.frame(summary(model)$coefficients$cond)
      stats$variable <- rownames(stats)
      return(stats)
    }, error = function(e) return(NULL))
  },
  .options = furrr_options(seed = TRUE)
)

#bind results per genes
final_results <- bind_rows(glmm_results_list, .id = "window")

final_results[final_results$'Pr(>|z|)'<0.05,]



#using edgeR to fit weighted negative binomial dist on methylation promoter regions
#make matrix of beta-binomial fit, then force into seurat object and try to merge with RNA?
# Fill missing combinations with 0
meth_wide <- dcast(all_binned_data, window ~ cellid, value.var = "c", fill = 0)
unmeth_wide <- dcast(all_binned_data, window ~ cellid, value.var = "t", fill = 0)

#check windows line up
sum(meth_wide$window==unmeth_wide$window)
features<-meth_wide$window

meth_wide <- as.matrix(meth_wide[, -1])
unmeth_wide <- as.matrix(unmeth_wide[, -1])

all_counts <- matrix(0, nrow = 2 * nrow(meth_wide), ncol = ncol(meth_wide))

# Create interleaved row names: e.g., "NOC2L_M", "NOC2L_U"
colnames(all_counts) <- colnames(meth_wide)
rownames(all_counts) <- as.vector(t(outer(features, c("_M", "_U"), paste0)))
all_counts[seq(1, nrow(all_counts), by=2), ] <- meth_wide
all_counts[seq(2, nrow(all_counts), by=2), ] <- unmeth_wide

metadata <- metadata[match(colnames(all_counts), cellid)]

library(edgeR)
dge <- DGEList(counts = all_counts, samples = metadata)

# 2. Tell edgeR which rows are pairs (every 2 rows belong to 1 window)
dge$genes <- data.frame(
  Window = rep(features, each = 2),
  Status = rep(c("M", "U"), length(features))
)

#this model fit takes way too long.... just use percent and a min count cutoff?

#fit the model per patient
design <- model.matrix(~ 0 + Sample, data = dge$samples)
library(BiocParallel)
param <- MulticoreParam(workers = 20) 

dge <- estimateDisp(dge, design,BPPARAM = param)
fit <- glmQLFit(dge, design)

colnames(design) <- make.names(colnames(design))


```r
library(Signac)
library(Seurat)
library(FigR)
library(GenomicRanges)
library(harmony)

setwd("/data/rmulqueen/projects/p53_mith/260619_obj")
atac<-readRDS("/data/rmulqueen/projects/p53_mith/260619_obj/atac/Epithelial_K_KPhET_scATAC.chromvar.rds")

#read RNA
rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")
rna<-subset(rna,cells=row.names(rna@meta.data)[!(rna$coarse_celltype %in% c("suspected_doublet"))])
Idents(rna)<-rna$coarse_celltype

#integration (same processing as used for label transfer)
Idents(rna)<-rna$epithelial_cell_type
#https://stuartlab.org/signac/articles/mouse_brain_vignette

#1. label with RNA rna$epithelial_cell_type labels.
DefaultAssay(atac)<-"RNA"


rna <- FindVariableFeatures(
  object = rna,
  nfeatures = 10000
)
rna <- JoinLayers(rna, assay = "RNA")

transfer.anchors <- FindTransferAnchors(
  reference = rna,
  query = atac,
  reduction = 'cca',
  dims = 1:30
)

#instead of just transferring labels, going to impute variable RNA features
imputed_rna <- TransferData(
  anchorset = transfer.anchors,
  refdata = LayerData(rna, assay = "RNA", layer = "data")[VariableFeatures(rna), ],
  weight.reduction = "cca"
)

atac[["IMPUTED_RNA"]] <- imputed_rna


rna$tech <- "scRNA"
atac$tech <- "scATAC"
#check features
shared_features <- intersect(rownames(rna[["RNA"]]), rownames(atac[["IMPUTED_RNA"]]))

rna_subset <- rna[shared_features, ]
atac_subset <- atac[shared_features, ]

# Rename ATAC assay to match RNA for clean merging
DefaultAssay(atac_subset) <- "IMPUTED_RNA"
atac_subset <- RenameAssays(atac_subset, IMPUTED_RNA = "RNA")

# Merge the objects
coembedded_seurat <- merge(rna_subset, y = atac_subset)

#dim reduction
DefaultAssay(coembedded_seurat) <- "RNA"

# run rna embedding on merged data
coembedded_seurat <- ScaleData(coembedded_seurat, features = shared_features, do.center = TRUE, do.scale = FALSE)
coembedded_seurat <- RunPCA(coembedded_seurat, features = shared_features, verbose = TRUE)

plt<-ElbowPlot(coembedded_seurat)
ggsave(plt,file="test.embedding.elbow.pdf")

coembedded_seurat <- RunHarmony(
  object = coembedded_seurat,
  group.by.vars = "tech",
  reduction.use = "pca",
  assay.use = "RNA",
  project.dim = FALSE,
  verbose = TRUE
)

coembedded_seurat <- RunUMAP(coembedded_seurat, reduction = "harmony", dims = 1:12)

# Verify the alignment visually
plt1<-DimPlot(coembedded_seurat, group.by = "celltype",split="tech")+ggtitle("ATAC labels")
plt2<-DimPlot(coembedded_seurat, group.by = "epithelial_cell_type",split="tech")+ggtitle("RNA labels")

ggsave(plt1/plt2,file="test.embedding.pdf",width=20,height=20)
saveRDS(coembedded_seurat,"joint_embedding.rna_atac.seurat.rds")


```

```output
Error: object 'obj' not found
Execution halted
```