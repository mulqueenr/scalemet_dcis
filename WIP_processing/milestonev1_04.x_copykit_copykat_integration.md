
Using treealign on matched genomic windows to try and integrate RNA and MET CNVs

```R
library(GenomicRanges)
library(copykit)
library(ComplexHeatmap)
library(parallel)
library(BiocParallel)
set.seed(111)
library(dplyr)
library(data.table)
library(scquantum)
library(ggplot2)
library(circlize)
library(RColorBrewer)
library(dendextend)
library(amethyst)
library(irlba)
library(Seurat)
library(Signac)
library(reticulate)

task_cpus=150
seed=1234
register(MulticoreParam(progressbar = T, workers = task_cpus), default = T)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing

project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"
resolution="500kb"

#read in object from directory
processing_folder="02_copykit_cnv_calling"
wd=paste(sep="/",project_data_directory,processing_folder)
setwd(wd)

use_virtualenv("/home/rmulqueen/src/TreeAlign/venv", required = TRUE)
treealign_engine <- import("treealign")
pd <- import("pandas")
ete3 <- import("ete3")
io <- import("io")
phylo <- import("Bio.Phylo")

#read in MET
obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

#read in cnv profiling (raw data, not integer copies)
scCNA<-readRDS(file="02_all_samples.all_cells.preintegerprocessing.copykit.Rds")
standard_chrs <- levels(seqnames(scCNA@rowRanges))
names(scCNA@rowRanges)<-paste(seqnames(scCNA@rowRanges),start(scCNA@rowRanges),end(scCNA@rowRanges),sep="_")
dna_mat <- obj@genomeMatrices$scquantum_cnv
row.names(dna_mat)<-names(scCNA@rowRanges)

#read in RNA
scRNA<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.copykat_allcells.rds")
scRNA_meta<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.copykat_meta.rds")

#summarize scRNA over scCNA windows
#filter to chr
scRNA_filtered <- scRNA[unlist(lapply(strsplit(row.names(scRNA), "_"), "[", 1)) %in% standard_chrs, ]

row_names_split <- strsplit(row.names(scRNA_filtered), "_")
chrs   <- unlist(lapply(row_names_split, "[", 1))
starts <- as.numeric(unlist(lapply(row_names_split, "[", 2)))
ends   <- as.numeric(unlist(lapply(row_names_split, "[", 3)))

valid_coords <- ends >= (starts - 1) #filter out weird bins with flipped coords
scRNA_filtered <- scRNA_filtered[valid_coords, ]
scRNA_ranges <- GRanges(
  seqnames = chrs[valid_coords],
  ranges = IRanges(start = starts[valid_coords], end = ends[valid_coords]))

#find overlaps
overlap <- findOverlaps(query = scCNA@rowRanges, subject = scRNA_ranges)
map_mat <- sparseMatrix(
  i = queryHits(overlap),
  j = subjectHits(overlap),
  x = 1,
  dims = c(length(scCNA@rowRanges), nrow(scRNA_filtered)))

#weigh row sums by overlap amount
row_sums <- rowSums(map_mat)
row_sums[row_sums == 0] <- 1 
weight_mat <- map_mat / row_sums

binned_rna_mat <- as.matrix(weight_mat %*% as.matrix(scRNA_filtered))
rownames(binned_rna_mat) <- names(scCNA@rowRanges)

shared_bins <- intersect(rownames(binned_rna_mat), rownames(dna_mat))
dna_mat_shared <- dna_mat[shared_bins, ]
rna_mat_shared <- binned_rna_mat[shared_bins, ]

#####Try treealign instead

#for any sample with more than one nondiploid clone, try tree align. 
#Otherwise just match clone names to the RNA cancer cells


scCNA_meta<-scCNA@colData[colnames(dna_mat_shared),] #ensure metadata aligned
dna_samples <- scCNA_meta$sample_name
dna_clones <- scCNA_meta$clonename

rna_samples <- scRNA_meta$sample
rna_clones <- scRNA_meta$rna_clonename
unique_samples <- intersect(unique(dna_samples), unique(rna_samples))


rna_treealign_data<-lapply(unique_samples, function(sample_id){
  print(paste("Running sample",sample_id))
  dna_clones <- obj@metadata %>% 
                filter(Sample==sample_id) %>% 
                filter(!endsWith(cnv_clonename_500kb,suffix="_diploid") & !is.na(cnv_clonename_500kb)) 
  rna_cells <- rna@meta.data %>% 
                filter(sample==sample_id) %>% 
                filter(coarse_celltype %in% c("cancer","lumhr"))
  if(length(unique(dna_clones$cnv_clonename_500kb))>1){
    #pull copykit data and dendrogram from sample
    sample_copykit_dendro<-readRDS(paste0("./",sample_id,"/","copykit.",sample_id,".500kb.dendrogram.rds"))
    tree_cells <- labels(sample_copykit_dendro)
    dna_clones<-dna_clones[row.names(dna_clones) %in% tree_cells,]
    table(rna_cells %>% select(coarse_celltype)) #get a sense of how many cancer cells there should be

    #grab top 50 row variants for cnvs
    row_variances <- rowVars(as.matrix(dna_sample_mat))
    variance_median <- median(row_variances, na.rm = TRUE)
    variant_cnv_features <- names(which(row_variances >= variance_median))
    dna_sample_mat <- dna_mat_shared[variant_cnv_features,tree_cells]
    raw_counts <- rna_mat_shared[variant_cnv_features, colnames(scRNA_filtered) %in% row.names(rna_cells) , drop = FALSE]

    #run treealign through reticulate
    #set up expression and clones as pandas frame
    expr_pd <- pd$DataFrame(
      data    = as.matrix(raw_counts),
      index   = rownames(raw_counts),
      columns = colnames(raw_counts)
    )

    cnv_pd <- pd$DataFrame(
      data    = as.matrix(dna_sample_mat),
      index   = rownames(dna_sample_mat),
      columns = colnames(dna_sample_mat)
    )

    #set up dendrogram as ete3
    phylo_tree <- ape::as.phylo(sample_copykit_dendro)
    newick_tree_string <- ape::write.tree(phylo_tree)
    string_stream <- io$StringIO(newick_tree_string)
    py_biopython_tree <- phylo$read(string_stream, "newick")

    model_instance <- treealign_engine$CloneAlignTree(
      tree = py_biopython_tree, 
      expr = expr_pd, 
      cnv  = cnv_pd)

    model_instance$assign_cells_to_tree()

    rna_aligned_clones<-model_instance$generate_output()[[1]]

    table(rna_aligned_clones$clone_id)

  #pull leaf names from nodes to assign clone names
  node_translation_df <- lapply(py_biopython_tree$get_nonterminals(), function(node) {
    node_name <- node$name  # e.g., "node_58"
    dna_leaves <- unlist(lapply(node$get_terminals(), function(x) x$name))
    branch_clones <- scCNA_meta[dna_leaves, "clonename"]
    branch_clones <- branch_clones[!is.na(branch_clones)]
    if (length(branch_clones) > 0) {consensus_name <- names(which.max(table(branch_clones)))
    } else {consensus_name <- "Unassigned"}
    return(setNames(nm=node_name,consensus_name))
    })
    node_translation_df<-do.call("c",node_translation_df)
    rna_aligned_clones$met_matched_clonename<-node_translation_df[rna_aligned_clones$clone_id]
    
    }else{
      print(paste("Sample is monoclonal in DNA, assigning all RNA cancer to clone name"))
      rna_cells<-rna_cells %>% filter(rna_cells$coarse_celltype=="cancer")
      rna_cells$met_matched_clonename<-unique(dna_clones$cnv_clonename_500kb)
    }
  return(rna_cells)
})
#now run per sample



#get the consensus integer copies per clone












#now going to scale clones then pearson correlation for assignment per sample
library(tidyverse)
library(pheatmap)



#scale both
rna_mat_scaled <- scale(rna_mat_shared, center = TRUE, scale = FALSE)
dna_mat_scaled <- scale(dna_mat_shared, center = TRUE, scale = FALSE)

scCNA_meta<-scCNA@colData[colnames(dna_mat_scaled),] #ensure metadata aligned
dna_samples <- scCNA_meta$sample_name
dna_clones <- scCNA_meta$clonename

scRNA_meta <- scRNA_meta[colnames(rna_mat_scaled),]
rna_samples <- scRNA_meta$sample
rna_clones <- scRNA_meta$rna_clonename

unique_samples <- intersect(unique(dna_samples), unique(rna_samples))

#note this is also correlating diploid cells here
sample_alignments <- list()
for (sample_id in unique_samples) {
  message("Processing sample: ", sample_id)
  cna_sub_meta<-scCNA_meta %>% as.data.frame() %>% filter(sample_name %in% sample_id)
  rna_sub_meta<-scRNA_meta %>% as.data.frame() %>% filter(sample %in% sample_id)

  sample_dna <- dna_mat_scaled[, rownames(cna_sub_meta), drop = FALSE]
  sample_rna <- rna_mat_scaled[, rownames(rna_sub_meta), drop = FALSE]

  dna_consensus <- sapply(split(colnames(sample_dna), cna_sub_meta$clonename), function(cells) {
    rowMeans(sample_dna[, cells, drop = FALSE], na.rm = TRUE)
  })

  rna_consensus <- sapply(split(colnames(sample_rna), rna_sub_meta$rna_clonename), function(cells) {
    rowMeans(sample_rna[, cells, drop = FALSE], na.rm = TRUE)
  })

  cor_matrix <- cor(dna_consensus, rna_consensus, method = "pearson")
    
  sample_alignments[[sample_id]] <- list(
    cor_matrix = cor_matrix,
    dna_profiles = dna_consensus,
    rna_profiles = rna_consensus
  )
}


#plot and visualize consensus clones
all_cor_df <- map_dfr(names(sample_alignments), function(sample_id) {
  cor_mat <- sample_alignments[[sample_id]]$cor_matrix
  
  # Turn the matrix into a long dataframe format
  as.data.frame(cor_mat) %>%
    rownames_to_column("DNA_Clone") %>%
    pivot_longer(-DNA_Clone, names_to = "RNA_Clone", values_to = "Correlation") %>%
    mutate(Sample = sample_id) # Add a sample column for faceting
})


plt<-ggplot(all_cor_df, aes(x = RNA_Clone, y = DNA_Clone, fill = Correlation)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#313695", mid = "#ffffbf", high = "#a50026", 
                       midpoint = 0, limit = c(-1, 1), name = "Pearson\nCor") +
  facet_wrap(~ Sample, scales = "free", ncol = 4) + 
  theme_minimal(base_size = 12) +
  labs(
    title = "DNA vs RNA Subclone Alignments Per Sample",
    x = "RNA Clusters / Cell Types",
    y = "CopyKit DNA Subclones"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(plt,file="met_rna_clone_correlations.pdf",width=50,height=50,limitsize=FALSE)

```








getwd()
library(TreeAlign)
#generating mean value for all bins overlapping 500kb filtered bins
binned_rna<-mclapply(1:length(overlap_list),function(i) {
    x=as.data.frame(colMeans(scRNA[overlap_list[[i]],],na.rm=T))
    colnames(x)<-names(overlap_list)[i]
    return(x)
},mc.cores=50)

rna_500kb <- do.call("cbind",binned_rna)
rna_500kb <-t(rna_500kb)

#filter any met CNV bins not present in the rna
met_500kb <- scCNA@assays@data$segment_ratios[as.numeric(row.names(rna_500kb)),]

#filter rna and met to only cancer or lumhr cells
met_500kb<-met_500kb[,colnames(met_500kb) %in% row.names(obj@metadata)[obj@metadata$celltype %in% c("cancer","lumhr")]]

rna_500kb<-rna_500kb[,colnames(rna_500kb) %in% row.names(rna@meta.data)[rna@meta.data$celltype %in% c("cancer","lumhr")]]


# Create standard Seurat objects
met_obj <- CreateSeuratObject(counts = met_500kb, 
                                data = met_500kb, 
                                assay = "cna")
met_obj$orig.ident<-"met"
met_obj<-AddMetaData(met_obj,
        setNames(nm=row.names(obj@metadata),
            obj@metadata$cnv_clonename_500kb),col.name="met_clonename")
met_obj<-AddMetaData(met_obj,
        setNames(nm=row.names(obj@metadata),
            obj@metadata$Sample),col.name="sample")
LayerData(object = met_obj, assay = "cna", layer = "scale.data")<-as.matrix(met_500kb)
met_obj <- RunPCA(met_obj,features=Features(met_obj),npcs=30)

rna_obj <- CreateSeuratObject(counts = rna_500kb, 
                                data=rna_500kb, 
                                assay = "cna")
rna_obj$orig.ident<-"rna"
rna_obj<-AddMetaData(rna_obj,
        setNames(nm=row.names(rna@meta.data),
                rna@meta.data$rna_clonename),col.name="rna_clonename")
rna_obj<-AddMetaData(rna_obj,
        setNames(nm=row.names(rna@meta.data),
                rna@meta.data$sample),col.name="sample")
LayerData(object = rna_obj, assay = "cna", layer = "scale.data")<-as.matrix(rna_500kb)
rna_obj <- RunPCA(rna_obj,features=Features(rna_obj),npcs=30)

anchors <- FindTransferAnchors(
  reference = met_obj,
  reference.assay="cna",
  query.assay="cna",
  reference.reduction="pca",
  query = rna_obj,
  reduction = "pcaproject",          
  features = Features(rna_obj),
  scale = FALSE
)

predicted_clones <- TransferData(
  anchorset = anchors,
  refdata = met_obj$met_clonename,k.weight=30)

rna_obj <- AddMetaData(rna_obj, metadata = predicted_clones)

rna_obj <- IntegrateEmbeddings(
  anchorset = anchors,
  reference = met_obj,
  query = rna_obj,k.weight=30,
  new.reduction.name = "integrated_cna_pca"
)
met_obj[["integrated_cna_pca"]] <- met_obj[["pca"]]

merged_obj <- merge(met_obj, rna_obj,  merge.dr = c("integrated_cna_pca"))

# Run UMAP on the integrated coordinate reduction
merged_obj <- RunUMAP(merged_obj, reduction = "integrated_cna_pca", dims = 1:20)
plt1<-DimPlot(merged_obj, reduction="umap", group.by = c("orig.ident", "sample")) # View alignment of DNA and RNA cells
ggsave(plt1,file="test.pdf",width=50,height=50,limitsize=F)



merged_obj <- merge(met_obj, rna_obj)


merged_obj <- FindNeighbors(merged_obj, 
                            dims = 1:50, 
                            reduction = "pca")

merged_obj <- FindClusters(merged_obj, 
                            resolution = 2, 
                            cluster.name = "unintegrated_clusters")

merged_obj <- RunUMAP(merged_obj, 
                            dims = 1:50, 
                            reduction = "pca", 
                            reduction.name = "umap.unintegrated")

plt1<-DimPlot(merged_obj, 
                reduction = "umap.unintegrated", 
                group.by = c("orig.ident", "sample"))


merged_obj <- IntegrateLayers(object = merged_obj, 
                            method = CCAIntegration, 
                            orig.reduction = "pca", 
                            new.reduction = "integrated.cca", 
                            verbose = TRUE, 
                            features=Features(merged_obj))

merged_obj <- IntegrateLayers(object = merged_obj, 
                            method = RPCAIntegration, 
                            orig.reduction = "pca",
                            new.reduction = "integrated.rpca", 
                            verbose = TRUE,
                            features=Features(merged_obj))


plt1<-DimPlot(merged_obj, 
                reduction = "integrated.rpca", 
                group.by = c("orig.ident", "sample"))

ggsave(plt1,file="test.pdf",width=50,height=50,limitsize=F)

merged_obj <- IntegrateLayers(object = merged_obj, 
                                method = HarmonyIntegration, 
                                orig.reduction = "pca",
                                new.reduction = "harmony", 
                                verbose = TRUE,
                                features=Features(merged_obj))

plt1<-DimPlot(merged_obj, 
                reduction = "harmony", 
                group.by = c("orig.ident", "sample"))

ggsave(plt1,file="test.pdf",width=50,height=50,limitsize=F)

obj <- IntegrateLayers(object = obj, method = FastMNNIntegration, new.reduction = "integrated.mnn",
    verbose = FALSE)
obj <- IntegrateLayers(object = obj, method = scVIIntegration, new.reduction = "integrated.scvi",
    conda_env = "../miniconda3/envs/scvi-env", verbose = FALSE)

# Process DNA (CopyKit space)
met_obj <- ScaleData(met_obj)
met_obj <- RunPCA(met_obj, features=row.names(met_500kb),reduction.name = "dna_pca")

# Process DNA (CopyKat space)
rna_obj <- ScaleData(rna_obj)
rna_obj <- RunPCA(rna_obj, features=row.names(rna_500kb), reduction.name = "rna_pca")

anchors <- FindTransferAnchors(
  reference = met_obj,
  query = rna_obj,
  reference.reduction = "dna_pca",
  reduction = "pcaproject",
  features = row.names(rna_500kb)
)

rna_obj <- IntegrateEmbeddings(
  anchorset = anchors,
  reference = met_obj,
  query = rna_obj,
  reductions = "pcaproject"
)

# Run a single joint UMAP

merged_obj <- RunUMAP(merged_obj, reduction = "dna_pca", dims = 1:30)
DimPlot(merged_obj, group.by = "orig.ident") # Colors by DNA vs RNA platform



library(CCA)
result <- cc(met_500kb, rna_500kb)

#now time to integrate with CCA
cross_cov <- t(scale(met_500kb)) %*% scale(rna_500kb)  # P_bins x P_bins
K=50
svd_cca <- irlba(cross_cov, nu = K, nv = K)

# Step 5: Extract Canonical Loadings (Feature Weights)
loadings_met <- svd_cca$u  # P_bins x K (CopyKit weights)
loadings_rna <- svd_cca$v  # P_bins x K (CopyKAT weights)

# Step 6: Compute the Low-Dimensional Aligned Cell Embeddings
# Project the scaled data matrices into the low-dimensional shared subspace
shared_embedding_X <- scale(met_500kb) %*% loadings_met  # N_cells x K
shared_embedding_Y <- scale(rna_500kb) %*% loadings_rna  # N_cells x K

# Step 7: L2-Normalize the cell embeddings
# This step is critical in single-cell integration to remove scale differences
shared_embedding_X <- shared_embedding_X / sqrt(rowSums(shared_embedding_X^2))
shared_embedding_Y <- shared_embedding_Y / sqrt(rowSums(shared_embedding_Y^2))

# Step 8: Create the integrated consensus matrix
integrated_cca_space <- (shared_embedding_X + shared_embedding_Y) / 2

umap_coords <- uwot::umap(integrated_cca_space)
pdf("test.pdf")
plot(umap_coords, col = "blue", pch = 16, main = "Integrated Space")
dev.off()

-->