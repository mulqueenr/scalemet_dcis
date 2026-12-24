# using KLONE and reticulate to coembed RNA in called DNA copy number events
https://github.com/NakhlehLab/KLONE/blob/main/data/README.md

The expression and copy-number matrices
crc/processed/ holds the six AnnData files the pipeline reads (29 MB in total):

crc/processed/rna_<patient>.h5ad    raw read counts, cells x 12,939 genes
crc/processed/cnv_<patient>.h5ad    copy number per gene, cells x 56,486 genes
X: integer matrix, cells x genes
obs_names: cell barcodes, shared across the two files for the anchor cells
obs: sample, patient, n_genes
var_names: Ensembl gene IDs; the pipeline uses the 12,894 genes common to both files
var: gene (symbol), Chromosome, Start, End, strand, n_cells


After KLONE runs, I then assign each cell to a clone by confidence value. 

All non-lumhr/non-cancer > assigned diploid.
If clones can not be reliably told apart (higher than the marginal clone next under) they are assigned aneuploid.

```R
library(Rsamtools)
library(GenomicRanges)
library(RColorBrewer)
library(ComplexHeatmap)
library(parallel)
library(BiocParallel)
library(Matrix)
library(ggplot2)
library(amethyst)
library(rtracklayer)
library(Seurat)
library(reticulate)
library(tidyr)
set.seed(111)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(patchwork)
library(ragg)
#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="03_klone_cnv_rna_embedding"
wd=paste(sep="/",project_data_directory,processing_folder)
dir.create(wd)
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/sbio_data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

#read in gtf to make gene x cnv for met data
gtf<-rtracklayer::import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf_markers<- gtf %>% 
    as.data.frame() %>% 
    dplyr::filter(type=="gene") %>% 
    dplyr::filter(gene_name %in% Features(rna)) %>% 
    dplyr::distinct(gene_name, .keep_all = TRUE) %>% 
    GRanges()


#read in cyto info
cyto=read.table(file="/sbio_data/rmulqueen/projects/scalebio_dcis/ref/cytoBand.txt",sep="\t")
colnames(cyto)<-c("chr","start","end","band","stain")
cyto$arm<-substring(cyto$band, 1, 1)
cyto<-cyto[!is.na(cyto$band),]
cyto<-cyto[cyto$chr %in% c(paste0("chr",1:22),"chrX"),]
table(cyto$stain) #set colors for these

arm_col=c("p"="grey","q"="darkgrey")
band_col=c("acen"="#99746F","gneg"="white","gpos100"="black","gpos25"="lightgrey","gpos50"="grey","gpos75"="darkgrey","gvar"="#446879")

percent_met_col<-colorRamp2(c(100,75,60),c("black","white","#FF00FF"))

celltype_col=c(
    #orange and reds
    "pericyte"="#F1D302",
    "peri_VSMC"="#F1D302",#coarse calling of celltype
    "fibroblast"="#780000",
    "endothelial"="#F86624",
    "adipocyte"="brown",

    #blues
    "myeloid"="#0B5563",
    "bcell"="#98C1D9",
    "tcell"="#43BCCD",

    #purple and high contrast green
    "basal"="#f72585",
    "lumsec"="#C490D1",
    "lumhr"="#412854",
    "cancer"="#99ffd3")


    smooth_chr <- function(mat, window = 101) {
        n_genes <- ncol(mat)
        if (n_genes < 5) return(mat)
        w <- min(window, n_genes)
        if (w %% 2 == 0) w <- w - 1
        half <- floor(w / 2)
        
        # Pyramidal weights (like inferCNV)
        weights <- c(seq_len(half + 1), rev(seq_len(half)))
        weights <- weights / sum(weights)
        
        # Pad edges by reflecting boundary columns to avoid edge shrinkage
        pad_left  <- mat[, rev(seq_len(half)), drop = FALSE]
        pad_right <- mat[, rev(seq(n_genes - half + 1, n_genes)), drop = FALSE]
        mat_pad   <- cbind(pad_left, mat, pad_right)
        
        # Convolve along columns
        smoothed <- t(apply(mat_pad, 1, function(x) {
            as.numeric(stats::filter(x, weights, sides = 2))[(half + 1):(half + n_genes)]
        }))
        colnames(smoothed) <- colnames(mat)
        rownames(smoothed) <- rownames(mat)
        return(smoothed)
    }

run_klone_per_sample<-function(sample_in="BCMDCIS41T",margin_cutoff=0.05){
    print(paste("Running KLONE to align cnvs with RNA...",sample_in))
    #prepare metadata
    rna_metadata<-rna@meta.data
    rna_metadata$Sample<-rna_metadata$sample
    rna_metadata<- rna_metadata %>% 
        dplyr::filter(Sample==sample_in) %>%
        dplyr::filter(coarse_celltype != "suspected_doublet")
    met_metadata<- obj@metadata %>% 
        dplyr::filter(Sample==sample_in) %>% 
        dplyr::filter(cnv_clonename_500kb!="NA")

    #get raw rna counts
    rna_sample<-subset(rna,cells=row.names(rna_metadata))
    rna_cell_x_gene<-FetchData(rna_sample,layer="counts",vars=gtf_markers$gene_name)

    #assign gene cnvs by gtf overlap
    cnv_bins <- obj@genomeMatrices$scquantum_cnv %>% 
                    dplyr::select(row.names(met_metadata)) %>% 
                    as.data.frame() %>% 
                    as.matrix()
    coords <- do.call(rbind, strsplit(rownames(cnv_bins), "_"))
    #make mapping index
    bin_gr <- GRanges(
        seqnames = coords[, 1],
        ranges = IRanges(
            start = as.numeric(coords[, 2]),
            end   = as.numeric(coords[, 3])))
    hits <- findOverlaps(gtf_markers, bin_gr)
    gene_bin_mat <- sparseMatrix(
                        i = queryHits(hits),
                        j = subjectHits(hits),
                        x = 1,
                        dims = c(length(gtf_markers), length(bin_gr)),
                        dimnames = list(gtf_markers$gene_name, rownames(cnv_bins)))

    bins_per_gene <- rowSums(gene_bin_mat)
    valid_genes <- bins_per_gene > 0
    gene_bin_mat <- gene_bin_mat[valid_genes, ] / bins_per_gene[valid_genes]
    cnv_cell_x_gene <- t(as.matrix(gene_bin_mat %*% cnv_bins))

    clone_labels<-data.frame(n_cnv=row.names(met_metadata),clone=met_metadata$cnv_clonename_500kb)
    clone_labels <- clone_labels %>% 
        dplyr::mutate(clone = stringr::str_sub(clone, -1) %>% stringr::str_replace("d", "0") %>% as.integer())

    #align genes
    shared_genes <- intersect(colnames(rna_cell_x_gene), colnames(cnv_cell_x_gene))
    rna_cell_x_gene  <- as.matrix(rna_cell_x_gene[, shared_genes])
    cnv_cell_x_gene  <- as.matrix(cnv_cell_x_gene[, shared_genes])
    print("Aligned genes to CNV windows...")

    print("Filtering to informative regions...")
    #align cnv cell names
    valid_clone_df <- clone_labels[!is.na(clone_labels$clone), ]
    shared_cells   <- intersect(rownames(cnv_cell_x_gene), valid_clone_df$n_cnv)

    cnv_cell_x_gene    <- cnv_cell_x_gene[shared_cells, ]
    clone_labels <- as.integer(clone_labels[clone_labels$n_cnv %in% shared_cells,]$clone)

    #klone has a built in gene filtering so no need to filter by variance first
    #filter to any sites with both RNA and CNV variance

    #now run KLONE through reticulate
    #so clone is calculated on a subset of genes, but all are plotted in the heatmap (klone-used genes are annotated in column)
    print("Running KLONE via reticulate...")

    np <- reticulate::import("numpy", convert = FALSE)
    klone <- reticulate::import_from_path("klone",path = "/data/rmulqueen/projects/scalebio_dcis/tools/KLONE")

    #keep list of genes to annotation bar for plot
    klone_genes <- colnames(rna_cell_x_gene)[shared_genes]
    rna_np    <- np$array(rna_cell_x_gene[, shared_genes], dtype = "float64")
    cnv_np    <- np$array(cnv_cell_x_gene[, shared_genes], dtype = "float64")
    labels_np <- np$array(clone_labels, dtype = "int64")

    res <- klone$KLONE()$assign(rna_np, cnv_np, labels_np)

    # Extract predictions back to R
    pred_labels <- as.integer(reticulate::py_to_r(res[[1]]))
    scores_mat  <- as.matrix(reticulate::py_to_r(res[[2]]))

    #first assign strong diploid signals, then assign aneuploid level clones
    clone_ids <- sort(unique(clone_labels))
    top_score = apply(scores_mat, 1, max, na.rm = TRUE)
    results <- data.frame(
            cell= rownames(rna_cell_x_gene),
            assigned_clone = pred_labels,
            top_score= top_score
        )

    scores_mat<-as.data.frame(scores_mat)
    colnames(scores_mat)<-unlist(lapply(clone_ids,function(x) {ifelse(x=="0",paste0(sample_in,"_diploid"),paste0(sample_in,"_c",x))}))
    row.names(scores_mat)<-rownames(rna_cell_x_gene)

    margin <- if (ncol(scores_mat) > 1) {
        apply(scores_mat, 1, function(x) {
            s <- sort(x, decreasing = TRUE)
            s[1] - s[2]
        })
    } else {
        rep(NA_real_, nrow(scores_mat))
    }

    results<-cbind(results,scores_mat)
    results$coarse_celltype<-rna_metadata[results$cell,]$coarse_celltype
    results$margin<-margin
    is_epithelial <- rna_metadata[results$cell,]$coarse_celltype %in% c("lumhr", "cancer","lumsec")
    is_copykat_aneuploid <- rna_metadata[results$cell,]$rna_ploidy %in% c("aneuploid")

    #send clone identity to general class "aneuploid" if we arent sure of which clone it is
    print("Assigning high confidence cells to clones...")
    results$clonename <- dplyr::case_when(
    !is_epithelial ~ paste0(sample_in, "_diploid"), # all non lumhr/cancer/lumsec assigned to diploid
    ncol(scores_mat) == 1 & is_copykat_aneuploid ~ paste0(sample_in, "_aneuploid"), # no MET clones, fallback to CopyKAT aneuploid
    ncol(scores_mat) == 1 ~ paste0(sample_in, "_diploid_luminal"), # no MET clones, CopyKAT diploid/NA -> luminal
    ncol(scores_mat) > 1 & results$assigned_clone == 0 ~ paste0(sample_in, "_diploid_luminal"), # epithelial with top value diploid as diploid
    ncol(scores_mat) > 1 & results$margin < margin_cutoff ~ paste0(sample_in, "_aneuploid"), # nonconfident clone calls to aneuploid bucket
    TRUE ~ paste0(sample_in, "_c", results$assigned_clone) # confident clone calls (large margin)
    )

    outdir=paste0(wd,"/",sample_in)
    dir.create(outdir)
    #set clonename to diploid for all nonlumhr/cancer cells

    #discrepancy between assigned clone and clonename due to this correction
    saveRDS(results,file=paste0(outdir,"/",sample_in,".klone.results.rds"))
    

    ########################################
    #Plot Clone Probabilities
    ########################################
    chr_levels <- paste0("chr", c(1:22, "X", "Y"))

    gene_annot <- as.data.frame(gtf_markers) %>%
        dplyr::filter(gene_name %in% colnames(cnv_cell_x_gene), seqnames %in% chr_levels) %>%
        dplyr::mutate(seqnames = factor(seqnames, levels = chr_levels)) %>%
        dplyr::arrange(seqnames, start)

    ordered_genes <- gene_annot$gene_name
    chr_split     <- gene_annot$seqnames
    cnv_mat <- cnv_cell_x_gene[, ordered_genes]
    rna_raw <- rna_cell_x_gene[, ordered_genes]

    dna_clone_vec <- met_metadata[rownames(met_metadata) %in% rownames(cnv_mat), ]$cnv_clonename_500kb
    rna_clone_vec <- results[results$cell %in% rownames(rna_raw),]$clonename

    #order clones
    all_clones <- unique(c(as.character(dna_clone_vec), as.character(rna_clone_vec)))

    normal_diploid <- intersect(paste0(sample_in, "_diploid"), all_clones)
    cancer_diploid <- intersect(paste0(sample_in, "_diploid_lumhr"), all_clones)
    aneuploid_unassigned <- intersect(paste0(sample_in, "_aneuploid"), all_clones)
    subclones <- sort(setdiff(all_clones, c(normal_diploid, cancer_diploid, aneuploid_unassigned)))
    clone_levels <- c(normal_diploid, cancer_diploid, aneuploid_unassigned, subclones)
    n_clones <- length(clone_levels)
    dna_clones <- factor(dna_clone_vec, levels = clone_levels)
    rna_clones <- factor(rna_clone_vec, levels = clone_levels)


    clone_colors <- setNames(
    colorRampPalette(brewer.pal(9, "Pastel1"))(n_clones),
    clone_levels
    )


    #plot probabilities to get a sense
    print("Plotting confidence per cell assignment...")

    # extract the probability columns into a numeric matrix
    prob_cols <- grep(paste0("^", sample_in, "_"), colnames(results), value = TRUE)
    prob_mat  <- as.matrix(results[, prob_cols, drop = FALSE])
    rownames(prob_mat) <- results$cell

    # clean column names for display (e.g., "diploid", "c1", "c2", "c3")
    colnames(prob_mat) <- sub(paste0("^", sample_in, "_"), "", colnames(prob_mat))

    prob_col <- colorRamp2(
        c(0, 0.25, 0.5, 0.75, 1.0),
        c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"))

    conf_col <- colorRamp2(
        c(0, 0.5, 1.0),
        c("#F7FCF5", "#74C476", "#00441B"))

    # Compartment flag to clearly separate target epithelial cells vs. diploid controls
    compartment <- ifelse(
        results$coarse_celltype %in% c("lumhr", "cancer"),
        "Epithelial",
        "Non-Epithelial")

    # 3. Left row annotations (Final Call, Compartment, Cell Type, Top Confidence)
    row_ha <- rowAnnotation(
        final_call  = results$clonename,
        compartment = compartment,
        cell_type   = results$coarse_celltype,
        confidence  = results$confidence,
        col = list(
            final_call  = clone_colors, # uses your existing clone_colors vector
            compartment = c("Epithelial" = "#D95F02", "Non-Epithelial" = "#7570B3"),
            cell_type   = celltype_col, # uses your existing celltype_col vector
            confidence  = conf_col
        ),
        simple_anno_size = unit(3, "mm"),
        annotation_name_gp = gpar(fontsize = 8)
    )

    # plot clustered heatmap
    ht_probs <- Heatmap(
        prob_mat,
        name= "Posterior Prob",
        col= prob_col,
        cluster_rows= TRUE,
        cluster_columns= FALSE, # Keeps diploid -> c1 -> c2 -> c3 in logical order
        show_row_names= FALSE,
        row_split = results$clonename, # Groups cells by final call, clusters within each group
        cluster_row_slices= FALSE,
        row_title_rot= 0,
        row_title_gp= gpar(fontsize = 9, fontface = "bold"),
        row_gap= unit(1.5, "mm"),
        column_names_rot= 45,
        column_names_gp= gpar(fontsize = 10, fontface = "bold"),
        left_annotation= row_ha,
        use_raster= TRUE,
        raster_by_magick= TRUE,
        raster_quality= 1,
        border= TRUE,
        column_title= paste(sample_in, "- KLONE Clonal Posterior Probabilities"))

    pdf(paste0(outdir,"/",sample_in,".klone.results.probability.heatmap.pdf"))
    draw(ht_probs, merge_legend = TRUE)
    dev.off()



    ########################################
    #Now plot CNV and RNA for sample together
    ########################################
    #filter expression
    print("Plotting heatmap of CNVs sliced by modality and clone...")

    keep_expr      <- colMeans(rna_raw > 0) >= 0.05
    rna_filt       <- rna_raw[, keep_expr]
    chr_split_filt <- droplevels(chr_split[keep_expr])
    cnv_mat_filt   <- cnv_mat[, keep_expr]

    #normalize expression
    rna_norm <- log1p((rna_filt / pmax(rowSums(rna_filt), 1)) * 1e4)
    rna_z    <- scale(rna_norm)
    rna_z[is.na(rna_z)] <- 0

    #subtract diploid cells from expression
    diploid_cells <- rownames(rna_z)[which(rna_clones %in% normal_diploid)]
    if (length(diploid_cells) > 50) {
    diploid_baseline <- colMeans(rna_z[diploid_cells, , drop = FALSE])
    rna_z <- sweep(rna_z, 2, diploid_baseline, "-")
    }

    # clamp single-gene outliers before smoothing
    rna_z[rna_z >  2] <-  2
    rna_z[rna_z < -2] <- -2
    rna_mat<-rna_z
    colnames(rna_mat) <- ordered_genes[keep_expr]
    rna_mat[is.na(rna_mat)] <- 0

    # apply smoothing independently within each chromosome so signals don't bleed across chr boundaries
    chr_indices <- split(seq_len(ncol(rna_mat)), chr_split_filt)
    rna_smooth_list <- lapply(chr_indices, function(idx) {
        smooth_chr(rna_mat[, idx, drop = FALSE], window = 50)
    })
    rna_mat <- do.call(cbind, rna_smooth_list)[, colnames(rna_mat), drop = FALSE]

    # center each cell (removes cell-specific global transcriptional shift) & scale gently
    rna_mat <- sweep(rna_mat, 1, rowMeans(rna_mat, na.rm = TRUE), "-")
    rna_mat <- rna_mat / sd(rna_mat, na.rm = TRUE) # Global scaling preserves relative copy-number amplitude
    rna_mat[is.na(rna_mat)] <- 0

    #set colors
    lim <- round(as.numeric(quantile(abs(rna_mat), 0.95, na.rm = TRUE)), 2)
    rna_col <- colorRamp2(
    c(-lim, -lim / 1.5, 0, lim / 1.5, lim),
    c("#053061", "#8caec4", "#F7F7F7", "#cf9d96", "#67001F"))

    cnv_col <- colorRamp2(
    c(0, 1, 2, 3, 4, 6),
    c("#2166AC", "#67A9CF", "#F7F7F7", "#F4A582", "#D6604D", "#67001F"))

    clone_colors <- setNames(
        colorRampPalette(brewer.pal(9, "Pastel1"))(length(clone_levels)),
        clone_levels)

    panel_height <- unit(5, "inch")

    shared_plot_genes <- intersect(colnames(cnv_mat), colnames(rna_mat))
    cnv_mat <- cnv_mat[, shared_plot_genes, drop = FALSE]
    rna_mat <- rna_mat[, shared_plot_genes, drop = FALSE]

    #set annotations
    gene_annot_filt <- gene_annot[keep_expr, ]
    gene_mid <- floor((gene_annot_filt$start + gene_annot_filt$end) / 2)
    genes_gr <- GRanges(
        seqnames = gene_annot_filt$seqnames,
        ranges   = IRanges(start = gene_mid, end = gene_mid))
    cyto_gr <- GRanges(
        seqnames = cyto$chr,
        ranges   = IRanges(start = cyto$start + 1, end = cyto$end),
        stain    = cyto$stain,
        arm      = cyto$arm)
    hits <- findOverlaps(genes_gr, cyto_gr, select = "first")

    gene_stain <- as.character(cyto_gr$stain[hits])
    gene_arm   <- as.character(cyto_gr$arm[hits])

    is_klone_gene <- ifelse(shared_plot_genes %in% klone_genes, "Used", "Unused")
    klone_gene_col <- c("Used" = "#ff0000", "Unused" = "#ffffff")

    top_cyto_anno <- HeatmapAnnotation(
        arm        = gene_arm,
        band       = gene_stain,
        klone_gene = is_klone_gene,
        col        = list(
            arm        = arm_col,
            band       = band_col,
            klone_gene = klone_gene_col
        ),
        simple_anno_size     = unit(2.5, "mm"),
        annotation_name_side = "right",
        annotation_name_gp   = gpar(fontsize = 6)
    )


    ht_cnv <- Heatmap(
    cnv_mat,
    height = panel_height,   
    name = "DNA Copy Number",
    col = cnv_col,
    column_split = chr_split_filt,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    column_title_rot = 90,
    column_title_gp = gpar(fontsize = 9),
    column_gap = unit(0.5, "mm"),
    row_split = dna_clones,
    top_annotation=top_cyto_anno,
    cluster_rows = TRUE,
    cluster_row_slices = FALSE,
    show_row_names = FALSE,
    row_title = "%s",
    row_title_rot = 0,
    row_gap = unit(1, "mm"),
    left_annotation = rowAnnotation(
        clone = dna_clones,
        celltype = met_metadata[row.names(met_metadata) %in% row.names(cnv_mat),]$celltype,
        col = list(clone = clone_colors,
        celltype=celltype_col),
        show_annotation_name = FALSE),
    use_raster = TRUE,
    raster_by_magick = TRUE,
    raster_quality = 1,
    border = FALSE)

    rownames(results) <- results$cell
    rna_conf_vec <- results[rownames(rna_mat), "top_score"]
    rna_margin_vec <- results[rownames(rna_mat), "margin"]
    if(var(rna_conf_vec)>0){
        conf_col <- colorRamp2(
        c(min(rna_conf_vec, na.rm = TRUE),
          median(rna_conf_vec, na.rm = TRUE),
          max(rna_conf_vec, na.rm = TRUE)),
        c("#F7FCF5", "#74C476", "#00441B")
    )} else { conf_col <- colorRamp2(c(0,1),c("#F7FCF5","#00441B"))}

    margin_col <- colorRamp2(
        c(0, 0.25, 0.5),
        c("#F7FBFF", "#6BAED6", "#08306B")
    )

    ht_rna <- Heatmap(
    rna_mat,
    height = panel_height,   
    name = "RNA Expr (Z)",
    col = rna_col,
    column_split = chr_split_filt,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    column_title = NULL,
    column_gap = unit(0.5, "mm"),
    row_split = rna_clones,
    cluster_rows = TRUE,
    cluster_row_slices = FALSE,
    show_row_names = FALSE,
    row_title = "%s",
    row_title_rot = 0,
    row_gap = unit(1, "mm"),
    left_annotation = rowAnnotation(
        clone = rna_clones,
        celltype = rna_metadata[row.names(rna_metadata) %in% row.names(rna_mat),]$coarse_celltype,
        confidence = rna_conf_vec,
        margin     = rna_margin_vec,
        col = list(
            clone      = clone_colors,
            celltype   = celltype_col,
            confidence = conf_col,
            margin     = margin_col),
        show_annotation_name = FALSE,
        show_legend = TRUE),
    use_raster = TRUE,
    raster_by_magick = TRUE,
    raster_quality = 1,
    border = FALSE)

    out_pdf=paste0(outdir,"/",sample_in,".klone.heatmap.pdf")
    pdf(out_pdf, width = 15, height = 12)
    ht_list <- ht_cnv %v% ht_rna
    draw(ht_list, ht_gap = unit(4, "mm"))
    dev.off()
    saveRDS(rna_mat,file=paste0(outdir,"/",sample_in,".klone.rna_mat.rds"))
    saveRDS(cnv_mat,file=paste0(outdir,"/",sample_in,".klone.cnv_mat.rds"))

    clone_conf_summary <- results %>%
        dplyr::group_by(clonename, assigned_clone) %>%
        dplyr::summarise(
            n_cells       = dplyr::n(),
            mean_conf     = mean(top_score, na.rm = TRUE),
            mean_margin    = mean(margin, na.rm = TRUE),
            .groups       = "drop"
        ) %>%
        dplyr::arrange(clonename)

    print(clone_conf_summary)

}

for(x in unique(obj@metadata$Sample)){run_klone_per_sample(sample_in=x)}
```

Plot klone results and update cell metadata

```R
rna_heatmap <- function(rna_sub, rna_mat, klone_dat, gtf_markers, celltype_col,
                        panel_height = unit(5, "inch"),
                        rna_clones_vec = setNames(nm = row.names(klone_dat), klone_dat$clonename)) {

  cells_in       <- intersect(row.names(klone_dat), Cells(rna_sub))
  klone_dat      <- klone_dat[cells_in, , drop = FALSE]
  rna_mat        <- rna_mat[cells_in, , drop = FALSE]
  rna_metadata   <- as.data.frame(rna_sub@meta.data[cells_in, , drop = FALSE])
  rna_clones_vec <- rna_clones_vec[cells_in]
  rna_clones     <- rna_clones_vec

  # Match chromosome split strictly to colnames(rna_mat) order
  clone_levels   <- unique(rna_clones_vec)
  gtf_df         <- as.data.frame(gtf_markers)
  chr_split_filt <- gtf_df$seqnames[match(colnames(rna_mat), gtf_df$gene_name)]

  rna_conf_vec   <- setNames(nm = row.names(klone_dat), klone_dat$top_score)
  rna_margin_vec <- setNames(nm = row.names(klone_dat), klone_dat$margin)

  # Color scales
  if (var(rna_conf_vec, na.rm = TRUE) > 0) {
    conf_col <- colorRamp2(
      c(min(rna_conf_vec, na.rm = TRUE),
        median(rna_conf_vec, na.rm = TRUE),
        max(rna_conf_vec, na.rm = TRUE)),
      c("#F7FCF5", "#74C476", "#00441B")
    )
  } else {
    conf_col <- colorRamp2(c(0, 1), c("#F7FCF5", "#00441B"))
  }

  margin_col <- colorRamp2(c(0, 0.25, 0.5), c("#F7FBFF", "#6BAED6", "#08306B"))

  clone_colors <- setNames(
    colorRampPalette(brewer.pal(9, "Pastel1"))(length(clone_levels)),
    clone_levels
  )

  lim <- round(as.numeric(quantile(abs(rna_mat), 0.95, na.rm = TRUE)), 2)
  rna_col <- colorRamp2(
    c(-lim, -lim / 1.5, 0, lim / 1.5, lim),
    c("#053061", "#8caec4", "#F7F7F7", "#cf9d96", "#67001F")
  )

  # Keep rowAnnotation vectorized (no use_raster = TRUE) while rasterizing rna_mat body
  ht_rna <- Heatmap(
    rna_mat,
    height = panel_height,
    name = "RNA Expr (Z)",
    col = rna_col,
    column_split = chr_split_filt,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    column_title = NULL,
    column_gap = unit(0.5, "mm"),
    row_split = rna_clones,
    show_row_dend = FALSE,
    cluster_rows = TRUE,
    cluster_row_slices = FALSE,
    show_row_names = FALSE,
    row_title = "%s",
    row_title_rot = 0,
    row_gap = unit(1, "mm"),
    left_annotation = rowAnnotation(
      clone      = rna_clones,
      celltype   = rna_metadata[rownames(rna_mat), "coarse_celltype"],
      confidence = rna_conf_vec,
      margin     = rna_margin_vec,
      col = list(
        clone      = clone_colors,
        celltype   = celltype_col,
        confidence = conf_col,
        margin     = margin_col
      ),
      show_annotation_name = FALSE,
      show_legend = TRUE
    ),
    use_raster = TRUE,
    raster_by_magick = FALSE,
    raster_quality = 4,
    border = FALSE
  )

  return(ht_rna)
}

rna_umap <- function(rna_sub, samp, rna_clones_vec, celltype_col = NULL) {
  rna_sub <- AddMetaData(rna_sub, rna_clones_vec, col.name = "clone")
  p1 <- DimPlot(rna_sub, group.by = "clone", reduction = "umap", raster = TRUE, raster.dpi = c(512, 512)) +
    ggtitle(paste(samp, "- Clone"))
  p2 <- DimPlot(rna_sub, group.by = "coarse_celltype", reduction = "umap", cols = celltype_col, raster = TRUE, raster.dpi = c(512, 512)) +
    ggtitle(paste(samp, "- Cell Type"))
  return(p1 / p2)
}

rsync -av --include='*/' --include='*.pdf' --exclude='*' -e \
ssh rmulqueen@qcprpevo.mdanderson.edu:/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1/03_klone_cnv_rna_embedding \
/Users/rmulqueen/Documents/klone

rna_mat_files <- list.files(path = wd, pattern = "\\.klone\\.rna", recursive = TRUE, full.names = TRUE)
klone_res_files <- list.files(path = wd, pattern = "\\.klone\\.results\\.rds$", recursive = TRUE, full.names = TRUE)

names(rna_mat_files)   <- basename(dirname(rna_mat_files))
names(klone_res_files) <- basename(dirname(klone_res_files))

# Use intersect() instead of union() so samples missing either file don't crash readRDS()
rna_samples <- intersect(names(rna_mat_files), names(klone_res_files))

klone_rna_results <- lapply(setNames(rna_samples, rna_samples), function(samp) {
  list(
    rna     = unname(rna_mat_files[samp]),
    results = unname(klone_res_files[samp])
  )
})


rna_mat_files <- list.files(path = wd, pattern = "\\.klone\\.rna", recursive = TRUE, full.names = TRUE)
klone_res_files <- list.files(path = wd, pattern = "\\.klone\\.results\\.rds$", recursive = TRUE, full.names = TRUE)

names(rna_mat_files)   <- basename(dirname(rna_mat_files))
names(klone_res_files) <- basename(dirname(klone_res_files))

# Use intersect() instead of union() so samples missing either file don't crash readRDS()
rna_samples <- intersect(names(rna_mat_files), names(klone_res_files))

klone_rna_results <- lapply(setNames(rna_samples, rna_samples), function(samp) {
  list(
    rna     = unname(rna_mat_files[samp]),
    results = unname(klone_res_files[samp])
  )
})

klone_updates_list <- lapply(rna_samples, function(samp) {
  message("Processing sample: ", samp)
  klone_dat <- base::readRDS(klone_rna_results[[samp]]$results)
  rna_mat   <- base::readRDS(klone_rna_results[[samp]]$rna)

  # Safely intersect cells before subsetting Seurat object
  valid_cells <- intersect(rownames(klone_dat), Cells(rna))
  rna_sub     <- subset(rna, cells = valid_cells)
  klone_dat   <- klone_dat[valid_cells, , drop = FALSE]
  rna_mat     <- rna_mat[valid_cells, , drop = FALSE]

  # Fix: assign gsub() result back to klone_dat$clonename
  if (samp == "BCMDCIS79T_24hTis_IDC") {
    klone_dat$clonename <- gsub("BCMDCIS79T_24hTis_IDC", "BCMDCIS79T_24hTis_DCIS", klone_dat$clonename)
  }

  rna_metadata <- as.data.frame(rna_sub@meta.data)

  # 1. CopyKit baseline UMAP
  print("Generating copykit results heatmap and umap")
  copykit_clones_vec <- setNames(rna_sub@meta.data[valid_cells, "rna_clonename"], nm = valid_cells)
  plt2 <- rna_umap(rna_sub = rna_sub, samp = samp, rna_clones_vec = copykit_clones_vec, celltype_col = celltype_col)

  # 2. KLONE aneuploidy calls & celltype reconciliation
  print("Generating KLONE results heatmap and umap")
  rna_clones_vec <- setNames(klone_dat[valid_cells, "clonename"], nm = valid_cells)
  klone_celltype <- setNames(rna_metadata[valid_cells, "coarse_celltype"], nm = valid_cells)

  is_diploid   <- grepl("_diploid", rna_clones_vec)
  is_aneuploid <- !is_diploid & !is.na(rna_clones_vec)
  previous_cancer_calls <- klone_celltype[klone_celltype == "cancer" & !is.na(klone_celltype)]

  # Adjust previous cancer cells now called diploid -> lumhr
  old_aneuploid_corrected <- valid_cells[valid_cells %in% names(previous_cancer_calls) & is_diploid]
  if (length(old_aneuploid_corrected) > 0) {
    print(paste("Adjusting", length(old_aneuploid_corrected), "previous called RNA cancer cells to lumhr..."))
    klone_celltype[old_aneuploid_corrected] <- "lumhr"
  }

  # Adjust non-cancer cells now called aneuploid -> cancer
  new_aneuploid_corrected <- valid_cells[!(valid_cells %in% names(previous_cancer_calls)) & is_aneuploid]
  if (length(new_aneuploid_corrected) > 0) {
    print(paste("Adjusting", length(new_aneuploid_corrected), "newly identified aneuploid cells to cancer..."))
    klone_celltype[new_aneuploid_corrected] <- "cancer"
  }

  # Save per-cell reconciled metadata (includes cell barcodes, updated celltype, and clone)
  updated_cell_meta <- data.frame(
    cell_id  = valid_cells,
    celltype = klone_celltype,
    clone    = rna_clones_vec,
    row.names = valid_cells,
    stringsAsFactors = FALSE
  )
  base::saveRDS(updated_cell_meta, file = file.path(wd, samp, paste0(samp, ".klone.metadata.rds")))

  # Update rna_sub coarse_celltype so plt4 reflects the reconciled cancer/lumhr labels
  rna_sub$coarse_celltype <- klone_celltype[Cells(rna_sub)]
  plt4 <- rna_umap(rna_sub = rna_sub, samp = samp, rna_clones_vec = rna_clones_vec, celltype_col = celltype_col)

  # 3. Plot together
  out_png <- file.path(wd, samp, paste0(samp, ".copykit.klone.comparison.heatmap.png"))
  print("Plotting together")
  ragg::agg_png(out_png, width = 16, height = 10, units = "in", res = 300)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nrow = 2, ncol = 2, widths = unit(c(2, 1), "null"))))

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(plt2, newpage = FALSE)
  popViewport()

  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(plt4, newpage = FALSE)
  popViewport()
  dev.off()
  print(out_png)

  # 4. Compare DNA methylation clone counts vs RNA KLONE counts (fixed in_dat -> klone_dat)
  obj_counts <- obj@metadata %>% filter(Sample == samp)
  if (sum(obj_counts$celltype == "lumhr", na.rm = TRUE) > 1) {
    obj_counts$cnv_clonename_500kb[obj_counts$celltype == "lumhr"] <- paste0(samp, "_diploid_lumhr")
  }
  obj_counts    <- obj_counts %>% count(clonename = cnv_clonename_500kb, name = "met_cells")
  in_dat_counts <- klone_dat %>% count(clonename, name = "rna_cells")

  clone_comp <- full_join(obj_counts, in_dat_counts, by = "clonename") %>%
    mutate(Sample = samp, met_cells = replace_na(met_cells, 0), rna_cells = replace_na(rna_cells, 0)) %>%
    relocate(Sample, clonename)
  print(clone_comp)

    #return data frame with new cancer assignments
    data.frame(
    klone_celltype = klone_celltype[valid_cells],
    klone_clone    = rna_clones_vec[valid_cells],
    row.names      = valid_cells,
    stringsAsFactors = FALSE
  )
})


# Combine all samples into a single cell-indexed data.frame
all_klone_meta <- do.call(rbind, klone_updates_list)

# Add both columns into the full Seurat object at once (unmatched cells automatically get NA)
rna<-readRDS("/sbio_data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")
rna <- AddMetaData(rna, metadata = all_klone_meta)

p1 <- DimPlot(rna, group.by = "klone_clone", reduction = "umap", raster = TRUE, raster.dpi = c(1024, 1024),label = TRUE, repel = TRUE) +ggtitle("Klone")
p2 <- DimPlot(rna, group.by = "klone_celltype", reduction = "umap", order="cancer",cols = celltype_col, raster = TRUE, raster.dpi = c(1024, 1024),label = TRUE, repel = TRUE) +ggtitle("updated_celltype")
p3 <- DimPlot(rna, group.by = "coarse_celltype", reduction = "umap", order="cancer",cols = celltype_col, raster = TRUE, raster.dpi = c(1024, 1024),label = TRUE, repel = TRUE) + ggtitle("old_celltype")
combined_umap <- ((p1 | p2) / (p3 | plot_spacer())) & NoLegend()
ggsave(combined_umap, file = "rna.klone.umap.pdf", width = 10, height = 8)

saveRDS(rna,"/sbio_data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")




##############################
#Assign integer cnvs to rna by KLONE assigned matches
library(Rsamtools)
library(GenomicRanges)
library(RColorBrewer)
library(ComplexHeatmap)
library(parallel)
library(BiocParallel)
library(Matrix)
library(ggplot2)
library(amethyst)
library(rtracklayer)
library(Seurat)
library(reticulate)
library(tidyr)
set.seed(111)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(patchwork)
library(ragg)
#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="03_klone_cnv_rna_embedding"
wd=paste(sep="/",project_data_directory,processing_folder)
dir.create(wd)
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/sbio_data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

#read GTF for RNA annotation
gtf<-rtracklayer::import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf_markers<-gtf %>% as.data.frame() %>%  filter(type=="gene") %>% filter(gene_type=="protein_coding") %>% GRanges()

get_mode <- function(x, na.rm = TRUE) {
  if (na.rm) x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

#run similar cnv-effect on RNA by linking clone names

#replicate how i got modal values per cnv event
  # filter metadata to non-WGD cancer clones (matching your methylation setup)
  split_variables <- c("Group", "batch_method", "Age", "Sample")

  meta_non_wgd <- obj@metadata %>%
    dplyr::filter(celltype == "cancer") %>%
    dplyr::mutate(batch_method = paste0(batch, "-", method)) %>%
    dplyr::filter(!is.na(cnv_clonename_500kb) & cnv_clonename_500kb != "NA") %>%
    dplyr::filter(!grepl("diploid|WGD|tetraploid", cnv_clonename_500kb, ignore.case = TRUE)) %>%
    dplyr::filter(cnv_scquantum_ploidy < 2.5) %>%
    dplyr::mutate(
      Sample= gsub("_", "-", Sample),
      cnv_clonename_500kb = gsub("_", "-", cnv_clonename_500kb),
      group = do.call(paste, c(dplyr::across(dplyr::all_of(split_variables)), sep = "_")))

  #subset scquantum_cnv to those cells and compute modal CNV per clone (`group`)
  valid_cells <- intersect(rownames(meta_non_wgd), colnames(obj@genomeMatrices$scquantum_cnv))
  sub_mat <- obj@genomeMatrices$scquantum_cnv[, valid_cells, drop = FALSE]

  cnv_summary <- sub_mat %>%
    t() %>%
    as.data.frame() %>%
    dplyr::mutate(group = meta_non_wgd[valid_cells, "group"]) %>%
    dplyr::group_by(group) %>%
    dplyr::summarize(dplyr::across(where(is.numeric), ~ get_mode(.x)), .groups = "drop") %>%
    tibble::column_to_rownames("group") %>%
    t() %>%
    as.data.frame(check.names = FALSE) %>%
    dplyr::mutate(
      chr   = sub("_.*", "", rownames(.)),
      start = as.numeric(sub("^[^_]+_([0-9]+)_.*$", "\\1", rownames(.))),
      end   = as.numeric(sub(".*_", "", rownames(.)))) %>%
    GenomicRanges::GRanges()

  #compute mean modal copy number across non-WGD tumor clones per 500kb window
  modal_mat <- as.matrix(as.data.frame(as.list(GenomicRanges::mcols(cnv_summary))))
  cnv_mean_df <- data.frame(
    cnv_window     = names(cnv_summary),
    mean_tumor_cnv = rowMeans(modal_mat, na.rm = TRUE),
    stringsAsFactors = FALSE)
  summary(cnv_mean_df$mean_tumor_cnv)

#map klones to rna and subset
  clone_meta_map <- meta_non_wgd %>%
    dplyr::group_by(cnv_clonename_500kb) %>%
    dplyr::summarize(
      Group  = Group[1],
      Sample = Sample[1],
      .groups = "drop") %>%
    dplyr::rename(clone_clean = cnv_clonename_500kb) %>%
    dplyr::bind_rows(data.frame(clone_clean = "HBCA-lumhr", Group = "HBCA", Sample = "HBCA", stringsAsFactors = FALSE))


  rna_sub <- subset(
    rna,
    subset = klone_celltype %in% c("cancer", "lumhr") &
      (gsub("_", "-", klone_clone) %in% clone_meta_map$clone_clean | klone_celltype == "lumhr"))

  rna_sub$clone_clean <- ifelse(
    rna_sub$klone_celltype == "lumhr",
    "HBCA-lumhr",
    gsub("_", "-", rna_sub$klone_clone)
  )

  # Keep clones with >= 50 cells for stable pseudobulk expression
  valid_clones <- names(which(table(rna_sub$clone_clean) >= 50))
  rna_sub <- subset(rna_sub, subset = clone_clean %in% valid_clones)

#aggregate rna counts by clone (>50 cells)
  pb_counts <- Seurat::AggregateExpression(
    rna_sub,
    assays   = "RNA",
    group.by = "clone_clean"
  )$RNA

# Align cnvs to rna
  # Filter lowly expressed genes (keep genes with CPM > 1 in at least 3 clones)
  dge <- edgeR::DGEList(counts = pb_counts)
  keep_genes <- rowSums(edgeR::cpm(dge) > 1) >= 3
  dge <- dge[keep_genes, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  log2_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1)

  # Build [genes x clones] modal CNV matrix aligned to `colnames(log2_cpm)`
  # Collapse `cnv_summary` columns (which are `group`) to `cnv_clonename_500kb` modal CNV
  group_to_clone <- meta_non_wgd %>%
    dplyr::distinct(group, cnv_clonename_500kb)

  cnv_by_group <- as.matrix(as.data.frame(as.list(GenomicRanges::mcols(cnv_summary))))
  colnames(cnv_by_group) <- gsub("\\.", "-", colnames(cnv_by_group))

  shared_groups <- intersect(colnames(cnv_by_group), group_to_clone$group)
  clone_names_vec <- group_to_clone$cnv_clonename_500kb[match(shared_groups, group_to_clone$group)]

  # Take mode per clone across batches if a clone spans multiple batches
  cnv_by_clone <- sapply(unique(clone_names_vec), function(cl) {
    cols <- shared_groups[clone_names_vec == cl]
    if (length(cols) == 1) return(cnv_by_group[, cols])
    apply(cnv_by_group[, cols, drop = FALSE], 1, get_mode)})
  rownames(cnv_by_clone) <- names(cnv_summary)


  # Add diploid (2) column for HBCA-lumhr
  cnv_by_clone <- cbind(cnv_by_clone, `HBCA-lumhr` = rep(2, nrow(cnv_by_clone)))

  # Map each gene in `gtf_markers` to its overlapping 500kb CNV window
  ov <- GenomicRanges::findOverlaps(gtf_markers, cnv_summary, ignore.strand = TRUE)
  gene_win_df <- data.frame(
    gene       = GenomicRanges::mcols(gtf_markers)$gene_name[S4Vectors::queryHits(ov)],
    cnv_window = names(cnv_summary)[S4Vectors::subjectHits(ov)],
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(gene) & gene %in% rownames(log2_cpm)) %>%
    dplyr::distinct(gene, .keep_all = TRUE)

  shared_clones <- intersect(colnames(log2_cpm), colnames(cnv_by_clone))
  expr_mat <- log2_cpm[gene_win_df$gene, shared_clones, drop = FALSE]
  gene_cnv_mat <- cnv_by_clone[gene_win_df$cnv_window, shared_clones, drop = FALSE]
  rownames(gene_cnv_mat) <- gene_win_df$gene

# run linear model to get cnv_state covariate out

  # Covariates per clone (Group with HBCA as reference + cellular detection rate / n_cells)
  cov_df <- clone_meta_map[match(shared_clones, clone_meta_map$clone_clean), ]
  cov_df$Group <- relevel(factor(cov_df$Group), ref = "HBCA")
  cov_df$n_cells <- as.numeric(scale(log10(as.numeric(table(rna_sub$clone_clean)[shared_clones]))))

# Pre-build the constant design matrix for Group + n_cells once outside the loop
X_base <- model.matrix(~ Group , data = cov_df)
tumor_mask <- shared_clones != "HBCA-lumhr"
n_clones <- ncol(expr_mat)

# Ensure dense numeric matrices for fast C++ indexing
expr_dense <- as.matrix(expr_mat)
cnv_dense  <- as.matrix(gene_cnv_mat)

rna_cnv_list <- lapply(seq_len(nrow(expr_dense)), function(i) {
  cnv_vec <- cnv_dense[i, ]
  if (length(unique(cnv_vec[!is.na(cnv_vec)])) < 2) return(NULL)

  X <- cbind(cnv_state = cnv_vec, X_base)
  y <- expr_dense[i, ]

  # Fast C++ Gaussian fit via fastglm (no formula parsing overhead)
  fit <- tryCatch(
    fastglm::fastglm(x = X, y = y, family = gaussian(), method = 2),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  est <- fit$coefficients[1]
  se  <- fit$se[1]
  if (is.na(est) || is.na(se) || se == 0) return(NULL)

  t_val <- est / se
  df_res <- n_clones - fit$rank
  p_val <- 2 * pt(abs(t_val), df = df_res, lower.tail = FALSE)

  list(
    nearest_gene_name = rownames(expr_dense)[i],
    estimate          = est,
    std.error         = se,
    statistic         = t_val,
    p.value           = p_val,
    mean_tumor_cnv    = mean(cnv_vec[tumor_mask], na.rm = TRUE)
  )
})

rna_cnv_res <- data.table::rbindlist(rna_cnv_list) %>%
  as.data.frame() %>%
  dplyr::mutate(adj_p_value = p.adjust(p.value, method = "BH"))

  message("Significant CNV-driven RNA genes (FDR < 0.05): ", sum(rna_cnv_res$adj_p_value < 0.05, na.rm = TRUE))

#plot output similar to methylation layout


# 1. Filter to significant CNV-driven RNA genes (FDR < 0.05) and classify into 4 quadrants
rna_quad_df <- rna_cnv_res %>%
  dplyr::filter(adj_p_value < 0.05 & !is.na(mean_tumor_cnv) & is.finite(estimate)) %>%
  dplyr::mutate(
    quadrant = dplyr::case_when(
      estimate > 0 & mean_tumor_cnv > 2 ~ "Gain + Upregulated",
      estimate < 0 & mean_tumor_cnv > 2 ~ "Gain + Downregulated",
      estimate < 0 & mean_tumor_cnv < 2 ~ "Loss + Downregulated",
      estimate > 0 & mean_tumor_cnv < 2 ~ "Loss + Upregulated",
      TRUE ~ "Diploid Neutral (CNV = 2)"
    ),
    log_q       = pmin(-log10(pmax(adj_p_value, 1e-300)), 20),
    clean_label = ifelse(nearest_gene_name %in% genes_of_interest, nearest_gene_name, NA_character_)
  )


plt_rna <- ggplot(rna_quad_df, aes(x = estimate, y = mean_tumor_cnv, color = quadrant)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "grey35", linewidth = 0.5) +

  geom_point(
    data = dplyr::filter(rna_quad_df, is.na(clean_label)),
    aes(size = log_q),
    alpha = 0.35,
    shape = 16
  ) +
  geom_point(
    data = dplyr::filter(rna_quad_df, !is.na(clean_label)),
    aes(size = log_q, fill = quadrant),
    alpha = 0.95,
    shape = 21,
    stroke = 0.5,
    color = "black"
  ) +
  scale_size_continuous(range = c(0.4, 2.2), name = "-Log10(Q)") +

  annotate("label", x = -x_max * 0.98, y = y_top_limit,
           label = paste0("Gain + Downregulated (n = ", format(q_cnt("Gain + Downregulated"), big.mark = ","), ")"),
           color = "#3f51b5", fill = alpha("white", 0.9), label.size = 0.25,
           fontface = "bold", size = 3.1, hjust = 0, vjust = 1) +
  annotate("label", x = x_max * 0.98, y = y_top_limit,
           label = paste0("Gain + Upregulated (n = ", format(q_cnt("Gain + Upregulated"), big.mark = ","), ")"),
           color = "#c62828", fill = alpha("white", 0.9), label.size = 0.25,
           fontface = "bold", size = 3.1, hjust = 1, vjust = 1) +
  annotate("label", x = -x_max * 0.98, y = y_bot_limit,
           label = paste0("Loss + Downregulated (n = ", format(q_cnt("Loss + Downregulated"), big.mark = ","), ")"),
           color = "#6a1b9a", fill = alpha("white", 0.9), label.size = 0.25,
           fontface = "bold", size = 3.1, hjust = 0, vjust = 0) +
  annotate("label", x = x_max * 0.98, y = y_bot_limit,
           label = paste0("Loss + Upregulated (n = ", format(q_cnt("Loss + Upregulated"), big.mark = ","), ")"),
           color = "#ef6c00", fill = alpha("white", 0.9), label.size = 0.25,
           fontface = "bold", size = 3.1, hjust = 1, vjust = 0) +

  ggrepel::geom_text_repel(
    aes(label = clean_label),
    na.rm = TRUE,
    size = 2.4,
    fontface = "bold",
    color = "grey10",
    bg.color = "white",
    bg.r = 0.10,
    box.padding = 0.22,
    point.padding = 0.15,
    force = 1.5,
    segment.size = 0.25,
    segment.color = "grey35",
    min.segment.length = 0,
    ylim = c(y_min - y_span * 0.06, y_max + y_span * 0.06),
    max.overlaps = Inf
  ) +
  scale_color_manual(
    values = c(
      "Gain + Upregulated"        = "#e05a5c",
      "Gain + Downregulated"      = "#5c6bc0",
      "Loss + Downregulated"      = "#7e57c2",
      "Loss + Upregulated"        = "#f4a261",
      "Diploid Neutral (CNV = 2)" = "grey80"
    )
  ) +
  scale_fill_manual(
    values = c(
      "Gain + Upregulated"        = "#e05a5c",
      "Gain + Downregulated"      = "#5c6bc0",
      "Loss + Downregulated"      = "#7e57c2",
      "Loss + Upregulated"        = "#f4a261",
      "Diploid Neutral (CNV = 2)" = "grey80"
    ),
    guide = "none"
  ) +
  scale_x_continuous(limits = c(-x_max, x_max)) +
  scale_y_continuous(limits = c(y_bot_limit, y_top_limit)) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  ) +
  labs(
    title    = "Copy Number State vs. RNA Expression Effect (Clone-Level Regression)",
    subtitle = "Significant CNV-expression genes (FDR < 0.05) across matched non-WGD clones (diploid baseline = 2)",
    x        = "RNA Log2FC Estimate (per +1 Copy Increase)",
    y        = "Mean Modal Copy Number (Non-WGD Tumor Clones)",
    color    = "CNV x Expression Quadrant"
  )

ggsave(plt_rna, file = paste0("cnv.rna_cnv_slope.modal_cnv.quadrant.non_wgd.pdf"), width = 12, height = 12)




##### plot klone rna and int


library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(GenomicRanges)
library(dplyr)
library(stringr)
library(zoo)

# 1. Standard chromosome order & 500kb genomic bins (chr1 -> chrX)
chr_order <- paste0("chr", c(1:22, "X"))

win_df <- data.frame(
  cnv_window = rownames(obj@genomeMatrices$scquantum_cnv),
  chr        = sub("_.*", "", rownames(obj@genomeMatrices$scquantum_cnv)),
  start      = as.numeric(stringr::str_extract(rownames(obj@genomeMatrices$scquantum_cnv), "(?<=_)[0-9]+(?=_)")),
  end        = as.numeric(sub(".*_", "", rownames(obj@genomeMatrices$scquantum_cnv))),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(chr %in% chr_order) %>%
  dplyr::mutate(chr = factor(chr, levels = chr_order)) %>%
  dplyr::arrange(chr, start)

win_gr <- GenomicRanges::GRanges(
  seqnames   = win_df$chr,
  ranges     = IRanges::IRanges(start = win_df$start, end = win_df$end),
  cnv_window = win_df$cnv_window
)

# 2. Identify shared clones present in BOTH DNA (`obj@metadata`) and RNA (`rna@meta.data`)
dna_meta <- obj@metadata %>%
  as.data.frame() %>%
  dplyr::mutate(
    cell_id     = rownames(.),
    clone_clean = ifelse(celltype == "lumhr", "HBCA-lumhr", gsub("_", "-", cnv_clonename_500kb))
  ) %>%
  dplyr::filter(
    cell_id %in% colnames(obj@genomeMatrices$scquantum_cnv),
    celltype %in% c("cancer", "lumhr"),
    !is.na(clone_clean),
    clone_clean != "NA",
    !grepl("diploid", clone_clean, ignore.case = TRUE)
  )

rna_meta <- rna@meta.data %>%
  as.data.frame() %>%
  dplyr::mutate(
    cell_id     = rownames(.),
    clone_clean = ifelse(klone_celltype == "lumhr", "HBCA-lumhr", gsub("_", "-", klone_clone))
  ) %>%
  dplyr::filter(
    klone_celltype %in% c("cancer", "lumhr"),
    !is.na(clone_clean),
    clone_clean != "NA"
  )

# Keep clones with >= 5 cells in both modalities so every row slice lines up cleanly
shared_clones <- intersect(
  names(which(table(dna_meta$clone_clean) >= 5)),
  names(which(table(rna_meta$clone_clean) >= 5))
)

dna_meta <- dna_meta %>% dplyr::filter(clone_clean %in% shared_clones)
rna_meta <- rna_meta %>% dplyr::filter(clone_clean %in% shared_clones)

# 3. Build DNA [cells x 500kb windows] integer matrix
dna_mat <- t(as.matrix(obj@genomeMatrices$scquantum_cnv[win_df$cnv_window, dna_meta$cell_id, drop = FALSE]))
# Ensure HBCA-lumhr is set to diploid (2)
dna_mat[dna_meta$clone_clean == "HBCA-lumhr", ] <- 2
dna_mat_int <- round(pmin(pmax(dna_mat, 0), 6))

# Compute clone-level hierarchical clustering order from DNA modal CNV profiles
clone_centroids <- rowsum(dna_mat_int, group = dna_meta$clone_clean) / as.vector(table(dna_meta$clone_clean)[rownames(rowsum(dna_mat_int, group = dna_meta$clone_clean))])
clone_hc    <- hclust(dist(clone_centroids), method = "ward.D2")
clone_order <- rownames(clone_centroids)[clone_hc$order]

dna_meta$clone_clean <- factor(dna_meta$clone_clean, levels = clone_order)
rna_meta$clone_clean <- factor(rna_meta$clone_clean, levels = clone_order)

# 4. Compute Smoothed RNA CNV Profile & Project onto the EXACT SAME 500kb Genomic Bins (`win_df`)
rna_sub <- subset(rna, cells = rna_meta$cell_id)
rna_sub <- Seurat::NormalizeData(rna_sub, verbose = FALSE)
norm_expr <- Seurat::GetAssayData(rna_sub, assay = "RNA", layer = "data")

gene_coords <- data.frame(
  gene  = GenomicRanges::mcols(gtf_markers)$gene_name,
  chr   = as.character(GenomicRanges::seqnames(gtf_markers)),
  start = GenomicRanges::start(gtf_markers),
  end   = GenomicRanges::end(gtf_markers),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(!is.na(gene), gene %in% rownames(norm_expr), chr %in% chr_order) %>%
  dplyr::distinct(gene, .keep_all = TRUE) %>%
  dplyr::mutate(chr = factor(chr, levels = chr_order)) %>%
  dplyr::arrange(chr, start)

expr_sub <- as.matrix(norm_expr[gene_coords$gene, rna_meta$cell_id, drop = FALSE])
keep_g   <- rowMeans(expr_sub > 0) >= 0.05
expr_sub <- expr_sub[keep_g, , drop = FALSE]
gene_coords <- gene_coords[keep_g, ]

# Subtract HBCA-lumhr diploid reference mean per gene & smooth with 101-gene moving window per chromosome
ref_cells <- rna_meta$cell_id[rna_meta$clone_clean == "HBCA-lumhr"]
ref_mean  <- rowMeans(expr_sub[, ref_cells, drop = FALSE], na.rm = TRUE)
centered_expr <- sweep(expr_sub, 1, ref_mean, FUN = "-")

smoothed_list <- lapply(levels(gene_coords$chr), function(ch) {
  idx <- which(gene_coords$chr == ch)
  mat_ch <- centered_expr[idx, , drop = FALSE]
  if (nrow(mat_ch) < 15) return(mat_ch)
  k <- min(101L, ifelse(nrow(mat_ch) %% 2 == 0, nrow(mat_ch) - 1L, nrow(mat_ch)))
  sm <- zoo::rollmean(mat_ch, k = k, fill = "extend", align = "center")
  rownames(sm) <- rownames(mat_ch)
  sm
})
smoothed_gene_mat <- do.call(rbind, smoothed_list)
smoothed_gene_mat <- sweep(smoothed_gene_mat, 2, apply(smoothed_gene_mat, 2, median, na.rm = TRUE), FUN = "-")

# Map smoothed gene values to nearest/overlapping 500kb bin (`win_gr`) so DNA & RNA columns align 1-to-1
gene_gr <- GenomicRanges::GRanges(
  seqnames = gene_coords$chr,
  ranges   = IRanges::IRanges(start = gene_coords$start, end = gene_coords$end)
)
nearest_bin <- GenomicRanges::nearest(gene_gr, win_gr, ignore.strand = TRUE)
valid_map   <- !is.na(nearest_bin)

bin_sums   <- rowsum(smoothed_gene_mat[valid_map, , drop = FALSE], group = win_df$cnv_window[nearest_bin[valid_map]])
bin_counts <- as.vector(table(win_df$cnv_window[nearest_bin[valid_map]])[rownames(bin_sums)])
bin_means  <- bin_sums / bin_counts

# Fill full [RNA cells x 500kb windows] matrix (carrying forward across gene-sparse bins per chromosome)
rna_500kb_mat <- matrix(NA_real_, nrow = nrow(win_df), ncol = ncol(bin_means), dimnames = list(win_df$cnv_window, colnames(bin_means)))
rna_500kb_mat[rownames(bin_means), ] <- bin_means

for (ch in levels(win_df$chr)) {
  ch_idx <- which(win_df$chr == ch)
  if (length(ch_idx) > 1 && any(!is.na(rna_500kb_mat[ch_idx, 1]))) {
    rna_500kb_mat[ch_idx, ] <- zoo::na.locf(rna_500kb_mat[ch_idx, , drop = FALSE], na.rm = FALSE)
    rna_500kb_mat[ch_idx, ] <- zoo::na.locf(rna_500kb_mat[ch_idx, , drop = FALSE], fromLast = TRUE, na.rm = FALSE)
  }
}
rna_500kb_mat[is.na(rna_500kb_mat)] <- 0

rna_plot_mat <- t(rna_500kb_mat[, rna_meta$cell_id, drop = FALSE])
cap_val      <- quantile(abs(rna_plot_mat), 0.99, na.rm = TRUE)
rna_plot_mat <- pmin(pmax(rna_plot_mat, -cap_val), cap_val)

# 5. Collapse BOTH DNA and RNA to Clone-Level Rows (1 row per clone, aligned 1-to-1 horizontally!)
# (If you prefer single-cell rows instead of 1-row-per-clone, see note below)
dna_clone_mat <- round(clone_centroids[clone_order, , drop = FALSE])
rna_clone_mat <- (rowsum(rna_plot_mat, group = rna_meta$clone_clean) / as.vector(table(rna_meta$clone_clean)[clone_order]))[clone_order, , drop = FALSE]

# 6. Shared Annotations & Color Palettes
clone_info <- dna_meta %>%
  dplyr::distinct(clone_clean, Group, Sample) %>%
  dplyr::arrange(match(clone_clean, clone_order))


group_col <- c("HBCA" = "#bdbdbd", "DCIS" = "#66c2a5", "Synchronous" = "#fc8d62", "IDC" = "#8da0cb")
int_col   <- c("0" = "#053061", "1" = "#4393c3", "2" = "#f7f7f7", "3" = "#fddbc7", "4" = "#f4a582", "5" = "#d6604d", "6" = "#67001f")
rna_col   <- circlize::colorRamp2(c(-cap_val, 0, cap_val), c("#2166ac", "white", "#b2182b"))


# Align clone_info to the 55 clones in clone_order
clone_info_sub <- clone_info[match(clone_order, clone_info$clone_clean), ]

left_ha <- ComplexHeatmap::rowAnnotation(
  Group     = as.character(clone_info_sub$Group),
  DNA_cells = ComplexHeatmap::anno_barplot(
    log10(as.numeric(table(factor(dna_meta$clone_clean, levels = clone_order)))),
    width = unit(12, "mm")
  ),
  RNA_cells = ComplexHeatmap::anno_barplot(
    log10(as.numeric(table(factor(rna_meta$clone_clean, levels = clone_order)))),
    width = unit(12, "mm")
  ),
  col       = list(Group = group_col)
)

# 7. Create Side-by-Side Heatmaps with Identical Row Order (`cluster_rows = FALSE` using shared `clone_order`)
ht_dna <- ComplexHeatmap::Heatmap(
  dna_clone_mat,
  name                  = "DNA Integer CNV",
  col                   = int_col,
  cluster_rows          = FALSE,
  cluster_columns       = FALSE,
  show_row_names        = TRUE,
  row_names_side        = "left",
  row_names_gp          = grid::gpar(fontsize = 7.5, fontface = "bold"),
  show_column_names     = FALSE,
  column_split          = win_df$chr,
  column_title_rot      = 90,
  column_title_gp       = grid::gpar(fontsize = 8, fontface = "bold"),
  column_gap            = unit(0.5, "mm"),
  left_annotation       = left_ha,
  border                = TRUE
)

ht_rna <- ComplexHeatmap::Heatmap(
  rna_clone_mat,
  name                  = "Smoothed RNA CNV",
  col                   = rna_col,
  cluster_rows          = FALSE,
  cluster_columns       = FALSE,
  show_row_names        = FALSE,
  show_column_names     = FALSE,
  column_split          = win_df$chr,
  column_title_rot      = 90,
  column_title_gp       = grid::gpar(fontsize = 8, fontface = "bold"),
  column_gap            = unit(0.5, "mm"),
  border                = TRUE
)

# 8. Draw Horizontally Lined Up (`ht_dna + ht_rna`) and Save
pdf(paste0(outdir, "/aligned_dna_integer_and_smoothed_rna_by_clone.pdf"), width = 26, height = 11)
ComplexHeatmap::draw(
  ht_dna + ht_rna,
  ht_gap       = unit(6, "mm"),
  column_title = "Matched Clone Copy Number (DNA Integer vs. Smoothed RNA Expression Across chr1 - chrX)",
  column_title_gp = grid::gpar(fontsize = 13, fontface = "bold")
)
dev.off()
