
Generating methyltree windows and clustering.

This will be used for final cell typing and clone calling.

Clones will be called based on cross-tab of cnvs and epimutations.

These final clones are then used for RNA clone assignment.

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
library(broom)
library(future)
library(purrr)
library(ggplot2)
library(patchwork)
options(scipen = 0)

```

Set up environment

```R
#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="04_methyltree"
wd=paste(sep="/",project_data_directory,processing_folder)
outdir=processing_folder

system(paste0("mkdir -p ",wd))
system(paste0("mkdir -p ",outdir))
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
evo=TRUE
#Make methyltree input generation function.
#generate methyltree windows following paper description
methyltree_input_generator<-function(obj=obj,
                samp="BCMDCIS41T",
                winsize=500, m0=20, m1=80, cov_filt=20,
                chr_length_in="/sbio_data/rmulqueen/projects/scalebio_dcis/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/star/chrNameLength.txt",
                num_cores=100,
                outdir=outdir,
                celltype_in=celltype_in,
                min_cov_per_window=1){
  print("Setting up metadata")
  meta_df<-obj@metadata %>% 
          dplyr::filter(Sample %in% samp) %>% 
          dplyr::filter(celltype %in% celltype_in)
  setDT(meta_df)
  meta_by_h5 <- split(meta_df$cellid, meta_df$h5_path)
  print(paste(samp,"has",nrow(meta_df),"cells."))

  print(paste("Splitting genomic windows by winsize (bp):",winsize))
  chr_length<-read.table(chr_length_in)
  colnames(chr_length)<-c("chr","end")
  chr_length$start<-1
  chr_length<-chr_length[chr_length$chr %in%  paste0("chr",c(1:22,"X")),]
  chr_length$chr<-factor(chr_length$chr,levels=paste0("chr",c(1:22,"X")))
  chr_length<-chr_length[order(chr_length$chr),]
  chr_length<-GRanges(
                  seqnames=paste0("chr",c(1:22,"X")),
                  ranges=IRanges(chr_length$start,chr_length$end),
                  seqlengths=setNames(nm=chr_length$chr,chr_length$end))

  annot<-unlist(tile(GRanges(chr_length),width=winsize))
  names(annot)<-paste(GenomicRanges::seqnames(annot),start(annot),end(annot),sep="_")
  annot_dt <- data.table(
    window_id = names(annot),
    chr       = as.character(GenomicRanges::seqnames(annot)),
    w_start   = start(annot),
    w_end     = end(annot))
  setkey(annot_dt, chr, w_start, w_end)
  print(paste("Calculating methylation per",nrow(annot_dt),"windows per cell..."))

  #read in each cell in the clone metadata
  #filtering met windows following methyltree window processing methods section
  print(paste(Sys.time(), "| Calculating methylation per window from h5 files..."))
  out_met_list <- mclapply(names(meta_by_h5), function(h5_path) {
    cells_in_file <- meta_by_h5[[h5_path]]
    file_results <- lapply(cells_in_file, function(cell_id_val) {
      if(evo){h5_path<-sub(h5_path,pattern="/data/",rep="/sbio_data/")}
      cell_dat <- h5read(h5_path, paste0("/CG/", cell_id_val))
      cell_dt <- data.table(
        chr   = as.character(cell_dat$chr), 
        start = cell_dat$pos,
        end   = cell_dat$pos + 1,
        t     = cell_dat$t,
        c     = cell_dat$c)
      overlaps <- foverlaps(cell_dt, annot_dt, 
                            by.x = c("chr", "start", "end"), 
                            by.y = c("chr", "w_start", "w_end"), 
                            nomatch = NULL)
      if (nrow(overlaps) == 0) {return(data.table(cellid = character(), window_id = character(), t = integer(), c = integer()))}   
      cell_window_counts <- overlaps[, .(
        t = sum(t, na.rm = TRUE),
        c = sum(c, na.rm = TRUE)), by = .(window_id)]
      cell_window_counts[, cellid := cell_id_val]
      cell_window_counts <- cell_window_counts[(t + c) <= 100] #most are around 1-3 cgs so filtering any really big coverage ones
      return(cell_window_counts)
    })
    return(rbindlist(file_results))
  }, mc.cores = num_cores) 

  out_met <- rbindlist(out_met_list)
  #pseudobulk list and chain the coverage and methylation filter into summary
  pseudobulk <- out_met[, .(
              total_cov = sum(t + c, na.rm = TRUE),
              pct_met = sum(c, na.rm = TRUE) / sum(t + c, na.rm = TRUE) * 100), 
              by = window_id][total_cov > cov_filt & pct_met >= m0 & pct_met <= m1]

  print(paste(nrow(pseudobulk),"windows passing coverage and methylation filters."))
  #now merge touching windows
  pseudobulk[, c("chr", "start", "end") := tstrsplit(window_id, "_", type.convert = TRUE)]
  gr <- makeGRangesFromDataFrame(pseudobulk, keep.extra.columns = TRUE)

  # Merge touching/overlapping ranges
  merged_gr <- GenomicRanges::reduce(gr, min.gapwidth = 1L)
  print(paste(length(merged_gr),"windows remaining after merging. Mean width (bp)",mean(width(merged_gr))))

  #combine out_met windows together on merged windows
  #make lookup table
  win_lookup <- unique(out_met[, .(window_id)])
  win_lookup[, c("chr", "start", "end") := tstrsplit(window_id, "_", type.convert = TRUE)]

  # overlap unique windows against merged_gr object
  win_gr <- makeGRangesFromDataFrame(win_lookup)
  hits <- findOverlaps(win_gr, merged_gr)

  # assign the merged region ID to each matching window_id
  merged_ids <- paste(GenomicRanges::seqnames(merged_gr), start(merged_gr), end(merged_gr), sep = "_")
  win_map <- data.table(
    window_id = win_lookup$window_id[queryHits(hits)],
    merged_id = merged_ids[subjectHits(hits)])

  merged_out_met <- out_met[win_map, on = "window_id", nomatch = NULL][, .(
    t = sum(t, na.rm = TRUE),
    c = sum(c, na.rm = TRUE),
    total_cov = sum(t + c, na.rm = TRUE),
    pct_met = sum(c, na.rm = TRUE) / sum(t + c, na.rm = TRUE) * 100), by = .(cellid, merged_id)]

  min_cells <- 0.10 * length(meta_df) #require windows to have 10% of cells covered
  merged_out_met_filtered <- merged_out_met[, if (.N >= min_cells) .SD, by = merged_id]
  print(paste(length(unique(merged_out_met_filtered$merged_id)),"windows remaining after cell count filter."))

  #to generate cnv filtered output
    #first regenerate consensus integer copy per clone
    #get cnv data per cell
    cnv<-obj@genomeMatrices$scquantum_cnv[,colnames(obj@genomeMatrices$scquantum_cnv) %in% meta_df$cellid]
    clones<-setNames(obj@metadata$cnv_clonename,nm=row.names(obj@metadata))    #get clone assignment in metadata
    clones<-clones[colnames(cnv)]    #filter and order clones

  #get windows where clone has 95% cells reporting diploid
  clone_consensus <- cnv %>% 
      t() %>% as.data.frame() %>% 
      mutate(clones=clones) %>% 
      group_by(clones) %>% 
      summarise(across(where(is.numeric), function(x){
          ifelse(sum(as.numeric(x)==2)>(length(x)*0.95),TRUE,FALSE)})) %>% 
      tibble::column_to_rownames(var = "clones") %>% 
      as.data.frame()

    #grab all windows with colMeans < 1 (so any clone has less that 95% diploid)

      filter_windows<-colnames(clone_consensus)[which(colMeans(clone_consensus)<1)]
      print(paste("Percent of cnv windows with all clones >95% diploid:",
          as.character((ncol(clone_consensus)-length(filter_windows))/ncol(clone_consensus)*100)))

      merged_out_met_filtered[, c("chr", "start", "end") := tstrsplit(merged_id, "_", type.convert = TRUE)]
      methyltreeoutput<-GenomicRanges::makeGRangesFromDataFrame(merged_out_met_filtered,keep.extra.columns=TRUE)

      print(paste("Final Filtered window count:",as.character(nrow(as.data.frame((methyltreeoutput))))))
      print(paste("Final Filtered window average width:",as.character(mean(width(methyltreeoutput)))))
      print(paste("Final Total genome covered:",as.character(sum(width(methyltreeoutput))/1000000),"Mbp"))

      # CNV windows to remove (handle normal/diploid samples where filter_windows is empty)
      if (length(filter_windows) > 0) {
        filter_windows_granges <- data.frame(do.call("rbind", strsplit(filter_windows, "_")))
        colnames(filter_windows_granges) <- c("chr", "start", "end")
        filter_windows_granges <- GenomicRanges::makeGRangesFromDataFrame(filter_windows_granges)
        
        overlaps <- GenomicRanges::findOverlaps(methyltreeoutput, filter_windows_granges)
        non_cnv_overlap_windows <- methyltreeoutput[!(1:length(methyltreeoutput) %in% unique(overlaps@from)), ]
      } else {
        non_cnv_overlap_windows <- methyltreeoutput
      }

      print(paste(
        "Percent of methyltree windows in diploid regions for all clones:",
        length(non_cnv_overlap_windows) / length(methyltreeoutput) * 100
      ))

      non_cnv_overlap_windows<-methyltreeoutput[!(1:length(methyltreeoutput) %in% unique(overlaps@from)),]

    print(paste("Percent of methyltree windows in diploid regions for all clones:",length(non_cnv_overlap_windows)/length(methyltreeoutput)*100))

    output_directory=file.path(wd, samp)
    dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(output_directory, "raw_data"), recursive = TRUE, showWarnings = FALSE)

    methyltree_input_file=paste(output_directory,
        paste("methyltree",samp,"methyltree_input.h5",sep="."),sep="/")
    if(file.exists(methyltree_input_file)){file.remove(methyltree_input_file)}

    #write all windows
      methyltreeoutput_out<-data.table::as.data.table(methyltreeoutput)[, .(
                      cell_id = cellid,
                      genomic_region_id = merged_id,
                      value = pct_met)]

      data.table::fwrite(
        methyltreeoutput_out, 
        file = file.path(output_directory, "raw_data",paste0(samp,".data.tsv.gz")), 
        sep = "\t", 
        compress = "gzip")


    #write cnv excluded windows
      non_cnv_overlap_windows_out<-data.table::as.data.table(non_cnv_overlap_windows)[, .(
                        cell_id = cellid,
                        genomic_region_id = merged_id,
                        value = pct_met)]
      data.table::fwrite(
        non_cnv_overlap_windows_out, 
        file = file.path(output_directory, "raw_data",paste0(samp,".cnv_excluded.data.tsv.gz")), 
        sep = "\t", 
        compress = "gzip")
    
    #write metadata
    obj@metadata$HQ="True"
    out_metadata<-obj@metadata[row.names(obj@metadata) %in% meta_df$cellid,c("pass","celltype","cg_cov","mcg_pct","cnv_clonename_500kb")]
    colnames(out_metadata)<-c("HQ","celltype","nCG","met_rate","cnv_clonename") #match names
    out_metadata$sample<-row.names(out_metadata) #sample (cell) names
    out_metadata$met_rate<-out_metadata$met_rate/100 #percentage to rate
    out_metadata$large_clone_id<-as.numeric(as.factor(as.character(out_metadata$cnv_clonename))) #factorize clones (to run on methyltree)

    sample_info <- as.data.table(out_metadata)[, .(
      sample = sample,
      HQ = ifelse(HQ == "pass", "True", "False"),
      Clone_key = as.character(cnv_clonename),
      Celltype_key = as.character(celltype)
    )]
    sample_info <- sample_info[sample %in% unique(methyltreeoutput$cell_id)]

    # Write out to sample_info.tsv.gz
    fwrite(
      sample_info,
      file = file.path(output_directory, "raw_data","sample_sheet.tsv.gz"), 
      sep = "\t",
      compress = "gzip")
}


for(i in unique(obj@metadata$Sample)[26:length(unique(obj@metadata$Sample))]){
  methyltree_input_generator(obj=obj,
                samp=i,
                winsize=500,
                chr_length_in="/sbio_data/rmulqueen/projects/scalebio_dcis/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/star/chrNameLength.txt",
                num_cores=200,
                outdir=outdir,
                m0=20,
                m1=80,
                cov_filt=20,
                celltype_in=unique(obj@metadata$celltype),
                min_cov_per_window=1)}



```

running methyltree with an optimized tree sweep to roughly match the identified cnv clone number
match cnv clones, then if there are any small clones, collapse into the larger groups
after running, replot data with complexheatmap and annotation bars in R

```bash
#running in a SIF since it uses a python version that was difficult to install on the cluster
singularity shell --bind /sbio_data/rmulqueen/projects/scalebio_dcis ~/singularity/methyltree.sif
source activate

in_dir=$(ls -d /sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1/04_methyltree/*)
for i in $in_dir; do
python /sbio_data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/methyltree_run.py \
--data-dir="$i"; done
```

```R
library(amethyst)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(ape)
library(rhdf5)
library(GenomicRanges)
set.seed(111)
library(ggplot2)
library(patchwork)
  library(dplyr)

options(future.globals.maxSize = 80000 * 1024^2)
task_cpus <- 300
project_data_directory <- "/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

# Set directory where sample folders live
processing_folder <- "04_methyltree"
wd <- file.path(project_data_directory, processing_folder)
setwd(wd)

#read object
obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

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
cyto<-GRanges(cyto)
table(cyto$stain) #set colors for these

cnv_excluded <- FALSE
save_des <- if (cnv_excluded) "methyltree_cnv_excluded" else "methyltree"

# Discover all valid sample directories
methyltree_dirs <- list.dirs(wd, full.names = TRUE, recursive = FALSE)
valid_dirs <- Filter(function(d) {
  h5_path <- file.path(d, paste0(basename(d), "_", save_des, ".h5ad"))
  file.exists(h5_path)
}, methyltree_dirs)

# Helper for dynamic discrete palettes
make_colors <- function(vals, palette = "Set2") {
  lvls <- sort(unique(na.omit(vals)))
  n <- length(lvls)
  if (n == 0) return(character(0))
  max_c <- brewer.pal.info[palette, "maxcolors"]
  pal <- colorRampPalette(brewer.pal(min(max(n, 3), max_c), palette))(n)
  setNames(pal, lvls)
}

celltype_col <- c(
  "pericyte" = "#FF6600",
  "fibroblast" = "#FF0066",
  "endothelial" = "#FFCC00",
  "unknown" = "#666666",
  "suspected_doublet" = "#666666",
  "myeloid" = "#00FFFF",
  "bcell" = "#0099FF",
  "tcell" = "#0033FF",
  "basal" = "#6600FF",
  "lumsec" = "#CC00FF",
  "lumhr" = "#FF00CC",
  "cancer" = "#00FF99"
)


arm_col=c("p"="grey","q"="darkgrey")
band_col=c("acen"="#99746F","gneg"="white","gpos100"="black","gpos25"="lightgrey","gpos50"="grey","gpos75"="darkgrey","gvar"="#446879")
percent_met_col<-colorRamp2(c(100,75,60),c("black","white","#FF00FF"))


plot_combined_methyltree_cnv <- function(data_dir, obj) {
  data_des <- basename(data_dir)
  fig_dir  <- file.path(data_dir, "methyltree_figure")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  h5ad_file <- file.path(data_dir, paste0(data_des, "_", save_des, ".h5ad"))
  pdf_out   <- file.path(fig_dir, paste0(data_des, "_", save_des, "_combined_cnv_complexheatmap.pdf"))

  # 1. Read tree-ordered metadata and similarity matrix from .h5ad
  obs_group <- h5read(h5ad_file, "obs")
  meta <- as.data.frame(lapply(obs_group, function(x) {
    if (is.list(x) && all(c("categories", "codes") %in% names(x))) {
      ifelse(x$codes < 0, NA_character_, as.character(x$categories)[x$codes + 1])
    } else {as.vector(x)}}), stringsAsFactors = FALSE)

  idx_col <- intersect(c("sample", "X_index", "_index"), colnames(meta))[1]
  rownames(meta) <- meta[[idx_col]]

  mat <- h5read(h5ad_file, "obsm/X_similarity")
  rownames(mat) <- rownames(meta)
  colnames(mat) <- rownames(meta)
  ordered_cells <- rownames(mat)

  # 2. Extract and align CNV matrix + genomic coordinates from amethyst_obj
  cnv_raw <- t(as.matrix(obj@genomeMatrices$scquantum_cnv))
  bin_parts <- do.call(rbind, strsplit(colnames(cnv_raw), "_"))
  bin_gr <- GenomicRanges::GRanges(
    seqnames = bin_parts[, 1],
    ranges   = IRanges::IRanges(as.integer(bin_parts[, 2]), as.integer(bin_parts[, 3])))

  # Keep only chr1:22 and chrX, sorted in canonical chromosome order
  chr_levels <- paste0("chr", c(1:22, "X"))
  keep_bins <- as.character(GenomicRanges::seqnames(bin_gr)) %in% chr_levels
  bin_gr <- bin_gr[keep_bins]
  cnv_raw <- cnv_raw[, keep_bins, drop = FALSE]

  ord_bins <- order(factor(as.character(GenomicRanges::seqnames(bin_gr)), levels = chr_levels), GenomicRanges::start(bin_gr))
  bin_gr <- bin_gr[ord_bins]
  cnv_raw <- cnv_raw[, ord_bins, drop = FALSE]

  # Align rows 1-to-1 with MethylTree ordered_cells
  cnv_mat <- matrix(NA_real_, nrow = length(ordered_cells), ncol = ncol(cnv_raw),
                    dimnames = list(ordered_cells, colnames(cnv_raw)))
  shared <- intersect(ordered_cells, rownames(cnv_raw))
  cnv_mat[shared, ] <- cnv_raw[shared, ]

  # 3. Map cytoband arm and stain to CNV bins for top annotation
  cyto_hits <- GenomicRanges::findOverlaps(bin_gr, cyto, select = "first")
  bin_arm <- cyto$arm[cyto_hits]
  bin_stain <- cyto$stain[cyto_hits]
  chr_factor <- factor(as.character(GenomicRanges::seqnames(bin_gr)), levels = chr_levels)

  column_ha <- HeatmapAnnotation(
    arm  = bin_arm,
    band = bin_stain,
    col  = list(arm = arm_col, band = band_col),
    simple_anno_size = unit(2.5, "mm"),
    show_annotation_name = TRUE,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold")
  )

  # 4. Left-side cell annotations (including mcg_pct from amethyst_obj@metadata)
  mcg_pct_vec <- obj@metadata[ordered_cells, "mcg_pct"]
  col_cnv <- make_colors(meta$Clone_key, "Set1")
  col_inferred <- make_colors(as.character(meta$epiclone), "Set2")

  row_ha <- rowAnnotation(
    mcg_pct   = mcg_pct_vec,
    cnv_clone = meta$Clone_key,
    epiclone  = as.character(meta$epiclone),
    celltype  = meta$Celltype_key,
    col = list(
      mcg_pct   = percent_met_col,
      cnv_clone = col_cnv,
      epiclone  = col_inferred,
      celltype  = celltype_col),
    border = TRUE,
    simple_anno_size = unit(4, "mm"),
    gap = unit(1.5, "mm"),
    annotation_name_side = "top",
    annotation_name_gp = gpar(fontsize = 9, fontface = "bold"))

  # 5. Assemble Left (MethylTree Similarity) + Right (Integer CNV) Heatmaps
  off_diag <- mat[row(mat) != col(mat)]
  vmin <- quantile(off_diag, 0.70, na.rm = TRUE)
  vmax <- quantile(off_diag, 0.99, na.rm = TRUE)
  col_sim <- colorRamp2(c(vmin, (vmin + vmax) / 2, vmax), c("white", "#fc8d59", "#7f0000"))

  if (!exists("int_col")) {
    int_col <- c("0" = "#053061", "1" = "#4393c3", "2" = "#f7f7f7",
                 "3" = "#f4a582", "4" = "#d6604d", "5" = "#b2182b", "6" = "#67001f")}

  ht_sim <- Heatmap(
    mat,
    name = "Similarity",
    col = col_sim,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    right_annotation = row_ha,
    border = TRUE,
    use_raster = TRUE,
    raster_quality = 4,
    width = unit(5, "in"))

  ht_cnv <- Heatmap(
    cnv_mat,
    name = "Copy Number",
    col = int_col,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_split = chr_factor,
    column_title_rot = 90,
    column_title_gp = gpar(fontsize = 7),
    top_annotation = column_ha,
    show_row_names = FALSE,
    show_column_names = FALSE,
    border = TRUE,
    use_raster = TRUE,
    raster_quality = 4,
    width = unit(12, "in"))
  pdf(pdf_out, width = 20, height = 5, useDingbats = FALSE)
  draw(ht_sim + ht_cnv, merge_legend = TRUE, ht_gap = unit(0.5, "in"))
  dev.off()
  message("Saved combined MethylTree + CNV PDF to: ", pdf_out)

  # Replot sim matrix by CNV order instead
  cnv_pdf <- gsub(pdf_out, pattern = "complexheatmap.pdf", rep = "complexheatmap.cnv_clone_ordered.pdf")

  ht_cnv_clones <- Heatmap(
    cnv_mat,
    name = "Copy Number",
    col = int_col,
    cluster_rows = TRUE,
    row_split = obj@metadata[rownames(cnv_mat), ]$cnv_clonename,
    cluster_columns = FALSE,
    column_split = chr_factor,
    column_title_rot = 90,
    column_title_gp = gpar(fontsize = 7),
    top_annotation = column_ha,
    show_row_names = FALSE,
    show_column_names = FALSE,
    border = TRUE,
    use_raster = TRUE,
    raster_quality = 4,
    width = unit(12, "in")
  )

  # 1. Draw once into a null graphics device so it doesn't open an Rplots.pdf window
  pdf(NULL)
  ht_cnv_drawn <- draw(ht_cnv_clones)
  dev.off()
  cnv_row_idx <- unlist(row_order(ht_cnv_drawn))

  # 2. Keep mat and meta in the EXACT same base row order as cnv_mat (NO manual pre-reordering)
  base_cells   <- rownames(cnv_mat)
  mat_aligned  <- mat[base_cells, base_cells]
  meta_aligned <- meta[base_cells, , drop = FALSE]

  row_ha_aligned <- rowAnnotation(
    mcg_pct   = obj@metadata[base_cells, "mcg_pct"],
    cnv_clone = meta_aligned$Clone_key,
    epiclone  = as.character(meta_aligned$epiclone),
    celltype  = meta_aligned$Celltype_key,
    col = list(
      mcg_pct   = percent_met_col,
      cnv_clone = col_cnv,
      epiclone  = col_inferred,
      celltype  = celltype_col
    ),
    border = TRUE,
    simple_anno_size = unit(4, "mm"),
    gap = unit(1.5, "mm"),
    annotation_name_side = "top",
    annotation_name_gp = gpar(fontsize = 9, fontface = "bold")
  )

  # 3. ComplexHeatmap applies cnv_row_idx ONCE to rows via `+`, and column_order syncs columns
  ht_sim_aligned <- Heatmap(
    mat_aligned,
    name = "Similarity",
    col = col_sim,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_order = cnv_row_idx,
    show_row_names = FALSE,
    show_column_names = FALSE,
    right_annotation = row_ha_aligned,
    border = TRUE,
    use_raster = TRUE,
    raster_quality = 4,
    width = unit(1.5, "cm")
  )

  pdf(cnv_pdf, width = 18, height = 8.5, useDingbats = FALSE)
  draw(ht_cnv_clones + ht_sim_aligned, merge_legend = TRUE, ht_gap = unit(4, "mm"))
  dev.off()


  message("Saved combined MethylTree + CNV PDF to: ", cnv_pdf)

  #print umap of epiclonal distribution
  umap_pdf_out=gsub(pdf_out,pattern="complexheatmap.pdf",rep="umap.pdf")
  umap_meta<-obj@metadata[row.names(meta),]
  epiclone<-setNames(nm=row.names(meta),meta$epiclone)
  umap_meta$epiclone<-NA
  umap_meta[row.names(meta),]$epiclone<-epiclone
  plt1<-ggplot(umap_meta,aes(coarse_cluster_UMAP_X,y=coarse_cluster_UMAP_Y,color=epiclone))+
        geom_point()+
        theme_void()+
        theme(
          legend.position = "right",
          legend.title = element_text(size = 10, face = "bold"),
          legend.text  = element_text(size = 9)) +guides(color = guide_legend(override.aes = list(size = 3)))+
          ggtitle("Epiclones")
  plt2<-ggplot(umap_meta,aes(coarse_cluster_UMAP_X,y=coarse_cluster_UMAP_Y,color=cnv_clonename))+
        geom_point()+
        theme_void()+
        theme(
          legend.position = "right",
          legend.title = element_text(size = 10, face = "bold"),
          legend.text  = element_text(size = 9)) +guides(color = guide_legend(override.aes = list(size = 3)))+
          ggtitle("CNV Clones")
  plt3<-ggplot(obj@metadata,aes(coarse_cluster_UMAP_X,y=coarse_cluster_UMAP_Y,color=celltype))+
        geom_point()+
        theme_void()+scale_color_manual(values=celltype_col)+
        theme(
          legend.position = "right",
          legend.title = element_text(size = 10, face = "bold"),
          legend.text  = element_text(size = 9)) +guides(color = guide_legend(override.aes = list(size = 3)))+
          ggtitle("celltype")
  ggsave((plt1|plt2)/(plt3|plt3),file=umap_pdf_out,heigh=20,width=20)


  # 1. Identify cancer cells vs. all other cell types
    celltype_lineage_boxplot=gsub(pdf_out,pattern="complexheatmap.pdf",rep="celllineage.boxplot.pdf")

    cancer_cells <- rownames(meta)[meta$Celltype_key == "cancer"]
    other_types  <- setdiff(unique(na.omit(meta$Celltype_key)), c("cancer", "unknown", "suspected_doublet"))

  # 2. Compute each non-cancer cell's mean similarity to all cancer cells
  # (Using cell-level averages avoids pseudoreplication when running Wilcoxon tests)
  cell_to_cancer_df <- do.call(rbind, lapply(other_types, function(ct) {
    ct_cells <- rownames(meta)[meta$Celltype_key == ct]
    sub_mat  <- mat[ct_cells, cancer_cells, drop = FALSE]
    data.frame(
      cell_id         = ct_cells,
      celltype        = ct,
      mean_sim_cancer = rowMeans(sub_mat, na.rm = TRUE),
      median_sim_cancer = apply(sub_mat, 1, median, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
  summary_tbl <- cell_to_cancer_df %>%
    group_by(celltype) %>%
    summarise(
      n_cells    = n(),
      mean_sim   = mean(mean_sim_cancer, na.rm = TRUE),
      median_sim = median(mean_sim_cancer, na.rm = TRUE),
      iqr_sim    = IQR(mean_sim_cancer, na.rm = TRUE),
      .groups    = "drop"
    ) %>%
    arrange(desc(median_sim))
  print(summary_tbl)

  # 4. Pairwise Wilcoxon test comparing the top cell type against every other cell type
  top_ct <- summary_tbl$celltype[1]
  top_vals <- cell_to_cancer_df$mean_sim_cancer[cell_to_cancer_df$celltype == top_ct]

  pval_tbl <- do.call(rbind, lapply(setdiff(summary_tbl$celltype, top_ct), function(ct) {
    other_vals <- cell_to_cancer_df$mean_sim_cancer[cell_to_cancer_df$celltype == ct]
    wt <- wilcox.test(top_vals, other_vals)
    data.frame(
      comparison = paste(top_ct, "vs", ct),
      p_value    = wt$p.value
    )
  }))
  pval_tbl$p_adj <- p.adjust(pval_tbl$p_value, method = "BH")
  print(pval_tbl)
  plt<-ggplot(cell_to_cancer_df, aes(x = reorder(celltype, mean_sim_cancer, FUN = median), y = mean_sim_cancer, fill = celltype)) +
    geom_violin(trim = FALSE, alpha = 0.6) +
    geom_boxplot(width = 0.15, outlier.size = 0.5, fill = "white") +
    scale_fill_manual(values = celltype_col) +
    coord_flip() +
    labs(
      x = "Cell Type",
      y = "Mean MethylTree Similarity to Cancer Cells",
      title = paste(basename(data_dir), "- Similarity to Cancer Cells")
    ) +
    theme_classic() +
    theme(legend.position = "none")

    ggsave(plt,file=celltype_lineage_boxplot)

}

#take together, i think we assign cells by:
#1. cluster
#2. cnv
#(excluded 3. methyltree)

lapply(valid_dirs, function(x) plot_combined_methyltree_cnv(data_dir=x,obj=obj))
