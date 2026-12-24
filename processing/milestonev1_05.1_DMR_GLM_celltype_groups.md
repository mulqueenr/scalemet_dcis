
Running differential methylation across cell types (one v all strategy)

Using a GLM betabinomial family with logit.
Tested linearity on window, did not benefit from spline fit. (So linear logit works)
Tested with betabinomial on window

Running on 1000bp windows across the genome.
Data is summarized by groups of Sample+all listed variables to be run as replicates
Adding "Group","method" and "batch", as variables, with HBCA in group as the reference.
Since "method" and "batch" are confounded (some batches only get one method) I combined them into a single variable.

Also adding cg_cov as a technical variable, 
calculating global_mcg, but not using that, since i think it is a biologically relevant source of DMRs.

Following DMR calculation:
1. Annotation of where DMRs are in genome
a. Genic annotations
b. cgislands

2. GSEA of methylation overlapping genes

3. TF motif analysis on DMRs

4. Overlap with RNA expression changes by group.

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
library(splines)
library(purrr)
library(presto)
library(skimr)
library(ggplot2)
library(patchwork)
options(scipen = 0)
library(BSgenome.Hsapiens.UCSC.hg38)

library(IRanges)
library(circlize)
library(S4Vectors)

#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="05_dmr"
wd=paste(sep="/",project_data_directory,processing_folder)
system(paste0("mkdir -p ",wd))


obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

gtf<-import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf_markers<- gtf %>% as.data.frame() %>% filter(type=="gene") %>% filter(gene_type=="protein_coding") 
gtf_markers<-gtf_markers %>% GRanges()

cgisland<-import("/data/rmulqueen/projects/scalebio_dcis/ref/cpgIslandExt.bed")

```

Running DMR analysis using 1kb windows per cell type. 
Make DMR GLM function

```R

export_group_met_bb <- function(
    obj=obj,
    outdir=wd,
    meta_df=obj@metadata,
    winsize = 5000,
    group_col = "Group",
    prefix = "all_cells",
    chr_length_in = "/data/rmulqueen/projects/scalebio_dcis/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/star/chrNameLength.txt",
    min_cov_per_window = 5,
    max_cell_window_cov = 100,
    num_cores = 100) {
 
  # build standard hg38 chromosome lengths & genome tiles
  chr_length <- read.table(chr_length_in, col.names = c("chr", "end"))
  chr_levels <- paste0("chr", c(1:22, "X"))
  chr_length <- chr_length[chr_length$chr %in% chr_levels, ]
  chr_length$chr <- factor(chr_length$chr, levels = chr_levels)
  chr_length <- chr_length[order(chr_length$chr), ]

  chr_gr <- GRanges(
    seqnames = chr_length$chr,
    ranges   = IRanges(start = 1, end = chr_length$end),
    seqlengths = setNames(chr_length$end, chr_length$chr)
  )

  annot <- unlist(tile(chr_gr, width = winsize))
  names(annot) <- paste(seqnames(annot), start(annot), end(annot), sep = "_")

  annot_dt <- data.table(
    window_id = names(annot),
    chr       = as.character(seqnames(annot)),
    w_start   = start(annot),
    w_end     = end(annot))
  setkey(annot_dt, chr, w_start, w_end)

  # prepare cell-to-group lookup and H5 file batches
  dt_meta <- as.data.table(copy(meta_df))
  dt_meta <- dt_meta[!is.na(get(group_col)) & !is.na(h5_path)]
  setnames(dt_meta, group_col, "target_group")

  cell_group_map <- dt_meta[, .(cellid, target_group)]
  setkey(cell_group_map, cellid)
  meta_by_h5 <- split(dt_meta$cellid, dt_meta$h5_path)

  # read single-cell CG counts from HDF5 files in parallel
  message(sprintf("[%s] Counting CG methylation across %d H5 files (%dbp windows)...",
                  Sys.time(), length(meta_by_h5), winsize))

  out_met_list <- mclapply(names(meta_by_h5), function(h5_path) {
    cells_in_file <- meta_by_h5[[h5_path]]
    file_results <- lapply(cells_in_file, function(cell_id_val) {
      cell_dat <- h5read(h5_path, paste0("/CG/", cell_id_val))
      cell_dt <- data.table(
        chr   = as.character(cell_dat$chr),
        start = cell_dat$pos,
        end   = cell_dat$pos + 1L,
        t     = cell_dat$t,
        c     = cell_dat$c)
      overlaps <- foverlaps(
        cell_dt, annot_dt,
        by.x = c("chr", "start", "end"),
        by.y = c("chr", "w_start", "w_end"),
        nomatch = NULL)
      if (nrow(overlaps) == 0L) return(NULL)

      cell_counts <- overlaps[, .(
        t = sum(t, na.rm = TRUE),
        c = sum(c, na.rm = TRUE)
      ), by = .(window_id)]

      cell_counts <- cell_counts[(t + c) <= max_cell_window_cov]
      if (nrow(cell_counts) == 0L) return(NULL)

      cell_counts[, cellid := cell_id_val]
      cell_counts
    })
    rbindlist(file_results)
  }, mc.cores = num_cores)
  out_met <- rbindlist(out_met_list)
  

  # aggregate counts by window and Group, then filter by min_cov_per_window
  message(sprintf("[%s] Summarizing %% methylation per %s...", Sys.time(), group_col))
  setkey(out_met, cellid)
  group_summary <- cell_group_map[out_met, nomatch = NULL][, .(
    c_sum   = sum(c, na.rm = TRUE),
    t_sum   = sum(t, na.rm = TRUE),
    tot_cov = sum(c + t, na.rm = TRUE)
  ), by = .(window_id, target_group)]

  group_summary <- group_summary[tot_cov >= min_cov_per_window]
  group_summary[, pct_met := (c_sum / tot_cov) * 100]
  group_summary[, c("chr", "w_start", "w_end") := tstrsplit(window_id, "_", fixed = TRUE)]
  group_summary[, `:=`(
    w_start = as.integer(w_start),
    w_end   = as.integer(w_end))]

  # export bigwig
  exported_files <- character()
  for (grp_val in sort(unique(group_summary$target_group))) {
    sub_dt <- group_summary[target_group == grp_val]
    if (nrow(sub_dt) == 0L) next

    gr <- GRanges(
      seqnames = sub_dt$chr,
      ranges   = IRanges(start = sub_dt$w_start, end = sub_dt$w_end),
      score    = as.numeric(sub_dt$pct_met)
    )

    seqlevels(gr) <- seqlevels(chr_gr)
    seqinfo(gr)   <- seqinfo(chr_gr)
    gr            <- sort(gr)

    safe_grp <- gsub("[^A-Za-z0-9._-]", "_", as.character(grp_val))
    out_bw <- file.path(outdir, sprintf("%s.%s.%dbp.pct_met.bw", prefix, safe_grp, winsize))
    rtracklayer::export.bw(gr, con = out_bw)
    exported_files <- c(exported_files, out_bw)
    message(sprintf("  Wrote %s (%s windows)", basename(out_bw), format(length(gr), big.mark = ",")))
  }
}


dmr_per_group<-function(obj=obj,
                winsize=1000, #data table formatted windows
                chr_length_in="/data/rmulqueen/projects/scalebio_dcis/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/star/chrNameLength.txt",
                split_variables=c("Group","batch","Age","Sample"), #requires sample listed to split data, running on pseudobulked sample
                model_variables=c("Group","Age","batch"), #variables input to glm model
                factor_variables=c("Group"="HBCA","batch"="batch1"), #ensure factor variables have appropriate ref
                numeric_variables=c("Age","cg_cov","global_mcg"), #ensure variables are numeric on input
                meta_df=meta, #filtered metadata 
                cg_cov_variable=TRUE, #add cg_cov summary to glm (autocomputed)
                global_mcg_variable=FALSE, #add global_mcg summary to glm (autocomputed)
                num_cores=100,
                outdir=outdir,
                celltype_in=celltype_in,
                min_cov_per_window=10){
  #split cnv windows into winsize steps for methylation analysis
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

  setDT(meta_df)
  meta_df[, group := do.call(paste, c(mget(split_variables), sep = "_"))]
  group_met <- meta_df[, .(global_mcg = mean(mcg_pct, na.rm = TRUE),cg_cov=sum(cg_cov,na.rm=T)), by = .(group)]
  setkey(group_met, group)
  meta_by_h5 <- split(meta_df$cellid, meta_df$h5_path)
  #if running on evo instead of sbio
  print("Calculating methylation per window for each cell, then merge by grouping...")

  #make a lookup table of the data.table style annot
  cell_group_map <- data.table(cellid = meta_df$cellid, group = meta_df$group)
  setkey(cell_group_map, cellid)

  #read in each cell in the clone metadata
  print(paste(Sys.time(), "| Calculating methylation per window from h5 files..."))
  out_met_list <- mclapply(names(meta_by_h5), function(h5_path) {
    cells_in_file <- meta_by_h5[[h5_path]]
    file_results <- lapply(cells_in_file, function(cell_id_val) {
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

  #coverage (c+t) per window per cell
  window_cov<-as.data.frame(out_met[, .(total = t + c)][, .N, by = total][order(total)])
  plt1<-ggplot(window_cov, aes(x = total, y = N)) +
    geom_col(fill="grey") +
    labs(x = "Total Coverage per Window per Cell (t + c)",y = "Number of Windows") +
    theme_minimal(base_size = 6) +
    theme(panel.grid.minor = element_blank(),plot.title = element_text(face = "bold", hjust = 0.5))
    
  #cell count with coverage per window
  cells_per_win <- as.data.frame(out_met[(t + c) > 1, .(n_cells = .N), by = window_id][, .N, by = n_cells][order(n_cells)])
  plt2 <- ggplot(cells_per_win, aes(x = n_cells, y = N)) +
    geom_col(fill="grey") +
    labs(x = "Number of Cells with >1 CG Coverage per Window\nNote cells are summarized by Sample for analysis",y = "Number of Windows") +
    theme_minimal(base_size = 6) + xlim(c(0,100)) +
    theme(panel.grid.minor = element_blank(),plot.title = element_text(face = "bold", hjust = 0.5))    
  
  print("Merging and summarizing groups...")
  group_summary_dt <- merge(out_met, cell_group_map, by = "cellid", all.x = TRUE)
  group_summary_dt <- group_summary_dt[, .(
    t = sum(t, na.rm = TRUE),
    c = sum(c, na.rm = TRUE)
  ), by = .(met_window = window_id, group)]

  group_summary_dt <- group_summary_dt[(c + t) >= min_cov_per_window]
  setkey(group_summary_dt, group)
  head(group_summary_dt)
  dt <- group_met[group_summary_dt]
  dt[, (split_variables) := tstrsplit(group, "_", fixed = TRUE)]
  filtered_dt <- dt[, if(uniqueN(Group) >= 2) .SD, by = .(met_window)]

  window_cov<-as.data.frame(filtered_dt[, .(total = t + c)][, .N, by = total][order(total)])
  plt3<-ggplot(window_cov, aes(x = total, y = N)) +
    geom_col(fill="blue") + xlim(c(0,500))+
    labs(x = "Total Coverage per Window per Sample_Group (t + c)",y = "Number of Windows") +
    theme_minimal(base_size = 6) +
    theme(panel.grid.minor = element_blank(),plot.title = element_text(face = "bold", hjust = 0.5))

  window_met<-window_met <- as.data.frame(filtered_dt[, .(Group, met = c / (t + c))][, .N, by = .(Group, met)][order(Group, met)])
  window_met$Group<-factor(window_met$Group,levels=c("HBCA","DCIS","Synchronous","IDC"))
  plt4<-ggplot(window_met, aes(x = met, y = N)) +
    geom_col(width=0.02) + facet_wrap(~Group,ncol=1)+
    labs(x = "Met Rate per Window per Sample_Group c/(t + c)",y = "Number of Windows") +
    theme_minimal(base_size = 6) +
    theme(panel.grid.minor = element_blank(),plot.title = element_text(face = "bold", hjust = 0.5))
  ggsave((plt1/plt2)|(plt3/plt4),file=paste0(outdir,"/",celltype_in,"_window_coverage.per_group.pdf"))

  print("Factorizing named factor_variable input argument...")

  #enforce factorize values for Group (so HBCA is baseline)
  for (var_name in names(factor_variables)) {
      ref_level <- factor_variables[var_name]
      if (var_name %in% names(filtered_dt)) {
        filtered_dt[, (var_name) := relevel(factor(get(var_name)), ref = ref_level)]
    }
  }

  print("Asserting named numeric_variables are numeric and scaled...")
  #enforce numeric values for numeric_variables input default: 
  for (var in numeric_variables) {
    if (var %in% names(filtered_dt)) {
      raw_numeric <- as.numeric(as.character(filtered_dt[[var]]))
      filtered_dt[, (var) := as.numeric(scale(raw_numeric))]
    }
  }

  unique_windows <- unique(filtered_dt$met_window)
  window_chunks <- split(unique_windows, cut(seq_along(unique_windows), num_cores, labels = FALSE))
  print(paste("Running GLM on",as.character(length(unique_windows)),"unique windows."))
  # Generate the regression formula string based on model_variables parameter
  #can add global_mcg as variable as well

  active_covariates <- c()
  if (cg_cov_variable & global_mcg_variable) {
    active_covariates <- c(active_covariates, "cg_cov", "global_mcg")
  } else if (cg_cov_variable) {
    active_covariates <- c(active_covariates, "cg_cov")
  } else if (global_mcg_variable) {
    active_covariates <- c(active_covariates, "global_mcg")
  }
  all_model_vars <- unique(c(active_covariates, model_variables))

  formula_str <- paste("~", paste(all_model_vars, collapse = " + "))
  print(paste("Constructing model formula...",formula_str))

  model_formula <- as.formula(formula_str)
  print("Running glmmTMB with betabinomial family and weak normal(0, 3) slope prior...")

  raw_results_list <- mclapply(names(window_chunks), function(chunk_id) {
    target_windows <- window_chunks[[chunk_id]]
    sub_chunk_dt <- filtered_dt[met_window %in% target_windows]
    
    #dispersion test on a window
    #suggests that data is not purely binomial (dispersion!=1) so using quasibinomial
    # Fit a standard GLM on a representative window with good coverage variation
    # Using quasibinomial to fit dispersion per window, instead of standard binomial

    #test_fit <- glm(cbind(c+0.5, t+0.5) ~ cg_cov + Group + batch_method, 
    #                data = sub_chunk_dt[met_window == "chr1_630999_631998"], 
    #                family = quasibinomial(link = "logit"))
    # Calculate the dispersion ratio
    #dispersion_ratio <- test_fit$deviance / test_fit$df.residual
    #print(dispersion_ratio)

    #linearity test on a window
    #suggests that logit is linear (model doesnt benefit from spline fit)
    # 1. Fit the LINEAR model (forces a straight line for cg_cov)
    #fit_linear <- glm(
    #  cbind(c + 0.5, t + 0.5) ~ cg_cov + Group + batch_method, 
    #  data = sub_chunk_dt[met_window == "chr1_630999_631998"], 
    #  family = quasibinomial(link = "logit")
    #)

    # 2. Fit the NON-LINEAR model (allows cg_cov to curve using a spline)
    #fit_spline <- glm(
    #  cbind(c + 0.5, t + 0.5) ~ ns(cg_cov, df = 3) + Group + batch_method, 
    #      data = sub_chunk_dt[met_window == "chr1_630999_631998"], 
    #  family = quasibinomial(link = "logit")
    #)

    # 3. Perform the F-test to check if the curve significantly improves the fit
    #linearity_test <- anova(fit_linear, fit_spline, test = "F")
    #print(linearity_test)

    chunk_results <- sub_chunk_dt[, {
      res <- tryCatch({
        Y <- cbind(c, t)
        X <- model.matrix(model_formula, data = .SD)
        #remove linearly dependent/zero variance columns
        qr_X <- qr(X)
      
        if (qr_X$rank < ncol(X)) {
          keep_cols <- sort(qr_X$pivot[1:qr_X$rank])
          X <- X[, keep_cols, drop = FALSE]}
        slope_terms <- setdiff(colnames(X), "(Intercept)")
        if (length(slope_terms) == 0) return(NULL)
      fixef_prior <- rbind(data.frame(prior = "normal(0, 3)", class = "fixef", coef = paste0("X", slope_terms)) )
      fit <- glmmTMB::glmmTMB(
          Y ~ X - 1,
          data = list(Y = Y, X = X),
          family = glmmTMB::betabinomial(link = "logit"),
          priors  = fixef_prior,
          control = glmmTMB::glmmTMBControl(parallel = 1))
        coef_mat <- summary(fit)$coefficients$cond
        list(
          term      = sub("^X", "", rownames(coef_mat)),
          estimate  = coef_mat[, "Estimate"],
          std.error = coef_mat[, "Std. Error"],
          statistic = coef_mat[, "z value"],
          p.value   = coef_mat[, "Pr(>|z|)"]
        )
      }, error = function(e) NULL)
    if (is.null(res)) {list(term = character(), estimate = numeric(), std.error = numeric(), statistic = numeric(), p.value = numeric())
        } else {res}}, 
        by = .(met_window)]
    return(chunk_results)
  }, mc.cores = num_cores)

  print(paste(Sys.time(), "| Merging results..."))
  lm_results <- rbindlist(raw_results_list) 
  lm_results <- lm_results[term != "(Intercept)"]
  print("Saving unfiltered output...")
  base::saveRDS(lm_results,paste0(outdir,"/",celltype_in,".glm.dmr.",as.character(winsize),".unfiltered.rds"))
  lm_results[, adj_p_value := p.adjust(p.value, method = "BH"), by = term]
  lm_results[, sig := ifelse(adj_p_value < 0.05, "sig", "notsig")]
  lm_results[, met_direction := ifelse(estimate > 0, "positive", "negative")]
  print("Saving at least nominally significant results for filtered output...")
  base::saveRDS(lm_results,paste0(outdir,"/",celltype_in,".glm.dmr.",as.character(winsize),".filtered.rds"))
  lm_results %>% filter(sig=="sig") %>% count(term,met_direction)
  return(lm_results)
}


run_celltype_dmr_wrapper<-function(obj=obj,
                                    min_cov_per_window=20,
                                    cores=100,
                                    winsize=5000, #window size for dmr tiling
                                    model_variables=c("Group","batch","cg_cov"), #go into the calculations for the GLM
                                    split_variables=c("Group","batch","cg_cov","Sample"), #to split on sample measures adds sample to split on sample names into pseudobulks
                                    factor_variables=c("Group"="HBCA","batch"="batch1"), #set factor levels for baseline
                                    numeric_variables=c("cg_cov","global_mcg"), #set numeric variables for scaling
                                    celltypes_list=list("endothelial",list("lumhr","cancer"),"tcell","myeloid","fibroblast","bcell","basal","pericyte","lumsec"), #lumhr and cancer run together
                                    wd=wd){

  #set winsize and output directory
  outdir=paste0(wd,"/","glm_results_",as.character(winsize),"bp")
  system(paste0("mkdir -p ",outdir))
  setwd(wd)

  #run dmr calculation per celltype
  for (celltype_in in celltypes_list) {
    meta<-obj@metadata %>% 
            as.data.frame() %>% 
            dplyr::mutate(Group=factor(Group,levels=c("HBCA","DCIS","Synchronous","IDC"))) %>%
            dplyr::mutate(Sample=gsub(pattern="_",repl="-",Sample)) %>%
            dplyr::mutate(batch_method=paste(sep="-",batch,method)) %>%
            dplyr::filter(celltype %in% celltype_in)

    if(length(celltype_in)>1){celltype_in=paste(celltype_in,collapse="_")}
    print(paste("Running...",celltype_in))
    meta %>% 
      select(all_of(split_variables)) %>% 
      skim()

    #if running on evo instead of sbio change mounted drive name
    #meta$h5_path<-sub(meta$h5_path,pattern="/data/",replacement="/sbio_data/")
    dmr<-dmr_per_group(obj=obj,
                    winsize=winsize,
                    split_variables=split_variables, 
                    model_variables=model_variables, 
                    factor_variables=factor_variables, 
                    numeric_variables=numeric_variables, 
                    meta_df=meta,
                    cg_cov_variable=TRUE,
                    global_mcg_variable=FALSE,
                    num_cores=cores,
                    min_cov_per_window=min_cov_per_window, #this is performed at Sample level (so merged cells)
                    outdir=outdir,
                    celltype_in=celltype_in)
    saveRDS(dmr,paste0(outdir,"/",celltype_in,".glm.dmr.",as.character(winsize),"bp.rds"))
    #convert dmr into list of granges for overlap with RNA markers
    dmr_list_split <-dmr %>%
      as.data.frame() %>% 
      mutate(genomic_coord = str_replace(met_window, "^([^_]+)_([^_]+)_(.*)$", "\\1:\\2-\\3")) %>%
      split(dmr$term)

    dmr_objects_list <- lapply(dmr_list_split, function(sub_df) {
      GRanges(
        seqnames = sub_df$genomic_coord,
        term = sub_df$term,
        estimate = sub_df$estimate,
        std.error = sub_df$std.error,
        statistic = sub_df$statistic,
        p.value = sub_df$p.value,
        adj_p_value = sub_df$adj_p_value,
        met_direction = sub_df$met_direction
      )}) %>% GRangesList()

    annotated_dmr <- lapply(names(dmr_objects_list), function(term) {
      sub_gr <- dmr_objects_list[[term]]
      nearest_idx <- distanceToNearest(sub_gr, gtf_markers, ignore.strand = TRUE)
      sub_df <- as.data.frame(sub_gr) %>%
        mutate(
          nearest_gene_name = mcols(gtf_markers)$gene_name[subjectHits(nearest_idx)],
          nearest_gene_id = mcols(gtf_markers)$gene_id[subjectHits(nearest_idx)],
          distance_to_gene = mcols(nearest_idx)$distance,
          term = term) %>%
          GRanges()
      return(sub_df)}) %>% GRangesList()
    
    names(annotated_dmr) <- names(dmr_objects_list)
    saveRDS(annotated_dmr,paste0(outdir,"/",celltype_in,".glm.dmr.",as.character(winsize),"bp.annotated.rds"))}

}

```

Write out bigwig plots of methylation for visualization in IGV

```R
bw_dir=file.path(wd, "celltype_group_bw")
dir.create(bw_dir,recursive = TRUE, showWarnings = FALSE)

for (celltype_in in celltypes_list){
  meta<-obj@metadata %>% filter(celltype %in% celltype_in)
  if(length(celltype_in)>1){celltype_in=paste(celltype_in,collapse="_")}
  print(celltype_in)
  export_group_met_bb(obj=obj,
      outdir=bw_dir,
      meta_df=meta,
      winsize = 1000,
      group_col = "Group",
      prefix = celltype_in,
      num_cores = 200)}

```


Running DMRs per celltype based on group, batch, age

Removing cg_cov since i switched to beta binomial method
Removing batch_method: dropping method to go to just batch. 
Found that method did not significantly differ, so saving the DFs.
Also added a prior incase normal starts with fully hypo or hypermethylated window for comparison sake


```R
testable_genome_bp <- 3e9 #size of diploid genome autosomes + x (handwavy)
coverage_log_list <- list()

for(winsize in c(1000,2000,2500,5000)){
  celltypes_list=list("endothelial",list("lumhr","cancer"),"tcell","myeloid","fibroblast","bcell","basal","pericyte","lumsec")
  outdir=paste0(wd,"/","glm_results_",as.character(winsize),"bp")
  min_cov_per_window=10
  run_celltype_dmr_wrapper(wd=wd,obj=obj,winsize=winsize,celltypes_list=celltypes_list,min_cov_per_window=min_cov_per_window)

  res_list <- purrr::map(celltypes_list, function(celltype_in) {
    if(length(celltype_in)>1){celltype_in=paste(celltype_in,collapse="_")}
    
    annot_path  <- paste0(outdir, "/", celltype_in, ".glm.dmr.", winsize, "bp.annotated.rds")
    filt_path <- paste0(outdir, "/", celltype_in, ".glm.dmr.", winsize, ".filtered.rds")
    cov_df <- NULL

    if (file.exists(filt_path)) {
      filt_dt <- readRDS(filt_path)
      n_tested_windows <- length(unique(filt_path$met_window))
      tested_bp <- n_tested_windows * winsize
      pct_genome_cov <- (tested_bp / testable_genome_bp) * 100
      
      message(sprintf(
        "[%dbp | %s] Tested windows: %s | Covered bp: %s (%.2f%% of testable genome)",
        winsize, celltype_in,
        format(n_tested_windows, big.mark = ","),
        format(tested_bp, big.mark = ","),
        pct_genome_cov))
      
    cov_df <- data.frame(
        winsize = winsize,
        celltype = celltype_in,
        min_cov_per_window = min_cov_per_window,
        n_tested_windows = n_tested_windows,
        tested_bp = tested_bp,
        testable_genome_bp = testable_genome_bp,
        pct_genome_coverage = round(pct_genome_cov, 4),
        stringsAsFactors = FALSE)
    }
    
    dmr_df <- NULL
    if (file.exists(annot_path)) {
      annotated_dmr <- readRDS(annot_path)
      dmr_df <- as.data.frame(annotated_dmr) %>%
        mutate(celltype = celltype_in) %>%
        filter(term %in% c("GroupDCIS", "GroupSynchronous", "GroupIDC"))
    }
    
    list(dmr = dmr_df, cov = cov_df)
  })

  dmr_summary <- dplyr::bind_rows(purrr::map(res_list, "dmr"))
  coverage_log_list[[as.character(winsize)]] <- dplyr::bind_rows(purrr::map(res_list, "cov"))

  saveRDS(dmr_summary,file=paste0(outdir, "/", "celltype_by_group.dmr.",as.character(winsize),"bp.glm.rds"))
  dmr_summary<-readRDS(file=paste0(outdir, "/", "celltype_by_group.dmr.",as.character(winsize),"bp.glm.rds"))

  bb_dir <- file.path(outdir, "bigbeds")
  dir.create(bb_dir, showWarnings = FALSE, recursive = TRUE)


  hg38_si <- seqinfo(BSgenome.Hsapiens.UCSC.hg38)[paste0("chr", c(1:22, "X"))]

  bb_groups <- dmr_summary %>%
    filter(adj_p_value < 0.05) %>%
    mutate(
      group_clean = gsub("^Group", "", term),
      dir_clean   = ifelse(met_direction == "positive", "hyper", "hypo"),
      hex_color   = ifelse(met_direction == "positive", "#d73027", "#4575b4"),
      bed_score   = pmin(1000L, as.integer(round(-log10(pmax(adj_p_value, 1e-100)) * 50)))) %>%
      group_split(celltype, group_clean)

  purrr::walk(bb_groups, function(df_sub) {
    ct_val  <- df_sub$celltype[1]
    grp_val <- df_sub$group_clean[1]
    gr <- GRanges(
      seqnames = df_sub$seqnames,
      ranges   = IRanges(start = as.integer(df_sub$start), end = as.integer(df_sub$end)),
      strand   = "*")
    mcols(gr) <- S4Vectors::DataFrame(
      name    = sprintf("%s|est=%.2f|fdr=%.2e", df_sub$dir_clean, df_sub$estimate, df_sub$adj_p_value),
      score   = df_sub$bed_score,
      thick   = ranges(gr),
      itemRgb = df_sub$hex_color)
    seqlevels(gr) <- seqlevels(hg38_si)
    seqinfo(gr)   <- hg38_si
    gr            <- sort(gr)
    out_file <- file.path(
      bb_dir,
      sprintf("%s.%s.%dbp.bb", ct_val, grp_val, winsize))
    rtracklayer::export.bb(gr, con = out_file)
  })


  plot_dat<- dmr_summary %>% filter(celltype!="lumhr_cancer") %>% filter(adj_p_value<0.05) %>% group_by(celltype, term, met_direction) %>%
    summarise(dmr_count = n(), .groups = "drop") %>%
    mutate(
      term = factor(term, levels = c("GroupDCIS", "GroupSynchronous", "GroupIDC"),labels = c("DCIS", "Synchronous", "IDC")),
      met_direction = factor(met_direction, levels = c("positive", "negative"),labels = c("Hypermethylated", "Hypomethylated")))

  plt<-ggplot(plot_dat, aes(x = term, y = dmr_count, fill = met_direction)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    facet_wrap(~ celltype) + 
    scale_fill_manual(values = c("Hypermethylated" = "#d73027", "Hypomethylated" = "#4575b4")) +
    theme_bw(base_size = 14) +
    theme(
      strip.background = element_rect(fill = "gray95"),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank(),
      legend.position = "top"
    ) + labs(
      title = "DMR Counts Across Groups by Cell Type",
      subtitle = "Relative to healthy reference baseline (HBCA)",
      x = "Group",
      y = "Number of DMRs",
      fill = "Methylation Direction")
  ggsave(plt,file=paste0(outdir,"/","dmr_celltype_summarycounts.",as.character(winsize),"bp.pdf"),height=10)
  paste0(outdir,"/","dmr_celltype_summarycounts.",as.character(winsize),"bp.pdf")
}

coverage_log_df <- dplyr::bind_rows(coverage_log_list)

saveRDS(coverage_log_list,file=paste0(wd,"/","celltype_by_group.dmr.coverage.rds"))
```

# Plot genes

```R
#list of previously associated with breast cancer genes
genes_of_interest<-c('BCAS2', 'DENND2C', 'AMPD1', 'NRAS', 'CSDE1', 'MCL1', 'SHC1', 'CKS1B', 'AKT3', 'SMYD3', 'GATA3', 'PTEN', 'FGFR2', 'CCND1', 'PAK1', 'KDM5A', 'CDKN1B', 'KRAS', 'CDK4', 'MDM2', 'ANKS1B', 'MPHOSPH8', 'BRCA2', 'RB1', 'FOXA1', 'AKT1', 'LTK', 'IGF1R', 'PLA2G10', 'WWOX', 'TP53', 'MAP2K4', 'ASIC2', 'CCL2', 'STARD3', 'ERBB2', 'GRB7', 'BRCA1', 'TUBD1', 'RPS6KB1', 'PPM1D', 'FOXK2', 'STK11', 'CCNE1', 'LRP1B', 'YWHAB', 'NCOA3', 'ZNF217', 'AURKA', 'PTK6', 'NF2', 'MST1R', 'FHIT', 'RUVBL1', 'PIK3CA', 'FGFR3', 'PDGFRA', 'COX18', 'FAT1', 'FGFR4', 'DUSP22', 'IRF4', 'EXOC2', 'HUS1B', 'NEDD9', 'PHF3', 'EGFR', 'INTS4', 'CDK6', 'MLL3','KMT2C', 'CSMD1', 'PPP2R2A', 'ZNF703', 'LSM1', 'BAG4', 'FGFR1', 'C8orf4', 'MTDH', 'MYC', 'PARP10', 'PTPRD', 'CDKN2A', 'CDKN2B')
dmr_summary<-readRDS(file="celltype_by_group.dmr.glm.rds")

plot_gene_met<-function(celltype="basal",
                        gene_input="NFATC1",
                        bp_added=5000,
                        winsize=1000,
                        dmr_in=annotated_dmr,
                        annot_win=annot_dt,
                        de=de,
                        meta_df=meta,
                        split_variables="Group",
                        num_cores=50){


  color_set <- c(
    "HBCA"        = "#C7DBD8FF", 
    "DCIS"        = "#C81B74FF", 
    "Synchronous" = "#993382FF", 
    "IDC"         = "#3D227FFF",
    "positive"    = "#FF0000", # Hypermethylated overlay
    "negative"    = "#4575b4"   # Hypomethylated overlay
  )

  #generate 1000bp tiles of methylation per gene
  annot <- gtf_markers %>% 
    as.data.frame() %>% 
    dplyr::filter(gene_name == gene_input) %>% 
    dplyr::slice(1) %>% 
    GRanges()

  annot <- trim(annot + bp_added)
  
  # Optional: snap start/end to clean multiples of winsize
  start(annot) <- floor(start(annot) / winsize) * winsize + 1L
  end(annot)   <- ceiling(end(annot) / winsize) * winsize
  annot        <- trim(annot)
  outsize      <- as.character(width(annot))

  # Create uniform bins of width = winsize
  windows_gr <- unlist(tile(annot, width = winsize))
  windows_dt <- data.table(
    chr       = as.character(GenomicRanges::seqnames(windows_gr)),
    w_start   = GenomicRanges::start(windows_gr),
    w_end     = GenomicRanges::end(windows_gr),
    window_id = paste0(GenomicRanges::seqnames(windows_gr), "_", GenomicRanges::start(windows_gr), "_", GenomicRanges::end(windows_gr))
  )
  setkey(windows_dt, chr, w_start, w_end)

  print(paste("Generated", nrow(windows_dt), "windows at", winsize, "bp spanning", outsize, "bp"))
  
  #set up metadata methylation summary
  setDT(meta_df)
    meta_df[, group := do.call(paste, c(mget(split_variables), sep = "_"))]
    group_met <- meta_df[, .(global_mcg = mean(mcg_pct, na.rm = TRUE),cg_cov=sum(cg_cov,na.rm=T),cell_count=.N), by = .(group)]
    setkey(group_met, group)

  #calculate methylation data from h5 files
    meta_by_h5 <- split(meta_df$cellid, meta_df$h5_path)

    print("Calculating methylation per window for each cell, then merge by grouping...")

    #make a lookup table of the data.table style annot
    cell_group_map <- data.table(cellid = meta_df$cellid, group = meta_df$Group)
    setkey(cell_group_map, cellid)

    print(paste(Sys.time(), "| Calculating methylation per window from h5 files for gene...",gene_input))
    out_met_list <- mclapply(names(meta_by_h5), function(h5_path) {
      cells_in_file <- meta_by_h5[[h5_path]]
      file_results <- lapply(cells_in_file, function(cell_id_val) {
        cell_dat <- h5read(h5_path, paste0("/CG/", cell_id_val))
        cell_dt <- data.table(
          chr   = as.character(cell_dat$chr), 
          start = cell_dat$pos,
          end   = cell_dat$pos + 1,
          t     = cell_dat$t,
          c     = cell_dat$c)
        overlaps <- foverlaps(cell_dt, windows_dt, 
                              by.x = c("chr", "start", "end"), 
                              by.y = c("chr", "w_start", "w_end"), 
                              nomatch = NULL)
        if (nrow(overlaps) == 0) {  
          return(data.table(window_id = character(), t = integer(), c = integer(), cellid = character()))
        }
        cell_window_counts <- overlaps[, .(
          t = sum(t, na.rm = TRUE),
          c = sum(c, na.rm = TRUE)), by = .(window_id)]
        cell_window_counts[, cellid := cell_id_val]
        return(cell_window_counts)
      })
      return(rbindlist(file_results,use.names=TRUE,fill=TRUE))
    }, mc.cores = num_cores) 
    out_met <- rbindlist(out_met_list,use.names = TRUE, fill = TRUE)

  #Summarize met data by groups
    print("Merging and summarizing groups...")

  group_summary_dt <- merge(out_met, cell_group_map, by = "cellid", all.x = TRUE)
  group_summary_dt <- group_summary_dt[, .(
      t = sum(t, na.rm = TRUE),
      c = sum(c, na.rm = TRUE)
    ), by = .(met_window = window_id, group)]

    setkey(group_summary_dt, group)
    head(group_summary_dt)
    dt <- group_met[group_summary_dt]
    dt[, (split_variables) := tstrsplit(group, "_", fixed = TRUE)]
    dt[, percent_met := (c / (c + t))*100]
    dt[, window_start := as.numeric(tstrsplit(met_window, "_")[[2]])]
    dt[, window_end := as.numeric(tstrsplit(met_window, "_")[[3]])]

    setorder(dt, met_window, window_start)
    dt[, Group := factor(Group, levels = c("HBCA", "DCIS", "Synchronous", "IDC"))]
    global_avg_met <- mean(dt$percent_met, na.rm = TRUE)

  window_xmin <- min(dt$window_start)
  window_xmax <- max(dt$window_start)
  
  #calculate RNA expression per group
    rna_sub<-subset(rna,coarse_celltype==celltype)
    rna_sub <- FetchData(rna, vars = c(gene_input, "Group","coarse_celltype"), layer = "data") %>% 
                filter(coarse_celltype==celltype) %>% 
                as.data.table() 
    setnames(rna_sub, gene_input, "expression")
    rna_sub[, expression := as.numeric(scale(expression))]
    rna_sub[, Group := factor(Group, levels = c("HBCA", "DCIS", "Synchronous", "IDC"))]
    rna_summary <- rna_sub[, .(
      mean_exp = mean(expression, na.rm = TRUE), # seurat calculates mean expression on the scaled values
      pct_expressing = (sum(expression > 0, na.rm = TRUE) / .N) * 100 # seurat counts cells strictly greater than 0 to find the fraction
    ), by = Group]
  rna_summary[, Group_Plot := factor(Group, levels = c("HBCA", "DCIS", "Synchronous", "IDC"))]

  #Annotation bars
      gene_exons <- gtf %>% 
        as.data.frame() %>% 
        filter(gene_name == gene_input & type == "exon")

      gene_line <- gtf %>% 
          as.data.frame() %>% 
          filter(gene_name == gene_input & type == "gene") %>%
          slice(1)
      gene_chr <- as.character(gene_line$seqnames[1])

      gene_strand <- gene_line$strand[1]
      if(gene_strand=="-"){
          gene_line_color="grey"
          promoter_start <- gene_line$end - 200
          promoter_end   <- gene_line$end + 2000
      } else {
        gene_line_color="black"
        promoter_start <- gene_line$start - 2000
        promoter_end   <- gene_line$start + 200
      }

      full_gene_xmin <- min(gene_line$start, promoter_start)
      full_gene_xmax <- max(gene_line$end, promoter_end)
      cgi_dt <- as.data.table(cgisland)
      colnames(cgi_dt)[1:3] <- c("chr", "start", "end") # Ensure column names match
      overlapping_cgis <- cgi_dt[chr == gene_chr & 
                              start <= window_xmax & 
                              end >= window_xmin]


      #calculate DMR overlaps per group
      dmr_dt <- as.data.table(dmr_in)
      dmr_dt[, Group := gsub("Group", "", term)]
      overlapping_dmrs <- dmr_dt[seqnames == gene_chr & 
                                  start <= window_xmax & 
                                  end >= window_xmin & 
                                  p.value < 0.05]
      overlapping_dmrs <- overlapping_dmrs[Group %in% c("HBCA", "DCIS", "Synchronous", "IDC")]                     
      overlapping_dmrs[, Group := factor(Group, levels = c("HBCA", "DCIS", "Synchronous", "IDC"))]
      overlapping_dmrs[, met_direction := factor(met_direction, levels = c("positive", "negative"))]


  plt_gene_track <- ggplot() +
                      geom_segment(data = gene_line, 
                                  aes(x = start, xend = end, y = 1, yend = 1), 
                                  color = gene_line_color, linewidth = 0.8) +
                      geom_rect(data = gene_exons, 
                                aes(xmin = start, xmax = end, ymin = 0.7, ymax = 1.3), 
                                fill = "grey30", color = NA) +
                        geom_rect(aes(xmin = promoter_start, xmax = promoter_end, ymin = 0.5, ymax = 1.5), 
                                fill = "pink", color = NA,alpha=0.5) +
                      coord_cartesian(xlim = c(window_xmin, window_xmax)) + 
                      scale_y_continuous(limits = c(0, 2)) +
                      scale_x_continuous(labels = scales::label_number(scale = 1e-6, suffix = "M", accuracy = 0.01)) +
                      theme_void() + 
                      xlab(paste("Genomic Coordinates (", tstrsplit(dt$met_window[1], "_")[[1]], ")", sep=""))+
                      theme(
                        plot.margin = margin(t = 0, r = 5, b = 5, l = 5),
                        axis.text.x = element_text(color = "black", size = 11, margin = margin(t = 5)),
                        axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 10)))
                        
  plt_cgi<-ggplot() +
            geom_rect(data = overlapping_cgis,
                      aes(xmin = start, xmax = end, ymin = 0.6, ymax = 1.4),
                      fill = "green", color = NA, linewidth = 0) +
            coord_cartesian(xlim = c(window_xmin, window_xmax)) + 
            scale_y_continuous(limits = c(0.2, 2.2)) +
            theme_void() +
            theme(plot.margin = margin(t = 2, r = 5, b = 2, l = 5))

  plt_met<-ggplot(dt, aes(xmin = window_start, xmax=window_end, ymin = 0, ymax = percent_met, fill = Group)) + #percent_met-global_avg_met
              geom_rect(alpha=0.8) + 
              facet_wrap(~Group,ncol=1) + 
              scale_fill_manual(values = c("HBCA" = "#C7DBD8FF", "DCIS"= "#C81B74FF", "Synchronous" = "#993382FF", "IDC"= "#3D227FFF")) +
              labs(title = paste(gene_input),
                x = paste("Genomic Coordinates (", tstrsplit(dt$met_window[1], "_")[[1]], ")", sep=""),
                y = "Methylation Percentage (%)") +
              theme_minimal(base_size = 14) +
              coord_cartesian(xlim = c(window_xmin, window_xmax)) + 
              theme(panel.grid.minor = element_blank(),
                    axis.title.x = element_blank(), 
                    axis.text.x = element_blank(),
                    legend.position = "none", 
                    title = element_blank()) 
  if (nrow(overlapping_dmrs) > 0) {
    built_plot <- ggplot_build(plt_met) 
    y_min_val  <- built_plot$layout$panel_params[[1]]$y.range[1]
    y_max_val  <- built_plot$layout$panel_params[[1]]$y.range[2]
    
    plt_met <- plt_met + 
      geom_rect(data = overlapping_dmrs, 
                aes(xmin = start, xmax = end, 
                    ymin = 0, ymax = 100, 
                    fill = met_direction), 
                linewidth = 0, inherit.aes = FALSE, alpha = 0.3)
  }
  
  plt_met <- plt_met + scale_fill_manual(values = color_set)

 plt_rna_dots <- ggplot(rna_summary, aes(x = gene_input, y = Group_Plot)) +
    # Size maps to pct_expressing, Color maps to mean_exp
    geom_point(aes(size = pct_expressing, color = mean_exp), alpha = 1) +
    # Match Seurat's authentic color scheme palette mapping gradient (lightgrey to blue)
    scale_color_gradient(low = "#D3D3D3", high = "#FF5F1F", 
                         name = "Average\nExpression") +
    # Seurat scales points by radius or size; range c(1, 6) matches dot.scale = 6
    scale_size_continuous(range = c(1, 6), name = "Percent\nExpressed") +
    labs(x = gene_input) +
    theme_void(base_size = 13) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.title.x = element_text(face = "bold", color = "black", size = 10, margin = margin(t = 5)),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(), # Clears background grids to mirror Seurat canvas
      legend.title = element_text(size = 9),
      legend.text  = element_text(size = 8),
      legend.box   = "vertical",
      plot.margin  = margin(t = 20, r = 2, b = 10, l = 2) 
    ) + scale_y_discrete(limits = rev(c("HBCA", "DCIS", "Synchronous", "IDC")))

    left_panel <- plt_met / plt_cgi / plt_gene_track + plot_layout(heights = c(6, 0.8, 1.4))
    right_panel <- plt_rna_dots / plot_spacer() +plot_layout(heights = c(8, 2))
    plt <- (left_panel | right_panel) + 
      plot_layout(widths = c(3.6, 0.5)) +
      plot_annotation(caption = paste(gene_input),theme = theme(plot.caption = element_text(size = 14, hjust = 0.4,margin = margin(t = 15))))

    ggsave(plt,file=paste0(outdir,"/","methylation_track.",celltype,".",gene_input,".pdf"),width=10)

}

celltype="endothelial"
group<-"IDC"

#dmr 
dmr_summary %>% 
  filter(celltype==celltype) %>% 
  filter(group_name==paste0("Group",group)) %>% 
  filter(distance_to_gene==0) %>% 
  filter(adj_p_value<0.05) %>% 
  arrange(statistic) %>% dplyr::select(nearest_gene_name) %>% unlist() %>% paste(collapse=",")

#meta
meta<-obj@metadata %>% 
        as.data.frame() %>% 
        dplyr::mutate(Group=factor(Group,levels=c("HBCA","DCIS","Synchronous","IDC"))) %>%
        dplyr::filter(celltype==celltype)

#calculate de
de<-readRDS(paste0(outdir,"/",celltype,".rna_markers.group.rds"))
rna_sub<-subset(rna,coarse_celltype==celltype)
Idents(rna_sub)<-rna_sub$Group
de <- FindMarkers(
  object = rna_sub,
  assay = "RNA",
  ident.1 = group,
  ident.2 = "HBCA"
)
#picking genes

#positive logfold means higher in group over HBCA
group_de<-de %>% 
      filter(
        p_val_adj<0.05 & 
        avg_log2FC > 0) %>%
      rename_with(~ paste0("RNA_", .), all_of(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"))) %>% 
      arrange(desc(RNA_avg_log2FC))
group_de$gene<-row.names(group_de)
group_dmr_de <-annotated_dmr[[paste0("Group",group)]] %>% 
  as.data.frame() %>%
  filter(distance_to_gene<10000) %>% 
  filter(adj_p_value<0.05) %>%
  mutate(gene=nearest_gene_name) %>% left_join(group_de,by="gene")

de_dmr_genes <-group_dmr_de %>% 
  filter(!is.na(RNA_p_val)) %>% 
  slice_min(n=50,order_by=estimate) %>% 
  dplyr::select(gene) %>% 
  unlist() %>% unname()


annotated_dmr %>% data.frame() %>% filter(term==paste0("Group",group)) %>% filter(distance_to_gene<5000)  %>% arrange(estimate)

#plot to synchronize up with the DMR windows instead of reslicing
meta$h5_path<-sub(meta$h5_path,pattern="/data/",repl="/sbio_data/")

for (x in de_dmr_genes){
plot_gene_met(
  celltype=celltype,
  gene_input=x,
  bp_added=10000,
  winsize=1000,
  dmr_in=annotated_dmr,
  annot_win=annot_dt, #match windows to DMR calculation
  de=de,
  meta_df=meta,
  split_variables="Group",
  num_cores=200)}


```

# Annotate DMRs
- Running GSEA on gene sets
- Annotating by genomic location (gene and CGI) with paired Chisq for statistical enrichment
- Annotating by tumor suppressor and oncogene overlap as well
- TF motif enrichment on DMRs

Using jaspar 2026 and monaLisa (similar to HOMER) for matched kmer and GC content motif Enrichment
https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.zip

```R
library(GenomicRanges)
library(motifmatchr)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(fgsea)
library(msigdbr)
library(stringr)
library(annotatr)
library(patchwork)
library(ComplexHeatmap)

#read in object from directory
  project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"
  processing_folder="4_dmr"
  wd=paste(sep="/",project_data_directory,processing_folder)
  outdir=paste0(wd,"/","glm_results")
  setwd(wd)
  obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

#read in dmrs
  dmr_summary<-readRDS(file="celltype_by_group.dmr.glm.rds")
  celltypes_list<-c("lumhr_cancer","tcell","endothelial","myeloid","fibroblast","bcell","basal","pericyte","lumsec")
  term_list<-c("GroupDCIS","GroupSynchronous","GroupIDC")

#read in pfms
  motif_files <- list.files("/data/rmulqueen/projects/scalebio_dcis/ref/JASPAR", pattern = "\\.jaspar$", full.names = TRUE)
  pfms<- do.call(c,lapply(motif_files, TFBSTools::readJASPARMatrix))

#genes of interest given by nick
  genes_of_interest<-c('BCAS2', 'DENND2C', 'AMPD1', 'NRAS', 'CSDE1', 'MCL1', 'SHC1', 'CKS1B', 'AKT3', 'SMYD3', 'GATA3', 'PTEN', 'FGFR2', 'CCND1', 'PAK1', 'KDM5A', 'CDKN1B', 'KRAS', 'CDK4', 'MDM2', 'ANKS1B', 'MPHOSPH8', 'BRCA2', 'RB1', 'FOXA1', 'AKT1', 'LTK', 'IGF1R', 'PLA2G10', 'WWOX', 'TP53', 'MAP2K4', 'ASIC2', 'CCL2', 'STARD3', 'ERBB2', 'GRB7', 'BRCA1', 'TUBD1', 'RPS6KB1', 'PPM1D', 'FOXK2', 'STK11', 'CCNE1', 'LRP1B', 'YWHAB', 'NCOA3', 'ZNF217', 'AURKA', 'PTK6', 'NF2', 'MST1R', 'FHIT', 'RUVBL1', 'PIK3CA', 'FGFR3', 'PDGFRA', 'COX18', 'FAT1', 'FGFR4', 'DUSP22', 'IRF4', 'EXOC2', 'HUS1B', 'NEDD9', 'PHF3', 'EGFR', 'INTS4', 'CDK6', 'MLL3','KMT2C', 'CSMD1', 'PPP2R2A', 'ZNF703', 'LSM1', 'BAG4', 'FGFR1', 'C8orf4', 'MTDH', 'MYC', 'PARP10', 'PTPRD', 'CDKN2A', 'CDKN2B')
  #prepare additional gene listss (TSG and onco)
  tsg_and_ongogene_oncokb<-read.csv("/data/rmulqueen/projects/scalebio_dcis/ref/cancerGeneList.tsv",sep="\t")
  cancer_ref <- tsg_and_ongogene_oncokb %>%
    as.data.frame() %>%
    dplyr::select(Hugo.Symbol, Gene.Type) %>%
    dplyr::distinct(Hugo.Symbol, .keep_all = TRUE) %>%
    dplyr::mutate(
      is_oncogene = ifelse(Gene.Type == "ONCOGENE", TRUE, FALSE),
      is_tsg      = ifelse(Gene.Type == "TSG", TRUE, FALSE)
    ) %>%
    dplyr::rename(nearest_gene_name = Hugo.Symbol)

oncogene<-cancer_ref %>% 
  dplyr::filter(Gene.Type=="ONCOGENE") %>% 
  dplyr::select(nearest_gene_name) %>% 
  unlist() %>% 
  unname()

tsg<-cancer_ref %>% 
  dplyr::filter(Gene.Type=="TSG") %>% 
  dplyr::select(nearest_gene_name) %>% 
  unlist() %>% 
  unname()

pathways <- list(oncogene,tsg)
names(pathways)<-c("oncogene","tsg")

#gsea of top DMR genes
gsea_enrichment_lm_results<-function(lm_results,species="human",
                          category="C3",
                          subcategory="TFT:GTRD",
                          out_setname="TFT",
                          prefix=prefix,
                          obj=obj,
                          sample_name=sample_name,
                          output_gsea_directory){

  print(paste("Calculating DMR overlap with:",out_setname))

  pathwaysDF <- msigdbr(species=species, 
                        collection=category, 
                        subcollection = subcategory)

  #limit pathways to genes in our data
  pathwaysDF <- pathwaysDF[pathwaysDF$ensembl_gene %in% unlist(lapply(strsplit(unique(obj@ref$gene_id),"[.]"),"[",1)),]
  
  pathways <- split(pathwaysDF$gene_symbol, pathwaysDF$gs_name)

  #run plotting per group order by lm estimate (pos vs negative correlation)
  #to account for multiple sites along a gene, take the top estimate
  aggregated_results <- lm_results %>%
    as.data.frame() %>%
    dplyr::filter(!is.na(nearest_gene_name) & nearest_gene_name != "") %>%
    dplyr::group_by(nearest_gene_name) %>%
    dplyr::slice_max(order_by = abs(estimate), n = 1, with_ties = FALSE) %>% 
    dplyr::ungroup()

  # 4. Generate a cleanly named, sorted numeric vector for fgsea
  ranks <- aggregated_results$estimate
  names(ranks) <- aggregated_results$nearest_gene_name
  ranks <- sort(ranks, decreasing = TRUE)
    fgseaRes <- fgsea(pathways = pathways, 
                stats    = ranks,
                minSize  = 5, scoreType="std",
                nproc = 1)
    fgseaRes$set_name <- out_setname
  saveRDS(fgseaRes,file=paste0(output_gsea_directory,"/",prefix,".GSEA_enrichment.",sample_name,".",out_setname,".rds"))
  return(fgseaRes)
}

plot_gsea<-function(gsea=gsea,
                    out_setname="hallmark",
                    output_directory,
                    prefix=prefix){

    if(out_setname!="position"){
      #cluster by features
    gsea_nes <- gsea %>% as.data.frame() %>% arrange(NES)
    gsea_nes$names<-factor(gsea_nes$names,levels=gsea_nes$names)
    gsea_nes$sig<-ifelse(gsea_nes$padj<0.05,"yes","no")

    plt<-ggplot(gsea_nes, aes(x = names, y = NES)) +
        geom_point(aes(size = -log10(padj), color = sig)) +
        scale_radius(range = c(0, 5), name = "-log10(q value)") +
        #scale_color_gradient2(low = "#b84d9c", mid = "grey", high = "#ed7716", midpoint = 0, name = "NES") +
        theme_bw() +
        theme_minimal() + theme(
          axis.text.x = element_text(size=0.5,angle = 90, hjust = 1, vjust = 1),
          panel.grid.minor = element_blank()) 
        ggsave(plt,file=paste0(output_directory,"/",prefix,".",out_setname,".NES.heatmap.pdf"),width=10,height=10,limitsize=FALSE)
        

  } else { #sort by position in genome for visualization sake
    gsea_nes <- gsea %>% as.data.frame() %>% arrange(NES)
    row.names(gsea_nes)<-gsea_nes$names

    #for plotting position in order
    row.names(gsea_nes)<-gsub(row.names(gsea_nes),pattern="chr",replacement="")

    chr_order<-c(1:22,"X")

    sorted_bands <- data.frame(names=row.names(gsea_nes)) %>%
                    mutate(
                        chr = str_extract(names, "^[0-9XY]+"),
                        arm = str_extract(names, "[pq]"),
                        sub_band = as.numeric(str_extract(names, "[0-9]+$")),
                        chr = factor(chr, levels = chr_order)) %>%
                    arrange(
                        chr,
                        desc(arm == "p"),
                        if_else(arm == "p", -sub_band, sub_band))
                  
    gsea_nes$names<-factor(row.names(gsea_nes),levels=sorted_bands$names)
    gsea_nes$chr<-unlist(lapply(strsplit(as.character(gsea_nes$names),split="p|q"),"[",1))
    gsea_nes$chr<-factor(gsea_nes$chr,levels=chr_order)
    gsea_nes$sig<-ifelse(gsea_nes$padj<0.05,"yes","no")
    # Simple dot plot of GSEA results
    plt<-ggplot(gsea_nes, aes(x = names, y = NES)) +
        geom_point(aes(size = -log10(padj), color = sig)) +
        scale_radius(range = c(0, 5), name = "-log10(q value)") +
        theme_bw() + facet_wrap(.~chr,scale="free_x",space="free_x",nrow=1)+
        theme_minimal() + theme(
          axis.text.x = element_text(size=0.5,angle = 90, hjust = 1, vjust = 1),
          panel.grid.minor = element_blank()
        ) 

    ggsave(plt,file=paste0(output_directory,"/",prefix,".",out_setname,".NES.heatmap.pdf"),width=20,height=5,limitsize=FALSE)
    
    } 
}

gsea_across_sets<-function(obj, 
                    lm_results,
                    sample_name, 
                    prefix,
                    output_gsea_directory){
  print(paste("Loading DMRS for sample:",sample_name))

  #run gsea enrichment on different sets
  print(paste("Calculating TF Binding Enrichment"))
  tft_gsea<-gsea_enrichment_lm_results(species="human",
                          category="C3",
                          subcategory="TFT:GTRD",
                          out_setname="TFT",
                          prefix=prefix,
                          sample_name=sample_name,
                          lm_results=lm_results,obj=obj,output_gsea_directory=output_gsea_directory)
    tft_gsea$names<-gsub(tft_gsea$pathway,pattern="_TARGET_GENES",repl="") #make names a bit more readable
    plot_gsea(gsea=tft_gsea,out_setname="TFT",prefix=prefix,output_directory=output_gsea_directory)

    tft_gsea %>% filter(padj<0.05) %>% dplyr::select(names) %>% unlist() %>% paste(collapse=",")

  print(paste("Calculating Position Enrichment"))
  position_gsea<-gsea_enrichment_lm_results(species="human",
              category="C1",
              subcategory=NULL,
              out_setname="position",
              prefix=prefix,
              sample_name=sample_name,
              lm_results=lm_results,obj=obj,output_gsea_directory=output_gsea_directory)
    position_gsea$names=position_gsea$pathway
    plot_gsea(gsea=position_gsea,out_setname="position",prefix=prefix,output_directory=output_gsea_directory)

  print(paste("Calculating Hallmark Enrichment"))
  hallmark_gsea<-gsea_enrichment_lm_results(species="human",
              category="H",
              subcategory=NULL,
              out_setname="hallmark",              
              prefix=prefix,
              sample_name=sample_name,
              lm_results=lm_results,obj=obj,output_gsea_directory=output_gsea_directory)
    hallmark_gsea$names=hallmark_gsea$pathway
    plot_gsea(gsea=hallmark_gsea,out_setname="hallmark",prefix=prefix,output_directory=output_gsea_directory)

  print(paste("Calculating Cancer Cell Atlas Enrichment"))
  cancercellatlas_gsea<-gsea_enrichment_lm_results(species="human",
              category="C4",
              subcategory="3CA",
              out_setname="3CA",
              prefix=prefix,
              sample_name=sample_name,
              lm_results=lm_results,obj=obj,output_gsea_directory=output_gsea_directory)
    cancercellatlas_gsea$names=cancercellatlas_gsea$pathway
    plot_gsea(gsea=cancercellatlas_gsea,out_setname="3C",prefix=prefix,output_directory=output_gsea_directory)

  print(paste("Finished sample:",sample_name))
}


annotate_dmrs <- function(dmr,prefix = "celltype_v_rest",output_folder = ".") {
  dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

  hg38_lengths <- GenomeInfoDb::seqlengths(GenomeInfoDb::Seqinfo(genome = "hg38"))
  dmr <- GenomicRanges::GRanges(dmr)
  chr_levels <- levels(GenomicRanges::seqnames(dmr))

  GenomeInfoDb::seqinfo(dmr) <- GenomeInfoDb::Seqinfo(
    seqnames   = chr_levels,
    seqlengths = hg38_lengths[chr_levels],
    isCircular = rep(FALSE, length(chr_levels)),
    genome     = "hg38"
  )

  dm_random_regions <- annotatr::randomize_regions(
    regions        = dmr,
    allow.overlaps = TRUE,
    per.chromosome = TRUE
  )

  # Helper to run hierarchical annotation, chi-square vs. random, and plots
  run_feature_block <- function(feature_priority, label, chisq_suffix) {
    message("Annotating regions respective of ", label, "....")
    annotations <- annotatr::build_annotations(genome = "hg38", annotations = feature_priority)

    # 1. Annotate observed DMRs
    annotated_gr <- annotatr::annotate_regions(regions = dmr, annotations = annotations, quiet = TRUE)
    dm_hierarchical_df <- annotated_gr %>%
      as.data.frame() %>%
      dplyr::group_by(seqnames, start, end, met_direction) %>%
      dplyr::mutate(annot.type = factor(annot.type, levels = feature_priority)) %>%
      dplyr::arrange(annot.type, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()

    dm_catsum <- annotatr::summarize_categorical(
      annotated_regions = GenomicRanges::GRanges(dm_hierarchical_df),
      by = c("annot.type", "met_direction"),
      quiet = TRUE
    ) %>% as.data.frame()

    # Sanity check for unannotated DMRs
    dmr_totals <- dmr %>%
      as.data.frame() %>%
      dplyr::group_by(met_direction) %>%
      dplyr::summarize(total = dplyr::n(), .groups = "drop")

    dmr_outside <- lapply(seq_len(nrow(dmr_totals)), function(x) {
      sum_in <- sum(dm_catsum[dm_catsum$met_direction == dmr_totals$met_direction[x], "n"])
      data.frame(
        met_direction          = dmr_totals$met_direction[x],
        dmr_outside_annotation = dmr_totals$total[x] - sum_in
      )
    }) %>% do.call("rbind", .)
    message("DMR sites falling outside ", label, " annotation:")
    print(dmr_outside)

    dm_catsum <- dm_catsum %>%
      dplyr::group_by(met_direction) %>%
      dplyr::mutate(percent = round(n / sum(n), 2)) %>%
      dplyr::ungroup() %>%
      as.data.frame()
    dm_catsum$annot.type <- factor(dm_catsum$annot.type, levels = feature_priority)

    # 2. Annotate randomized background regions FIRST so they can be used in chisq.test
    message("Annotating randomized set for ", label, " comparison...")
    dm_random_annotated <- annotatr::annotate_regions(
      regions = dm_random_regions, annotations = annotations, ignore.strand = TRUE, quiet = TRUE
    )
    dm_hierarchical_df_random <- dm_random_annotated %>%
      as.data.frame() %>%
      dplyr::group_by(seqnames, start, end) %>%
      dplyr::mutate(annot.type = factor(annot.type, levels = feature_priority)) %>%
      dplyr::arrange(annot.type, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()

    dm_catsum_rando <- annotatr::summarize_categorical(
      annotated_regions = GenomicRanges::GRanges(dm_hierarchical_df_random),
      by = c("annot.type"),
      quiet = TRUE
    ) %>% as.data.frame()
    dm_catsum_rando$percent <- round(dm_catsum_rando$n / sum(dm_catsum_rando$n), 2)
    dm_catsum_rando$annot.type <- factor(dm_catsum_rando$annot.type, levels = feature_priority)

    # 3. Build contingency matrix aligned with `random` column
    obs_wide <- dm_catsum %>%
      dplyr::select(annot.type, met_direction, n) %>%
      tidyr::pivot_wider(names_from = met_direction, values_from = n, values_fill = 0)

    rando_wide <- dm_catsum_rando %>%
      dplyr::select(annot.type, random = n)

    combined_wide <- data.frame(annot.type = factor(feature_priority, levels = feature_priority)) %>%
      dplyr::left_join(obs_wide, by = "annot.type") %>%
      dplyr::left_join(rando_wide, by = "annot.type") %>%
      dplyr::mutate(dplyr::across(-annot.type, ~ tidyr::replace_na(.x, 0)))

    contingency_matrix <- combined_wide %>%
      tibble::column_to_rownames("annot.type") %>%
      as.matrix()

    # Drop any feature row that is 0 across all columns to prevent chisq.test NaN
    contingency_matrix <- contingency_matrix[rowSums(contingency_matrix) > 0, , drop = FALSE]

    # Run pairwise chi-square tests of each DMR direction vs. random background
    dmr_dirs <- setdiff(colnames(contingency_matrix), "random")
    chi_results <- lapply(setNames(dmr_dirs, dmr_dirs), function(dir_name) {
      sub_mat <- contingency_matrix[, c(dir_name, "random"), drop = FALSE]
      res <- chisq.test(sub_mat)
      message("Chi-square test (", dir_name, " vs random) p-value: ", signif(res$p.value, 4))
      print(res$residuals)
      return(res)
    })

    saveRDS(chi_results, file = file.path(output_folder, paste0(prefix, ".", chisq_suffix, ".rds")))

    # 4. Plot stacked proportions
    plt <- ggplot(dm_catsum, aes(x = met_direction, y = n, fill = annot.type)) +
      geom_col(position = "fill") +
      theme_minimal(base_size = 16) +
      labs(x = NULL, y = "Proportion of DMRs", fill = label)

    plt2 <- ggplot(dm_catsum_rando, aes(x = "random", y = n, fill = annot.type)) +
      geom_col(position = "fill") +
      theme_minimal(base_size = 16) +
      labs(x = NULL, y = NULL, fill = label)

    ggsave(plt | plt2, file = file.path(output_folder, paste0(prefix, ".dmr.", label, ".annotation.pdf")), height = 10, width = 12)
    saveRDS(dm_catsum_rando, file = file.path(output_folder, paste0(prefix, ".dmr.", label, ".annotation.randomset.rds")))
    saveRDS(dm_catsum, file = file.path(output_folder, paste0(prefix, ".dmr.", label, ".annotation.counts.rds")))
  }

  # Run 1: Gene features
  run_feature_block(
    feature_priority = c(
      "hg38_genes_1to5kb", "hg38_genes_promoters", "hg38_genes_5UTRs",
      "hg38_genes_3UTRs", "hg38_genes_exons", "hg38_genes_introns", "hg38_genes_intergenic"
    ),
    label        = "gene_feature",
    chisq_suffix = "gene_feature.enrichment.chisq"
  )

  # Run 2: CpG islands
  run_feature_block(
    feature_priority = c(
      "hg38_cpg_islands", "hg38_cpg_shores", "hg38_cpg_shelves", "hg38_cpg_inter"
    ),
    label        = "cgisland",
    chisq_suffix = "enrichment.cgisland.chisq"
  )
}

run_motif_enrichment <- function(dmr_summary,term_in = "GroupDCIS",celltype_in = "basal", met_direction = c("hypo", "hyper", "negative", "positive"), pfms, seed = 123) {
  met_direction <- match.arg(met_direction)
  set.seed(seed)

  dmr <- dmr_summary %>%
    dplyr::filter(celltype == celltype_in, term == term_in)

  # 1. Select foreground DMRs (fixes "hypo" falling into estimate > 0!)
  if (met_direction %in% c("hypo", "negative")) {
    fg_dt <- dmr %>% dplyr::filter(estimate < 0 & adj_p_value < 0.05)
  } else {
    fg_dt <- dmr %>% dplyr::filter(estimate > 0 & adj_p_value < 0.05)
  }

  if (nrow(fg_dt) == 0) {
    message("No significant ", met_direction, " DMRs for ", term_in, " (", celltype_in, "). Skipping.")
    return(data.table::data.table())
  }

  fg_gr <- GenomicRanges::GRanges(fg_dt)
  message("Number of significant ", met_direction, " DMRs for ", term_in, " (", celltype_in, "): ", length(fg_gr))

  # 2. Select non-significant, near-zero effect tested windows as background pool
  bg_dt <- dmr %>% dplyr::filter(abs(estimate) < 0.1 & adj_p_value > 0.05)
  if (nrow(bg_dt) == 0) {
    message("No background windows passing filter for ", term_in, " (", celltype_in, "). Skipping.")
    return(data.table::data.table())
  }
  bg_gr <- GenomicRanges::GRanges(bg_dt)

  # 3. Extract sequences and calculate GC fraction per window
  message("Extracting GC content and calculating GC fractions...")
  fg_seqs <- Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38, names = fg_gr)
  bg_seqs <- Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38, names = bg_gr)

  fg_gc <- as.numeric(Biostrings::letterFrequency(fg_seqs, as.prob = TRUE, letters = "GC"))
  bg_gc <- as.numeric(Biostrings::letterFrequency(bg_seqs, as.prob = TRUE, letters = "GC"))

  # 4. Match background GC distribution in 2% bins
  breaks_vector <- seq(0, 1, by = 0.02)
  fg_bins <- cut(fg_gc, breaks = breaks_vector, include.lowest = TRUE)
  bg_bins <- cut(bg_gc, breaks = breaks_vector, include.lowest = TRUE)

  message("Executing GC-distribution matching...")
  matched_bg_indices <- unlist(lapply(levels(fg_bins), function(bin_level) {
    fg_count <- sum(fg_bins == bin_level, na.rm = TRUE)
    bg_avail <- which(bg_bins == bin_level)
    if (fg_count == 0 || length(bg_avail) == 0) return(integer())
    sample_size <- min(fg_count, length(bg_avail))
    sample(bg_avail, size = sample_size, replace = FALSE)
  }))

  bg_gr_matched <- bg_gr[matched_bg_indices]
  if (length(bg_gr_matched) == 0) {
    message("No GC-matched background windows found. Skipping.")
    return(data.table::data.table())
  }
  message("Calibrated background pool of ", length(bg_gr_matched), " GC-matched windows for ", length(fg_gr), " DMRs.")

  # 5. Scan motifs in foreground and matched background
  message("Calculating motif overlaps per window...")
  fg_matches <- motifmatchr::matchMotifs(pfms, fg_gr, genome = BSgenome.Hsapiens.UCSC.hg38, out = "matches")
  fg_matrix  <- motifmatchr::motifMatches(fg_matches)
  bg_matches <- motifmatchr::matchMotifs(pfms, bg_gr_matched, genome = BSgenome.Hsapiens.UCSC.hg38, out = "matches")
  bg_matrix  <- motifmatchr::motifMatches(bg_matches)

  # Precompute column sums once (much faster than indexing inside lapply)
  fg_counts <- Matrix::colSums(fg_matrix)
  bg_counts <- Matrix::colSums(bg_matrix)
  n_fg <- nrow(fg_matrix)
  n_bg <- nrow(bg_matrix)

  motif_names <- colnames(fg_matrix)
  jaspar_id_map <- TFBSTools::ID(pfms)
  names(jaspar_id_map) <- names(pfms)

  message("Computing Fisher's Exact tests...")
  enrichment_results <- lapply(motif_names, function(m_id) {
    fg_yes <- fg_counts[[m_id]]
    fg_no  <- n_fg - fg_yes
    bg_yes <- bg_counts[[m_id]]
    bg_no  <- n_bg - bg_yes

    contingency_table <- matrix(c(fg_yes, fg_no, bg_yes, bg_no), nrow = 2, byrow = TRUE)
    fisher_test <- fisher.test(contingency_table, alternative = "greater")

    readable_name <- jaspar_id_map[m_id]
    if (is.na(readable_name) || length(readable_name) == 0) readable_name <- m_id

    data.table::data.table(
      motif_id        = readable_name,
      motif_name      = m_id,
      p_value         = fisher_test$p.value,
      odds_ratio      = as.numeric(fisher_test$estimate),
      pct_in_dmrs     = (fg_yes / n_fg) * 100,
      pct_in_bg       = (bg_yes / n_bg) * 100,
      dmr_match_count = fg_yes
    )
  })

  enrich_dt <- data.table::rbindlist(enrichment_results)
  enrich_dt[, fdr := p.adjust(p_value, method = "BH")]
  data.table::setorder(enrich_dt, fdr)
  enrich_dt[, `:=`(
    met_direction = met_direction,
    term          = term_in,
    celltype      = celltype_in
  )]

  print(enrich_dt[fdr < 0.05 & odds_ratio > 1.5])
  return(enrich_dt)
}

for(celltype_in in celltypes_list){
  dir.create(paste0(outdir,"/",celltype_in))
  volcano_dir=paste0(outdir,"/",celltype_in,"/","dmr_volcano")
  gsea_dir=paste0(outdir,"/",celltype_in,"/","dmr_gsea")
  annot_dir=paste0(outdir,"/",celltype_in,"/","dmr_genomicannotation")
  motif_dir=paste0(outdir,"/",celltype_in,"/","dmr_tfmotif")

  dir.create(volcano_dir)
  dir.create(gsea_dir)
  dir.create(annot_dir)
  dir.create(motif_dir)

  for(term_in in term_list){
    dmr<-dmr_summary %>% filter(term==term_in & celltype==celltype_in) %>% filter(abs(std.error)<10 & !is.na(std.error))

    top_labels=dmr %>% as.data.frame() %>%
              dplyr::filter(distance_to_gene<5000) %>% 
              dplyr::group_by(nearest_gene_name) %>% 
              dplyr::slice_max(abs(estimate),n=1) %>%
              dplyr::filter(nearest_gene_name %in% genes_of_interest) %>%
              ungroup() %>%
              dplyr::rename(label='nearest_gene_name')
    
    dmr$label <- NA
    dmr$label <- unlist(lapply(1:nrow(dmr),function(x) 
                        ifelse(dmr[x,]$nearest_gene_name %in% top_labels$label & dmr[x,]$adj_p_value<0.05 & abs(dmr[x,]$estimate)>1,
                          dmr[x,]$nearest_gene_name,
                          NA)))

    n_neg<-dmr %>% as.data.frame() %>%
            dplyr::filter(met_direction=="negative") %>% 
            dplyr::filter(adj_p_value<0.05) %>% 
            nrow()

    n_pos<-dmr %>% as.data.frame() %>%
            as.data.frame() %>% 
            dplyr::filter(met_direction=="positive") %>% 
            dplyr::filter(adj_p_value<0.05) %>% 
            nrow()
    text_y_position <- 19
    dmr[dmr$adj_p_value>0.05,]$met_direction<-"nonsig"

    plt <-ggplot(dmr,aes(x = estimate, y = -log10(adj_p_value), color = met_direction,label=label)) +
        geom_point(alpha = 0.6, size = 1,shape = 16) +
        annotate("text", x = -50, y = text_y_position, 
                label = paste0("Hypomethylation\n(n = ", n_neg, ")"), 
                color = "#acadd7", fontface = "bold", size = 3.5, hjust = 0) +
        annotate("text", x = 50, y = text_y_position, 
                label = paste0("Hypermethylation\n(n = ", n_pos, ")"), 
                color = "#f7a8a9", fontface = "bold", size = 3.5, hjust = 1) +
        geom_label_repel(max.overlaps=Inf,size=2,color="black",box.padding = unit(0.5, "lines"),point.padding = unit(0.3, "lines"))+
        scale_color_manual(values = c("positive" = "#f7a8a9", "negative" = "#acadd7","nonsig"="#999999")) +
        theme_bw() + 
        xlim(c(-50,50)) + 
        ylim(c(0, 50)) +
        labs(
          title = paste0("DNA Methylation changes in response to ",term_in," changes"),
          x = paste0("Log-Odds Estimate compared to HBCA baseline"),
          y = "-Log10 (Q Value)",
          color = "Direction")
    ggsave(plt,file=paste0(volcano_dir,"/","dmr.volcano.",celltype_in,".",term_in,".pdf"),width = 8, height = 7)
    print(paste("Plotted...",paste0(volcano_dir,"/","dmr.volcano.",celltype_in,".",term_in,".pdf")))

    #run gsea on TSG and oncogene enrichment by estimate values
    met_genes<-dmr %>% as.data.frame() %>%
            as.data.frame() %>%
            dplyr::filter(adj_p_value<0.05) %>% 
            dplyr::filter(distance_to_gene<2000) 

    #get top value per gene (if multiple dmr overlap)
    lm_results<-met_genes
    aggregated_results <- lm_results %>%
      as.data.frame() %>%
      dplyr::filter(!is.na(nearest_gene_name) & nearest_gene_name != "") %>%
      dplyr::group_by(nearest_gene_name) %>%
      dplyr::slice_max(order_by = abs(estimate), n = 1, with_ties = FALSE) %>% 
      dplyr::ungroup()

    ranks <- aggregated_results$estimate
    names(ranks) <- aggregated_results$nearest_gene_name
    ranks <- sort(ranks, decreasing = TRUE)

    fgseaRes <- fgsea(pathways = pathways, 
                  stats    = ranks,
                  minSize  = 5, scoreType="std",
                  nproc = 1)

    pdf(file=paste0(gsea_dir,"/","oncogene_tsg_fgsea.",celltype_in,".",term_in,".dmr.pdf"))
    print(plotGseaTable(pathways, ranks, fgseaRes, gseaParam=0.5))
    dev.off()
    print(paste("Ran oncogene and TSG enrichment...",paste0(gsea_dir,"/","oncogene_tsg_fgsea.",celltype_in,".",term_in,".dmr.pdf")))
    
    print("Now running additional GSEA...")
    met_genes<-dmr %>% 
            dplyr::filter(adj_p_value<0.05) %>% 
            dplyr::filter(distance_to_gene<2000) 

    gsea_across_sets(obj, 
                        lm_results=met_genes,
                        sample_name=paste0(celltype_in,"_",term_in), 
                        prefix=paste0(celltype_in,"_",term_in),
                        output_gsea_directory=gsea_dir)

    #now calculate cg island and gene annotation enrichment
    met_genes<-dmr %>% dplyr::filter(adj_p_value<0.05) #no gene enrichment here, function splits hyper and hypo met
    annotate_dmrs(dmr=met_genes,
                    prefix=paste0(celltype_in,"_",term_in),
                    output_folder=annot_dir)

    #now calculate TF motif enrichment
    dmr <- dmr_summary %>% dplyr::filter(term==term_in & celltype==celltype_in) %>% dplyr::filter(adj_p_value<0.05)

    hypo_tf<-run_motif_enrichment(dmr_summary=dmr_summary,
                                          term=term_in,
                                          celltype=celltype_in,
                                          met_direction="negative",
                                          pfms=pfms)
    hyper_tf<-run_motif_enrichment(dmr_summary=dmr_summary,
                                          term=term_in,
                                          celltype=celltype_in,
                                          met_direction="positive",
                                          pfms=pfms)
    tf_enrichment<-rbind(hypo_tf,hyper_tf)
    saveRDS(tf_motif_enrichment,file=paste0(motif_dir,"/","tf_motif_enrichment.",celltype_in,".",term_in,".rds"))
  }
}

#now plot a heatmap of tf motif enrichment for each celltype/term/met_direction
tf_motif_enrichment<-readRDS(file="celltype_group_TFmotifs.rds")
tf_motif_enrichment<-do.call("rbind",unlist(tf_motif_enrichment, recursive = FALSE, use.names = FALSE))

#grab top n TF motifs per celltype/group

celltypes_list<-c("tcell","endothelial","myeloid","fibroblast","bcell","basal","pericyte","lumsec")
met_direction<-c("hypo","hyper")
group_order <- c( "GroupDCIS", "GroupSynchronous","GroupIDC")

tf_heatmap<-function(tf_motif_enrichment_in=tf_motif_enrichment,
                      celltype_in="basal",
                      met_direction_in="hypo",
                      logo_dir="/data/rmulqueen/projects/scalebio_dcis/ref/JASPAR/seq_logos/svg") {
  top_motifs <- tf_motif_enrichment_in %>% 
                filter(celltype == celltype_in) %>% 
                filter(met_direction == met_direction_in) %>% 
                group_by(term) %>% 
                arrange(fdr, desc(odds_ratio), .by_group = TRUE) %>% 
                slice_head(n = 10) %>% 
                ungroup() %>% 
                select(motif_id) %>% 
                unlist() %>% 
                unique()

  tf_motif_top <- tf_motif_enrichment_in %>% 
                      filter(motif_id %in% top_motifs) %>%
                      select(motif_id, motif_name,term, odds_ratio, fdr) %>%
                      unique()

  motif_name_map<-setNames(nm=tf_motif_top$motif_name,tf_motif_top$motif_id)
  odds_mat <- tf_motif_top %>%
    tidyr::pivot_wider(id_cols = motif_name, names_from = term, values_from = odds_ratio, values_fn = max) %>%
    as.data.frame() %>% tibble::column_to_rownames("motif_name") %>% as.matrix()

  p_mat <- tf_motif_top %>%
    tidyr::pivot_wider(id_cols = motif_name, names_from = term, values_from = fdr, values_fn = min) %>%
    as.data.frame() %>% tibble::column_to_rownames("motif_name") %>% as.matrix()

  p_mat <- p_mat[rownames(odds_mat), colnames(odds_mat)]
  
  #plot row motifs here, not yet implemented trouble installing rsvg
  #row_motifs <- unname(motif_name_map[rownames(odds_mat)])
  # Check if files exist; use a blank/placeholder image for any missing logos

  #processed_logos <- lapply(row_motifs, function(m_name) {
  #  image_path <- file.path(logo_dir, paste0(m_name, ".svg"))
  #    img <- magick::image_read_svg(image_path)
  #    img <- magick::image_trim(img)
  #    return(as.raster(img))
  #})

  #row_logos <- rowAnnotation(
  #  Logo = anno_image(
  #    image_paths, 
  #    border = FALSE,
  #    gp = gpar(fill = "transparent"),
  #    width = unit(1.5, "cm")
  #  ),
  #  show_annotation_name = FALSE
  #)

  #replace Inf with max values
  max_finite <- max(odds_mat[is.finite(odds_mat)], na.rm = TRUE)
  odds_mat[is.infinite(odds_mat) & odds_mat > 0] <- max_finite
  odds_mat[is.na(odds_mat)] <- 1

  # Transform p-values to -log10(p-value) for scaling size
  log_p_mat <- -log10(p_mat)
  log_p_mat[is.na(log_p_mat) | is.infinite(log_p_mat)] <- 0  # Missing or non-sig becomes 0 size

  col_fun <- circlize::colorRamp2(c(0, 1, 3), c("blue", "white", "red"))
  max_log_p <- max(log_p_mat, na.rm = TRUE)
  if(max_log_p == 0) max_log_p <- 1 # Prevent division by zero if nothing is significant

  # 3. Create the Plot
  plt<-Heatmap(
    odds_mat,
    name = "Odds Ratio",
    col = col_fun,
    column_order = group_order,
    rect_gp = gpar(type = "none"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      val_odds <- odds_mat[i, j]
      val_p    <- log_p_mat[i, j]
      if (val_p > 0) {
        grid.circle(
          x = x, y = y, 
          r = (val_p / max_log_p) * min(unit(width, "npc"), unit(height, "npc")) * 0.45,
          gp = gpar(fill = col_fun(val_odds), col = "grey70", lwd = 0.5))}},
    show_row_dend = TRUE,
    show_column_dend = TRUE,
    row_names_gp = gpar( fontsize = 5),
    column_names_gp = gpar(fontsize = 9),
    column_title = paste(celltype_in,met_direction_in),
    heatmap_legend_param = list(direction = "horizontal"))

    lgd_size = Legend(
        labels = c("p > 0.1", "p = 0.01", "p < 1e-5"),
        title = "-log10(FDR)",
        type = "points", direction = "horizontal", 
        pch = 16,
        size = unit(c(1, 3, 5) / max_log_p * 0.45 * 10, "mm"), # Scales dots relative to your code layout
        legend_gp = gpar(col = "grey50")
    )

    print(paste("Plotting TF heatmap for",celltype_in, met_direction_in))
    pdf(paste0("tf_motif.",celltype_in,".",met_direction_in,".pdf"),height=5,width=3)
    draw(plt, annotation_legend_list = list(lgd_size), heatmap_legend_side = "bottom",annotation_legend_side = "bottom", merge_legends = TRUE )
    dev.off()
}

for(celltype_input in celltypes_list) { 
  for(met_direction_input in met_direction){
    tf_heatmap(tf_motif_enrichment_in=tf_motif_enrichment,
              celltype_in=celltype_input,
              met_direction_in=met_direction_input)
  }
}



#clean this up to plot into separate folders in dmr calculation output
```


#check folder outputs, run RNA DE by DCIS paper cell subtypes
#plot overlapping DMR and DE genes per cell type

