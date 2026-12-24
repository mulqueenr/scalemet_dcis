```R
library(GenomicRanges)
library(amethyst)
library(rtracklayer)
library(rhdf5)
library(parallel)
library(ComplexHeatmap)
library(circlize)
library(tidyr)
library(GenomeInfoDb)
library(rhdf5)
library(data.table)
library(stringr)
library(dplyr)
library(future.apply)
library(progressr)
library(broom)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(stringr)
library(GenomeInfoDb)
library(msigdbr)
library(rtracklayer)
library(annotatr)
library(fgsea)
library(dplyr)
library(tidyr)
#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="05_dmr"
wd=paste(sep="/",project_data_directory,processing_folder)
outdir=paste0(wd,"/","glm_cnv_results_filteredoutWGD")

system(paste0("mkdir -p ",wd))
system(paste0("mkdir -p ",outdir))
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
#rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

#read GTF for RNA annotation
gtf<-import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf_markers<-gtf %>% as.data.frame() %>%  filter(type=="gene") %>% filter(gene_type=="protein_coding") %>% GRanges()

winsize=5000 #size of windows
split_variables=c("Group","batch_method","Age","Sample") #requires sample listed to split data, running on pseudobulked sample
model_variables=c("Group","Age","batch_method") #variables input to glm model
factor_variables=c("Group"="HBCA","batch_method"="batch1-scalebio") #ensure factor variables have appropriate ref
numeric_variables=c("Age","cg_cov","global_mcg") #ensure variables are numeric on input
num_cores=100
min_cov_per_window=20
if (!exists("cg_cov_variable")) cg_cov_variable <- TRUE
if (!exists("global_mcg_variable")) global_mcg_variable <- TRUE

obj@metadata %>%
        dplyr::filter(celltype=="cancer") %>% 
        dplyr::mutate(batch_method=paste0(batch,"-",method)) %>% 
        dplyr::filter(cnv_clonename_500kb!="NA") %>% 
        dplyr::group_by(cnv_clonename_500kb) %>% 
        summarize(ploidy=mean(cnv_scquantum_ploidy)) %>% 
        dplyr::arrange(dplyr::desc(ploidy))

#remove wgd cells
meta<-obj@metadata %>% 
        dplyr::filter(celltype=="cancer") %>% 
        dplyr::mutate(batch_method=paste0(batch,"-",method)) %>% 
        dplyr::filter(cnv_clonename_500kb!="NA") %>% 
        dplyr::filter(cnv_scquantum_ploidy<2.5) %>% 
        dplyr::filter(!is.na(cnv_clonename_500kb)) %>% 
        dplyr::filter(!grepl(cnv_clonename_500kb,pattern="diploid")) %>%
        dplyr::mutate(Sample=gsub(pattern="_",repl="-",Sample)) %>%
        dplyr::mutate(cnv_clonename_500kb=gsub(pattern="_",repl="-",cnv_clonename_500kb)) %>%
        dplyr::mutate(group = do.call(paste, c(across(all_of(split_variables)), sep = "_")))

#add a HBCA lumhr in as well for comparison
meta_lumhr<-obj@metadata %>%
        dplyr::filter(celltype=="lumhr") %>% 
        dplyr::mutate(batch_method=paste0(batch,"-",method)) %>% 
        dplyr::filter(Group=="HBCA") %>% 
        dplyr::mutate(Sample=gsub(pattern="_",repl="-",Sample)) %>%
        dplyr::mutate(cnv_clonename_500kb="HBCA-lumhr") %>%
        dplyr::mutate(group = do.call(paste, c(across(all_of(split_variables)), sep = "_")))

meta_df<-rbind(meta,meta_lumhr)
meta_df$h5_path<-sub(meta_df$h5_path,pattern="/data/",repl="/sbio_data/")

#and set all cnv events to 2 for hbca cells
current_mat <- obj@genomeMatrices$scquantum_cnv
hbca_missing <- row.names(meta_lumhr)[!(row.names(meta_lumhr) %in% colnames(current_mat))]
if (length(hbca_missing) > 0) {
  hbca_mat <- matrix(
    2,
    nrow = nrow(current_mat),
    ncol = length(hbca_missing),
    dimnames = list(rownames(current_mat), hbca_missing)
  )
  current_mat <- cbind(current_mat, hbca_mat)
}
hbca_present <- intersect(row.names(meta_lumhr), colnames(current_mat))
if (length(hbca_present) > 0) {
  current_mat[, hbca_present] <- 2
}
obj@genomeMatrices$scquantum_cnv <- current_mat
#Using 2.5kb windows since clone coverage is much less than celltype coverage
#first make cnv data frame

#calculate consensus cnv call (mode) per clone and additional metadata 
get_mode <- function(x, na.rm = TRUE) {
  if (na.rm) {x <- x[!is.na(x)]}
  if (length(x) == 0) return(NA)
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

#add clone info into cnv_summary and summarize cnvs by mode (most common per clone)
sub_cnv_mat <- obj@genomeMatrices$scquantum_cnv[, intersect(row.names(meta_df), colnames(obj@genomeMatrices$scquantum_cnv)), drop = FALSE]
cnv_summary <- sub_cnv_mat %>%
  t() %>%
  as.data.frame() %>%
  # FIX: Index meta_df by colnames(sub_cnv_mat) so cell-to-group alignment is guaranteed
  dplyr::mutate(group = meta_df[colnames(sub_cnv_mat), "group"]) %>%
  dplyr::group_by(group) %>%
  dplyr::summarize(across(where(is.numeric), ~ get_mode(.x)), .groups = "drop") %>%
  tibble::column_to_rownames("group") %>%
  t() %>%
  as.data.frame(check.names = FALSE) %>% # FIX: Keep exact group names without converting "-" to "."
  dplyr::mutate(
    chr   = unlist(lapply(strsplit(rownames(.), "_"), "[", 1)),
    start = unlist(lapply(strsplit(rownames(.), "_"), "[", 2)),
    end   = unlist(lapply(strsplit(rownames(.), "_"), "[", 3))
  ) %>%
  GenomicRanges::GRanges()

#then use those windows to cut 5kb tiles for methylation correlation
#split cnv windows into 5kb steps for methylation analysis
windows <- tile(cnv_summary, width = winsize)
annot=unlist(windows)
names(annot)<-paste(GenomicRanges::seqnames(annot),start(annot),end(annot),sep="_")
annot_dt <- data.table(
  window_id = names(annot),
  chr       = as.character(GenomicRanges::seqnames(annot)),
  w_start   = start(annot),
  w_end     = end(annot))
setkey(annot_dt, chr, w_start, w_end)

#input metadata columns to use as latent variables
model_variables=split_variables[split_variables!="Sample"] #variables input to glm model

#because we are doing a custom merging and window-by-window glm fit i am breaking up the function to run
setDT(meta_df)
meta_df[, group := do.call(paste, c(mget(split_variables), sep = "_"))]
group_met <- meta_df[, .(
  Group        = Group[1],
  Age          = as.numeric(Age[1]),
  batch_method = batch_method[1],
  global_mcg   = mean(mcg_pct, na.rm = TRUE),
  cg_cov       = sum(cg_cov, na.rm = TRUE),
  ploidy       = mean(cnv_scquantum_ploidy, na.rm = TRUE)
), by = .(group)]
setkey(group_met, group)
meta_by_h5 <- split(meta_df$cellid, meta_df$h5_path)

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

  print("Merging and summarizing groups...")
  group_summary_dt <- merge(out_met, cell_group_map, by = "cellid", all.x = TRUE)
  group_summary_dt <- group_summary_dt[, .(
      t = sum(t, na.rm = TRUE),
      c = sum(c, na.rm = TRUE)
    ), by = .(met_window = window_id, group)]

  group_summary_dt <- group_summary_dt[(c + t) >= min_cov_per_window]
  setkey(group_summary_dt, group)

  #filter by shared clones and melt cnv data
  common_clones<-intersect(as.character(colnames(mcols(cnv_summary))),as.character(unique(group_summary_dt$group)))
  met_long <- group_summary_dt[group %in% common_clones, .(met_window = met_window, group = as.character(group), c, t)]

  #set up cnv long
  cnv_dt <- as.data.table(as.data.frame(mcols(cnv_summary)[common_clones], check.names = FALSE), keep.rownames = "cnv_window")
  cnv_long <- melt(cnv_dt, id.vars = "cnv_window", variable.name = "group", value.name = "cnv_state")
  cnv_long[, group := as.character(group)]
  cnv_long[, mean_cnv := mean(cnv_state), by = cnv_window]
  cnv_long[, group := gsub("\\.", "-", as.character(group))]
  head(cnv_long)

  #find window overlaps
  hits <- findOverlaps(cnv_summary, annot)
  overlap_map <- data.table(
    cnv_window = names(cnv_summary[hits@from]),
    met_window = names(annot[hits@to]))
  overlap_map[, pair_id := paste0(cnv_window, "::", met_window)]

  dt <- merge(met_long, overlap_map, by = "met_window")
  dt <- merge(cnv_long, dt, by = c("cnv_window", "group"))
  dt[, (model_variables) := tstrsplit(group, "_", fixed = TRUE)]
  head(dt)

#Join Group, Age, and batch_method alongside global_mcg, cg_cov, and ploidy from group_met
filtered_dt <- dt[, if (uniqueN(group) >= 3) .SD, by = .(met_window)]
filtered_dt[group_met, `:=`(
  Group        = i.Group,
  Age          = i.Age,
  batch_method = i.batch_method,
  global_mcg   = i.global_mcg,
  cg_cov       = i.cg_cov,
  ploidy       = i.ploidy
), on = "group"]

#enforce factorize values for Group (so HBCA is baseline)
print("Asserting factor variables are leveled ...")
for (var_name in names(factor_variables)) {
  ref_level <- factor_variables[[var_name]] # FIX: Use [[ ]] instead of [ ] to extract scalar string
  if (var_name %in% names(filtered_dt)) {
    fac_col <- factor(filtered_dt[[var_name]])
    if (ref_level %in% levels(fac_col)) {
      fac_col <- relevel(fac_col, ref = ref_level)
    }
    filtered_dt[, (var_name) := fac_col]
  }
}

print("Asserting named numeric_variables are numeric and scaled...")
for (var in numeric_variables) {
  if (var %in% names(filtered_dt)) {
    raw_numeric <- as.numeric(as.character(filtered_dt[[var]]))
    filtered_dt[, (var) := as.numeric(scale(raw_numeric))]
  }
}

  unique_windows <- unique(filtered_dt$met_window)
  window_chunks <- split(unique_windows, cut(seq_along(unique_windows), num_cores, labels = FALSE))

  # Generate the regression formula string based on model_variables parameter
  #can add global_mcg as variable as well

  active_covariates <- c("cnv_state", "ploidy")
  if (cg_cov_variable & global_mcg_variable) {
    active_covariates <- c(active_covariates, "cg_cov", "global_mcg")
  } else if (cg_cov_variable) {
    active_covariates <- c(active_covariates, "cg_cov")
  } else if (global_mcg_variable) {
    active_covariates <- c(active_covariates, "global_mcg")
  }
  all_model_vars <- unique(c(active_covariates, model_variables))

  formula_str <- paste("~", paste(all_model_vars, collapse = " + "))
  print(paste("Constructing model formula...", formula_str))
  model_formula <- as.formula(formula_str)
    
  print("Running glmmTMB with betabinomial family and weak normal(0, 3) slope priors...")
  raw_results_list <- mclapply(names(window_chunks), function(chunk_id) {
  target_windows <- window_chunks[[chunk_id]]
  sub_chunk_dt <- filtered_dt[met_window %in% target_windows]
  chunk_results <- sub_chunk_dt[, {
    res <- tryCatch({
      Y <- cbind(c, t)
      X <- model.matrix(model_formula, data = .SD)
      qr_X <- qr(X)
      if (qr_X$rank < ncol(X)) {
        keep_cols <- sort(qr_X$pivot[1:qr_X$rank])
        X <- X[, keep_cols, drop = FALSE]
      }
      slope_terms <- setdiff(colnames(X), "(Intercept)")
      if (length(slope_terms) == 0) return(NULL)
      fixef_prior <- data.frame(
        prior = "normal(0, 3)",
        class = "fixef",
        coef  = paste0("X", slope_terms)
      )
      fit <- glmmTMB::glmmTMB(
        Y ~ X - 1,
        data    = list(Y = Y, X = X),
        family  = glmmTMB::betabinomial(link = "logit"),
        priors  = fixef_prior)
      coef_mat <- summary(fit)$coefficients$cond
      list(
        term      = sub("^X", "", rownames(coef_mat)),
        estimate  = coef_mat[, "Estimate"],
        std.error = coef_mat[, "Std. Error"],
        statistic = coef_mat[, "z value"],
        p.value   = coef_mat[, "Pr(>|z|)"],
        cnv_event = .SD$mean_cnv[1])
    }, error = function(e) NULL)

    if (is.null(res)) {
      list(
        term      = character(),
        estimate  = numeric(),
        std.error = numeric(),
        statistic = numeric(),
        p.value   = numeric(),
        cnv_event = numeric()
      )
    } else {
      res
    }
  }, by = .(pair_id)]
  return(chunk_results)
}, mc.cores = num_cores)



  print(paste(Sys.time(), "| Merging results..."))
  lm_results <- rbindlist(raw_results_list)
  lm_results <- lm_results[term != "(Intercept)"]
  lm_results[, adj_p_value := p.adjust(p.value, method = "BH"), by = term]
  # CHANGED: Use BH-adjusted FDR (adj_p_value < 0.05) instead of nominal p.value < 0.05
  lm_results[, sig := ifelse(adj_p_value < 0.05, "sig", "notsig")]
  lm_results[, met_direction := ifelse(estimate > 0, "positive", "negative")]

  lm_results <- lm_results %>%
    tidyr::separate_wider_delim(
      cols = pair_id,
      delim = "::",
      names = c("dna_window", "met_window"),
      cols_remove = FALSE
    )

  base::saveRDS(lm_results, paste0(outdir, "/", "cnv.glm.dmr.unfiltered.rds"))
  print("Returning significant results...")
  sig_results <- lm_results %>% filter(sig == "sig")
  base::saveRDS(sig_results, paste0(outdir, "/", "cnv.glm.dmr.sig_only.rds"))
  print( sig_results %>% count(term, met_direction))

  #assign gene names to dmrs, as well as if they overlap with promoters or gene bodies
  # Define promoter regions (+/- 2 kb around TSS of gtf_markers) once outside the loop
  promoter_gr <- GenomicRanges::promoters(gtf_markers, upstream = 2000, downstream = 2000)

  dmr_list_split <- lm_results %>%
    as.data.frame() %>%
    mutate(genomic_coord = stringr::str_replace(met_window, "^([^_]+)_([^_]+)_(.*)$", "\\1:\\2-\\3")) %>%
    split(.$term)

  dmr_objects_list <- lapply(dmr_list_split, function(sub_df) {
    GRanges(
      sub_df$genomic_coord,
      pair_id       = sub_df$pair_id,
      cnv_event     = sub_df$cnv_event,
      term          = sub_df$term,
      estimate      = sub_df$estimate,
      std.error     = sub_df$std.error,
      statistic     = sub_df$statistic,
      p.value       = sub_df$p.value,
      adj_p_value   = sub_df$adj_p_value,
      met_direction = sub_df$met_direction
    )
  }) %>% GRangesList()

  annotated_dmr <- lapply(names(dmr_objects_list), function(term) {
    sub_gr <- dmr_objects_list[[term]]
    nearest_idx <- GenomicRanges::distanceToNearest(sub_gr, gtf_markers, ignore.strand = TRUE)
    
    mcols(sub_gr)$nearest_gene_name  <- NA_character_
    mcols(sub_gr)$nearest_gene_id    <- NA_character_
    mcols(sub_gr)$distance_to_gene   <- NA_integer_
    mcols(sub_gr)$overlaps_promoter  <- IRanges::overlapsAny(sub_gr, promoter_gr, ignore.strand = TRUE)
    mcols(sub_gr)$overlaps_gene_body <- IRanges::overlapsAny(sub_gr, gtf_markers, ignore.strand = TRUE)

    # Optional single mutually-exclusive feature label (prioritizing Promoter > Gene Body > Intergenic)
    mcols(sub_gr)$genomic_feature <- dplyr::case_when(
      mcols(sub_gr)$overlaps_promoter  ~ "Promoter",
      mcols(sub_gr)$overlaps_gene_body ~ "Gene Body",
      TRUE ~ "Intergenic"
    )
    
    if (length(nearest_idx) > 0) {
      q_hits <- S4Vectors::queryHits(nearest_idx)
      s_hits <- S4Vectors::subjectHits(nearest_idx)
      mcols(sub_gr)$nearest_gene_name[q_hits] <- mcols(gtf_markers)$gene_name[s_hits]
      mcols(sub_gr)$nearest_gene_id[q_hits]   <- mcols(gtf_markers)$gene_id[s_hits]
      mcols(sub_gr)$distance_to_gene[q_hits]  <- mcols(nearest_idx)$distance
    }
    return(sub_gr)
  }) %>% GRangesList()
  names(annotated_dmr) <- names(dmr_objects_list)

  base::saveRDS(annotated_dmr, paste0(outdir, "/", "cnv.glm.dmr.annotated.wgd_excluded.rds")) #not pvalue filtered, annotated windows per term

```


Annotate DMRs across CNVs with annotated genes

```R
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)

#gsea of top DMR genes (hypomet)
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

plot_gsea <- function(gsea = gsea,
                      out_setname = "hallmark",
                      output_directory,
                      prefix = prefix) {
  if (nrow(gsea) == 0) return(invisible(NULL))

  if (out_setname != "position") {
    # Non-position sets (TFT, hallmark, 3CA) — NO faceting by chr
    gsea_nes <- gsea %>%
      as.data.frame() %>%
      dplyr::filter(!is.na(NES)) %>%
      dplyr::arrange(NES)
    gsea_nes$names <- factor(gsea_nes$names, levels = unique(gsea_nes$names))
    gsea_nes$sig   <- ifelse(!is.na(gsea_nes$padj) & gsea_nes$padj < 0.05, "yes", "no")

    plt <- ggplot(gsea_nes, aes(x = names, y = NES)) +
      geom_point(aes(size = -log10(padj), color = sig)) +
      scale_radius(range = c(0, 5), name = "-log10(q value)") +
      theme_bw() +
      theme_minimal() +
      theme(
        axis.text.x = element_text(size = 0.5, angle = 90, hjust = 1, vjust = 1),
        panel.grid.minor = element_blank()
      )
    ggsave(plt, file = paste0(output_directory, "/", prefix, ".", out_setname, ".NES.heatmap.pdf"), width = 10, height = 10, limitsize = FALSE)

  } else {
    # Position set (C1 cytogenetic bands) — faceted by chr
    gsea_nes <- gsea %>%
      as.data.frame() %>%
      dplyr::filter(!is.na(NES)) %>%
      dplyr::arrange(NES)
    row.names(gsea_nes) <- gsub(gsea_nes$names, pattern = "chr", replacement = "")

    chr_order <- c(as.character(1:22), "X", "Y")

    sorted_bands <- data.frame(names = row.names(gsea_nes)) %>%
      dplyr::mutate(
        chr      = stringr::str_extract(names, "^[0-9XY]+"),
        arm      = stringr::str_extract(names, "[pq]"),
        sub_band = as.numeric(stringr::str_extract(names, "[0-9.]+$")),
        chr      = factor(chr, levels = chr_order)
      ) %>%
      dplyr::filter(!is.na(chr)) %>%
      dplyr::arrange(
        chr,
        dplyr::desc(arm == "p"),
        dplyr::if_else(arm == "p", -sub_band, sub_band)
      )

    gsea_nes <- gsea_nes[sorted_bands$names, ]
    gsea_nes$names <- factor(row.names(gsea_nes), levels = sorted_bands$names)
    gsea_nes$chr   <- unlist(lapply(strsplit(as.character(gsea_nes$names), split = "p|q"), "[", 1))
    gsea_nes$chr   <- factor(gsea_nes$chr, levels = chr_order)
    gsea_nes$sig   <- ifelse(!is.na(gsea_nes$padj) & gsea_nes$padj < 0.05, "yes", "no")

    plt <- ggplot(gsea_nes, aes(x = names, y = NES)) +
      geom_point(aes(size = -log10(padj), color = sig)) +
      scale_radius(range = c(0, 5), name = "-log10(q value)") +
      theme_bw() +
      facet_grid(. ~ chr, scales = "free_x", space = "free_x") +
      theme_minimal() +
      theme(
        axis.text.x = element_text(size = 0.5, angle = 90, hjust = 1, vjust = 1),
        panel.grid.minor = element_blank()
      )

    ggsave(plt, file = paste0(output_directory, "/", prefix, ".", out_setname, ".NES.heatmap.pdf"), width = 20, height = 5, limitsize = FALSE)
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

annotate_dmrs<-function(dmr=dmr,
                        prefix="celltype_v_rest",
                        output_folder=output_plots_folder){

  hg38_lengths <- GenomeInfoDb::seqlengths(GenomeInfoDb::Seqinfo(genome = "hg38"))
  dmr_df  <- as.data.frame(dmr)
  hg38_info <- GenomeInfoDb::Seqinfo(genome = "hg38")
  dmr <- GenomicRanges::GRanges(
    seqnames = dmr_df$seqnames,
    ranges   = IRanges::IRanges(start = dmr_df$start, end = dmr_df$end),
    strand   = "*",
    seqinfo  = hg38_info[unique(as.character(dmr_df$seqnames))]
  )

  mcols(dmr)$met_direction <- dmr_df$met_direction

  dm_random_regions = randomize_regions(
      regions = dmr,
      allow.overlaps = TRUE,
      per.chromosome = TRUE)

  #annotate regions of dmrs
  print("Annotating regions respective of genes....")

    feature_priority <- c(
      "hg38_genes_1to5kb",
      "hg38_genes_promoters",
      "hg38_genes_5UTRs",
      "hg38_genes_3UTRs",
      "hg38_genes_exons",
      "hg38_genes_introns",
      "hg38_genes_intergenic"
    )

    annotations = build_annotations(genome = 'hg38', annotations = feature_priority)
    annotated_gr <- annotate_regions(
      regions = dmr,
      annotations = annotations)

    #have to assign features since it allows for overlap
    print("Assigning features by hierarchy to single type....")
    dm_hierarchical_df <- annotated_gr %>% as.data.frame() %>%
      group_by(seqnames, start, end, met_direction) %>%
      mutate(annot.type = factor(annot.type, levels = feature_priority)) %>%
      arrange(annot.type, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      ungroup()
                
    dm_catsum = summarize_categorical(
      annotated_regions = GRanges(dm_hierarchical_df),
      by = c('annot.type',"met_direction"),
      quiet = FALSE) %>% as.data.frame()

    dmr_totals <- dmr %>% as.data.frame() %>% group_by(met_direction) %>% summarize(total=n()) %>% as.data.frame()
    
    dmr_outside_annotation<-lapply(1:nrow(dmr_totals), function(x) {
      sum_in_annot<-sum(dm_catsum[dm_catsum$met_direction == dmr_totals$met_direction[x],]$n)
      return(data.frame(
      met_direction=dmr_totals[x,]$met_direction,
      dmr_outside_annotation=dmr_totals[x,]$total-sum_in_annot))
      })
    
    dmr_outside_annotation<-do.call("rbind",dmr_outside_annotation)
    
    print("DMR sites that fall outside of annotation (sanity check)...")
    print(dmr_outside_annotation$dmr_outside_annotation)

    dm_catsum<-dm_catsum %>% 
              dplyr::group_by(met_direction) %>% 
              mutate(percent=round((n/sum(n)),2)) %>% 
              as.data.frame() 

    dm_catsum$annot.type<-factor(dm_catsum$annot.type,levels=feature_priority)

    stat_test<-dm_catsum %>% dplyr::group_by(annot.type,met_direction)

    contingency_matrix <- dm_catsum %>%
        ungroup() %>%
        dplyr::select(annot.type, met_direction, n) %>%
        pivot_wider(names_from = met_direction, values_from = n, values_fill = 0) %>%
        tibble::column_to_rownames("annot.type") %>%
        as.matrix()

    chi_test <- chisq.test(contingency_matrix)
    saveRDS(chi_test,file=paste0(output_folder,"/",prefix,".gene_feature.chisq.rds"))

    print(chi_test$residuals)
    
    print("Plotting randomized set for comparison (and statistical test)...")
    # Annotate the random regions using the same annotations as above
    dm_random_annotated = annotate_regions(
        regions = dm_random_regions,
        annotations = annotations,
        ignore.strand = TRUE,
        quiet = FALSE)

    print("Perform same hierarchical assignment for random features...")
    dm_hierarchical_df_random <- dm_random_annotated %>% as.data.frame() %>%
        group_by(seqnames, start, end) %>%
        mutate(annot.type = factor(annot.type, levels = feature_priority)) %>%
        arrange(annot.type, .by_group = TRUE) %>%
        dplyr::slice(1) %>%
        ungroup()

    dm_catsum_rando = summarize_categorical(
      annotated_regions = GRanges(dm_hierarchical_df_random),
      by = c('annot.type'),
      quiet = FALSE) %>% as.data.frame()
    dm_catsum_rando$percent<-round(dm_catsum_rando$n/sum(dm_catsum_rando$n),2)
    dm_catsum_rando$annot.type<-factor(dm_catsum_rando$annot.type,levels=feature_priority)

    plt<-ggplot(dm_catsum,aes(x=met_direction,y=n,fill=annot.type))+
    geom_col(position="fill")

    plt2<-ggplot(dm_catsum_rando,aes(x="random",y=n,fill=annot.type))+
    geom_col(position="fill")#+geom_text(aes(label = percent),size = 5)

    ggsave(plt|plt2,file=paste0(output_folder,"/",prefix,".","dmr.gene_feature.annotation.pdf"),height=20,width=20)
    saveRDS(dm_catsum_rando,file=paste0(output_folder,"/",prefix,".","dmr.gene_feature.annotation.randomset.rds"))
    saveRDS(dm_catsum,file=paste0(output_folder,"/",prefix,".","dmr.gene_feature.annotation.counts.rds"))

    #annotate regions of dmrs by cg islands
    print("Annotating regions respective of CG Islands....")

    feature_priority <- c(
        'hg38_cpg_islands',
        'hg38_cpg_shores',
        'hg38_cpg_shelves',
        'hg38_cpg_inter')

    annotations = build_annotations(genome = 'hg38', annotations = feature_priority)

    annotated_gr <- annotate_regions(
      regions = dmr,
      annotations = annotations)

    #have to assign features since it allows for overlap
    print("Assigning features by hierarchy to single type....")
    dm_hierarchical_df <- annotated_gr %>% as.data.frame() %>%
      group_by(seqnames, start, end, met_direction) %>%
      mutate(annot.type = factor(annot.type, levels = feature_priority)) %>%
      arrange(annot.type, .by_group = TRUE) %>%
      dplyr::slice(1) %>%
      ungroup()
                
    dm_catsum = summarize_categorical(
      annotated_regions = GRanges(dm_hierarchical_df),
      by = c('annot.type',"met_direction"),
      quiet = FALSE) %>% as.data.frame()

    dmr_totals <- dmr %>% as.data.frame() %>% group_by(met_direction) %>% summarize(total=n()) %>% as.data.frame()
    
    dmr_outside_annotation<-lapply(1:nrow(dmr_totals), function(x) {
      sum_in_annot<-sum(dm_catsum[dm_catsum$met_direction == dmr_totals$met_direction[x],]$n)
      return(data.frame(
      met_direction=dmr_totals[x,]$met_direction,
      dmr_outside_annotation=dmr_totals[x,]$total-sum_in_annot))
      })
    
    dmr_outside_annotation<-do.call("rbind",dmr_outside_annotation)
    
    print("DMR sites that fall outside of annotation (sanity check)...")
    print(dmr_outside_annotation$dmr_outside_annotation)

    dm_catsum<-dm_catsum %>% 
              dplyr::group_by(met_direction) %>% 
              mutate(percent=round((n/sum(n)),2)) %>% 
              as.data.frame() 

    dm_catsum$annot.type<-factor(dm_catsum$annot.type,levels=feature_priority)

    stat_test<-dm_catsum %>% dplyr::group_by(annot.type,met_direction)

    contingency_matrix <- dm_catsum %>%
        ungroup() %>%
        dplyr::select(annot.type, met_direction, n) %>%
        pivot_wider(names_from = met_direction, values_from = n, values_fill = 0) %>%
        tibble::column_to_rownames("annot.type") %>%
        as.matrix()

    chi_test <- chisq.test(contingency_matrix)
    saveRDS(chi_test,file=paste0(output_folder,"/",prefix,".cgisland.chisq.rds"))

    print(chi_test$residuals)
    
    print("Plotting randomized set for comparison (and statistical test)...")
    # Annotate the random regions using the same annotations as above
    dm_random_annotated = annotate_regions(
        regions = dm_random_regions,
        annotations = annotations,
        ignore.strand = TRUE,
        quiet = FALSE)

    print("Perform same hierarchical assignment for random features...")
    dm_hierarchical_df_random <- dm_random_annotated %>% as.data.frame() %>%
        group_by(seqnames, start, end) %>%
        mutate(annot.type = factor(annot.type, levels = feature_priority)) %>%
        arrange(annot.type, .by_group = TRUE) %>%
        dplyr::slice(1) %>%
        ungroup()

    dm_catsum_rando = summarize_categorical(
      annotated_regions = GRanges(dm_hierarchical_df_random),
      by = c('annot.type'),
      quiet = FALSE) %>% as.data.frame()
    dm_catsum_rando$percent<-round(dm_catsum_rando$n/sum(dm_catsum_rando$n),2)
    dm_catsum_rando$annot.type<-factor(dm_catsum_rando$annot.type,levels=feature_priority)

    plt<-ggplot(dm_catsum,aes(x=met_direction,y=n,fill=annot.type))+
    geom_col(position="fill")

    plt2<-ggplot(dm_catsum_rando,aes(x="random",y=n,fill=annot.type))+
    geom_col(position="fill")#+geom_text(aes(label = percent),size = 5)

    ggsave(plt|plt2,file=paste0(output_folder,"/",prefix,".","dmr.cgisland.annotation.pdf"),height=20,width=20)
    saveRDS(dm_catsum_rando,file=paste0(output_folder,"/",prefix,".","dmr.cgisland.annotation.randomset.rds"))
    saveRDS(dm_catsum,file=paste0(output_folder,"/",prefix,".","dmr.cgisland.annotation.counts.rds"))

}

annotated_dmr<-readRDS(paste0(outdir,"/","cnv.glm.dmr.annotated.wgd_excluded.rds"))

genes_of_interest<-c('BCAS2', 'DENND2C', 'AMPD1', 'NRAS', 'CSDE1', 'MCL1', 'SHC1', 'CKS1B', 'AKT3', 'SMYD3', 'GATA3', 'PTEN', 'FGFR2', 'CCND1', 'PAK1', 'KDM5A', 'CDKN1B', 'KRAS', 'CDK4', 'MDM2', 'ANKS1B', 'MPHOSPH8', 'BRCA2', 'RB1', 'FOXA1', 'AKT1', 'LTK', 'IGF1R', 'PLA2G10', 'WWOX', 'TP53', 'MAP2K4', 'ASIC2', 'CCL2', 'STARD3', 'ERBB2', 'GRB7', 'BRCA1', 'TUBD1', 'RPS6KB1', 'PPM1D', 'FOXK2', 'STK11', 'CCNE1', 'LRP1B', 'YWHAB', 'NCOA3', 'ZNF217', 'AURKA', 'PTK6', 'NF2', 'MST1R', 'FHIT', 'RUVBL1', 'PIK3CA', 'FGFR3', 'PDGFRA', 'COX18', 'FAT1', 'FGFR4', 'DUSP22', 'IRF4', 'EXOC2', 'HUS1B', 'NEDD9', 'PHF3', 'EGFR', 'INTS4', 'CDK6', 'MLL3','KMT2C', 'CSMD1', 'PPP2R2A', 'ZNF703', 'LSM1', 'BAG4', 'FGFR1', 'C8orf4', 'MTDH', 'MYC', 'PARP10', 'PTPRD', 'CDKN2A', 'CDKN2B')
tsg_and_ongogene_oncokb<-read.csv("/sbio_data/rmulqueen/projects/scalebio_dcis/ref/cancerGeneList.tsv",sep="\t")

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

term="cnv_state"
cnv_dmr<-annotated_dmr[[term]]

##### prepare cnv classes
  non_wgd_tumor_groups <- obj@meta %>%
    dplyr::filter(
      cnv_scquantum_ploidy < 2.5,
      !grepl("WGD|tetraploid", cnv_clonename_500kb, ignore.case = TRUE)
    ) %>%
    dplyr::pull(group) %>%
    unique() %>%
    intersect(colnames(mcols(cnv_summary)))

  message("Using ", length(non_wgd_tumor_groups), " non-WGD tumor groups for y-axis mean CNV.")

  # 2. Compute mean modal CNV across non-WGD tumor clones only
  tumor_cnv_mat <- as.matrix(as.data.frame(as.list(mcols(cnv_summary)[non_wgd_tumor_groups])))

  cnv_mean_df <- data.frame(
    cnv_window     = names(cnv_summary),
    mean_tumor_cnv = rowMeans(tumor_cnv_mat, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  # Classify all tested windows in annotated_dmr[["cnv_state"]]
  quadrant_summary <- annotated_dmr[["cnv_state"]] %>%
    as.data.frame() %>%
    dplyr::mutate(cnv_window = sub("::.*", "", pair_id)) %>%
    dplyr::left_join(cnv_mean_df, by = "cnv_window") %>%
    dplyr::filter(!is.na(mean_tumor_cnv)) %>%
    dplyr::mutate(
      category = dplyr::case_when(
        is.na(adj_p_value) | adj_p_value >= 0.05 ~ "Non-significant (FDR >= 0.05)",
        estimate > 0 & mean_tumor_cnv > 2        ~ "Gain + Hypermethylated",
        estimate < 0 & mean_tumor_cnv > 2        ~ "Gain + Hypomethylated",
        estimate < 0 & mean_tumor_cnv < 2        ~ "Loss + Hypermethylated",
        estimate > 0 & mean_tumor_cnv < 2        ~ "Loss + Hypomethylated",
        TRUE                                     ~ "Diploid Neutral (CNV = 2)"
      )
    ) %>%
    dplyr::count(category, name = "n_windows") %>%
    dplyr::mutate(
      pct_total = round(n_windows / sum(n_windows) * 100, 2),
      pct_of_sig = ifelse(
        category == "Non-significant (FDR >= 0.05)",
        NA_real_,
        round(n_windows / sum(n_windows[category != "Non-significant (FDR >= 0.05)"]) * 100, 2)
      )
    ) %>%
    dplyr::arrange(desc(n_windows))
  print(quadrant_summary)

  # Attach mean_tumor_cnv to all tested cnv_state windows
  cnv_state_df <- annotated_dmr[["cnv_state"]] %>%
    as.data.frame() %>%
    dplyr::mutate(cnv_window = sub("::.*", "", pair_id)) %>%
    dplyr::left_join(cnv_mean_df, by = "cnv_window") %>%
    dplyr::filter(!is.na(mean_tumor_cnv))

#plot quadrant plot of cnv class (gain or loss) by hypomet/hypermet

  # 2. Build 4-quadrant plot filtering out |estimate| > 10 and labeling ONLY promoter-overlapping genes
  x_max <- 10

  quad_df <- cnv_dmr %>%
    dplyr::mutate(cnv_window = sub("::.*", "", pair_id)) %>%
    dplyr::left_join(cnv_mean_df, by = "cnv_window") %>%
    dplyr::filter(!is.na(mean_tumor_cnv) & abs(estimate) <= x_max) %>%
    dplyr::mutate(
      quadrant = dplyr::case_when(
        estimate > 0 & mean_tumor_cnv > 2 ~ "Gain + Hypermethylated",
        estimate < 0 & mean_tumor_cnv > 2 ~ "Gain + Hypomethylated",
        estimate < 0 & mean_tumor_cnv < 2 ~ "Loss + Hypermethylated",
        estimate > 0 & mean_tumor_cnv < 2 ~ "Loss + Hypomethylated",
        TRUE ~ "Diploid Neutral (CNV = 2)"
      ),
      log_q = pmin(-log10(pmax(adj_p_value, 1e-300)), 20)
    )

  # Identify the strongest significant promoter-overlapping window per gene in genes_of_interest
  promoter_labels <- quad_df %>%
    dplyr::filter(
      overlaps_promoter == TRUE,
      !is.na(nearest_gene_name),
      nearest_gene_name %in% genes_of_interest
    ) %>%
    dplyr::group_by(nearest_gene_name) %>%
    dplyr::slice_max(order_by = abs(estimate), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(pair_id, clean_label = nearest_gene_name)

  quad_df <- quad_df %>%
    dplyr::left_join(promoter_labels, by = "pair_id")

  # Quadrant counts after |estimate| <= 10 filter
  q_cnt <- function(q_name) sum(quad_df$quadrant == q_name, na.rm = TRUE)

  y_min <- min(quad_df$mean_tumor_cnv, na.rm = TRUE)
  y_max <- max(quad_df$mean_tumor_cnv, na.rm = TRUE)
  y_span <- y_max - y_min
  y_top_limit <- y_max + y_span * 0.18
  y_bot_limit <- y_min - y_span * 0.18

  plt <- ggplot(quad_df, aes(x = estimate, y = mean_tumor_cnv, color = quadrant)) +
    # Reference crosshairs at x = 0 and y = 2 (diploid)
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5) +
    geom_hline(yintercept = 2, linetype = "dashed", color = "grey35", linewidth = 0.5) +

    # Smaller dots for background and highlighted promoter points
    geom_point(
      data = dplyr::filter(quad_df, is.na(clean_label)),
      aes(size = log_q),
      alpha = 0.35,
      shape = 16
    ) +
    geom_point(
      data = dplyr::filter(quad_df, !is.na(clean_label)),
      aes(size = log_q, fill = quadrant),
      alpha = 0.95,
      shape = 21,
      stroke = 0.5,
      color = "black"
    ) +
    scale_size_continuous(range = c(0.35, 2), name = "-Log10(Q)") +

    # Clean corner badges placed in dedicated margin bands so labels never collide
    annotate("label", x = -x_max * 0.98, y = y_top_limit,
            label = paste0("Gain + Hypomethylated (n = ", format(q_cnt("Gain + Hypomethylated"), big.mark = ","), ")"),
            color = "#3f51b5", fill = alpha("white", 0.9), label.size = 0.25,
            fontface = "bold", size = 3.1, hjust = 0, vjust = 1) +
    annotate("label", x = x_max * 0.98, y = y_top_limit,
            label = paste0("Gain + Hypermethylated (n = ", format(q_cnt("Gain + Hypermethylated"), big.mark = ","), ")"),
            color = "#c62828", fill = alpha("white", 0.9), label.size = 0.25,
            fontface = "bold", size = 3.1, hjust = 1, vjust = 1) +
    annotate("label", x = -x_max * 0.98, y = y_bot_limit,
            label = paste0("Loss + Hypermethylated (n = ", format(q_cnt("Loss + Hypermethylated"), big.mark = ","), ")"),
            color = "#6a1b9a", fill = alpha("white", 0.9), label.size = 0.25,
            fontface = "bold", size = 3.1, hjust = 0, vjust = 0) +
    annotate("label", x = x_max * 0.98, y = y_bot_limit,
            label = paste0("Loss + Hypomethylated (n = ", format(q_cnt("Loss + Hypomethylated"), big.mark = ","), ")"),
            color = "#ef6c00", fill = alpha("white", 0.9), label.size = 0.25,
            fontface = "bold", size = 3.1, hjust = 1, vjust = 0) +

    # Display promoter-overlapping gene labels with tight padding and leader lines
    ggrepel::geom_text_repel(
      aes(label = clean_label),
      na.rm = TRUE,
      size = 5,
      fontface = "bold",
      color = "grey10",
      bg.r = 0.10,
      box.padding = 0.22,
      point.padding = 0.15,
      force = 1.5,
      segment.size = 0.25,
      segment.color = "white",
      min.segment.length = 0,
      ylim = c(y_min - y_span * 0.06, y_max + y_span * 0.06),
      max.overlaps = Inf
    ) +
    scale_color_manual(
      values = c(
        "Gain + Hypermethylated"    = "#e05a5c",
        "Gain + Hypomethylated"     = "#5c6bc0",
        "Loss + Hypermethylated"    = "#7e57c2",
        "Loss + Hypomethylated"     = "#f4a261",
        "Diploid Neutral (CNV = 2)" = "grey80"
      )
    ) +
    scale_fill_manual(
      values = c(
        "Gain + Hypermethylated"    = "#e05a5c",
        "Gain + Hypomethylated"     = "#5c6bc0",
        "Loss + Hypermethylated"    = "#7e57c2",
        "Loss + Hypomethylated"     = "#f4a261",
        "Diploid Neutral (CNV = 2)" = "grey80"
      ),
      guide = "none"
    ) +
    scale_x_continuous(limits = c(-x_max, x_max), breaks = seq(-10, 10, by = 5)) +
    scale_y_continuous(limits = c(y_bot_limit, y_top_limit)) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      legend.position = "right"
    ) +
    labs(
      title = "Copy Number State vs. DNA Methylation Response (Promoter Labels)",
      subtitle = "Significant DMRs (FDR < 0.05, |Log-Odds| <= 10) across tumor clones (diploid baseline = 2)",
      x = "Methylation Log-Odds Estimate (per +1 Copy Increase)",
      y = "Mean Modal Copy Number (Tumor Clones)",
      color = "CNV x Methylation Quadrant"
    )

  ggsave(plt, file = paste0(outdir, "/", "cnv.", term, ".dmr.quadrant.pdf"), width = 12, height = 12)

#run gsea on tumor supressors and oncogenes
  # Filter all tested cnv_state windows to CNV Loss (mean_tumor_cnv < 2) overlapping promoters
  promoter_windows <- annotated_dmr[["cnv_state"]] %>%
    as.data.frame() %>%
    dplyr::mutate(cnv_window = sub("::.*", "", pair_id)) %>%
    dplyr::left_join(cnv_mean_df, by = "cnv_window") %>%
    dplyr::filter(
      !is.na(mean_tumor_cnv),
      mean_tumor_cnv < 2,
      grepl("promoter", annot_type, ignore.case = TRUE), # adjust column name to match your annotatr output
      !is.na(nearest_gene_name),
      is.finite(statistic)
    ) %>%
    dplyr::group_by(nearest_gene_name) %>%
    dplyr::slice_max(order_by = abs(statistic), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()

  loss_ranks <- loss_genes_df$estimate
  names(loss_ranks) <- loss_genes_df$nearest_gene_name
  loss_ranks <- sort(loss_ranks, decreasing = TRUE)

  message("Total ranked genes in CNV loss regions (mean_tumor_cnv < 2): ", length(loss_ranks))
  set.seed(42)
  fgsea_loss <- fgsea::fgsea(
    pathways  = pathways,
    stats     = loss_ranks,
    minSize   = 10,
    scoreType = "std",
    nproc     = 1
  )

  print(fgsea_loss %>% dplyr::select(pathway, pval, padj, ES, NES, size))

  pdf(file = paste0(outdir, "/cnv.cnv_state.loss_only.oncogene_tsg_fgsea.pdf"), width = 8, height = 4)
  print(fgsea::plotGseaTable(pathways, loss_ranks, fgsea_loss, gseaParam = 0.5))
  dev.off()

#run gesea sets and genomic annotation on dmrs
  #split into cnv gain and cnv loss subsets
  cnv_subsets <- list(
    cnv_gain = cnv_state_df %>% dplyr::filter(mean_tumor_cnv > 2),
    cnv_loss = cnv_state_df %>% dplyr::filter(mean_tumor_cnv < 2))
  for (subset_name in names(cnv_subsets)) {
    sub_df <- cnv_subsets[[subset_name]]
    message("=== Running ", subset_name, " (total windows: ", nrow(sub_df), ") ===")
    # A. GSEA across TFT, Position (C1), Hallmark, and 3CA on ALL promoter-overlapping windows
    promoter_windows <- sub_df %>%
      dplyr::filter(overlaps_promoter == TRUE)
    gsea_across_sets(
      obj                   = obj,
      lm_results            = promoter_windows,
      sample_name           = "all_aneuploid",
      prefix                = paste0("cnv_state.", subset_name),
      output_gsea_directory = outdir)

    # B. Genomic & CpG Island feature annotation on significant DMRs (FDR < 0.05)
    sig_dmrs <- sub_df %>%
      dplyr::filter(adj_p_value < 0.05)
    annotate_dmrs(
      dmr           = sig_dmrs,
      prefix        = paste0("cnv_state.", subset_name, ".met_cnv_corr"),
      output_folder = outdir
    )
  }


#grab significant enrichments of annotations


# Run for both "gene_feature" and "cpg_feature"
options(scipen = 0)

for (feat_type in c("gene_feature", "cgisland")) {
  message("\n==================== ", toupper(feat_type), " ====================")

  # 1. Load saved counts for CNV Gain and CNV Loss
  gain_counts <- readRDS(paste0(outdir, "/cnv_state.cnv_gain.met_cnv_corr.dmr.", feat_type, ".annotation.counts.rds")) %>%
    dplyr::mutate(cnv_direction = "cnv_gain")
  loss_counts <- readRDS(paste0(outdir, "/cnv_state.cnv_loss.met_cnv_corr.dmr.", feat_type, ".annotation.counts.rds")) %>%
    dplyr::mutate(cnv_direction = "cnv_loss")
  all_counts <- dplyr::bind_rows(gain_counts, loss_counts) %>%
    dplyr::mutate(group = paste0(cnv_direction, "_", met_direction))

  # 2. Load random genomic background counts (combining gain + loss background or comparing per group)
  gain_rand <- readRDS(paste0(outdir, "/cnv_state.cnv_gain.met_cnv_corr.dmr.", feat_type, ".annotation.randomset.rds"))
  loss_rand <- readRDS(paste0(outdir, "/cnv_state.cnv_loss.met_cnv_corr.dmr.", feat_type, ".annotation.randomset.rds"))

  rand_totals <- dplyr::bind_rows(gain_rand, loss_rand) %>%
    dplyr::group_by(annot.type) %>%
    dplyr::summarize(n_rand = sum(n), .groups = "drop") %>%
    dplyr::mutate(total_rand = sum(n_rand))

  # 3. Test A: Each (CNV Direction x Methylation Direction) group vs. Random Background per feature
  vs_random_res <- all_counts %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(total_obs = sum(n)) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(rand_totals, by = "annot.type") %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      ft = list(fisher.test(matrix(
        c(n, total_obs - n, n_rand, total_rand - n_rand),
        nrow = 2))),
      odds_ratio = ft$estimate[[1]],
      log2_or    = log2(odds_ratio),
      p_value    = ft$p.value,
      enrichment = ifelse(odds_ratio > 1, "Enriched", "Depleted")) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(padj = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup() %>%
    dplyr::select(group, annot.type, n, percent, odds_ratio, log2_or, enrichment, p_value, padj) %>%
    dplyr::arrange(group, padj)

  print("--- Significant vs. Random Genomic Background (FDR < 0.05) ---")
  vs_random_res %>% dplyr::filter(padj < 0.05) %>% as.data.frame()
  
  # 4. Test B: Direct Positive vs. Negative comparison within CNV Loss (and CNV Gain) per feature
  pos_vs_neg_res <- all_counts %>%
    dplyr::filter(cnv_direction == "cnv_loss") %>% # Remove this line if you want both cnv_loss and cnv_gain evaluated separately
    dplyr::select(annot.type, cnv_direction, met_direction, n) %>%
    tidyr::pivot_wider(names_from = met_direction, values_from = n, values_fill = 0) %>%
    dplyr::group_by(cnv_direction) %>%
    dplyr::mutate(
      total_pos = sum(positive),
      total_neg = sum(negative)
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      ft = list(fisher.test(matrix(
        c(positive, total_pos - positive, negative, total_neg - negative),
        nrow = 2
      ))),
      or_pos_vs_neg = ft$estimate[[1]],
      log2_or       = log2(or_pos_vs_neg),
      p_value       = ft$p.value,
      enriched_in   = ifelse(or_pos_vs_neg > 1, "Positive (Loss + Hypo)", "Negative (Loss + Hyper)")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(cnv_direction) %>%
    dplyr::mutate(padj = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup() %>%
    dplyr::select(cnv_direction, annot.type, positive, negative, or_pos_vs_neg, log2_or, enriched_in, p_value, padj) %>%
    dplyr::arrange(cnv_direction, padj)

  print("--- Met Gain v Met Loss in CNV loss (FDR < 0.05) ---")
  pos_vs_neg_res %>% dplyr::filter(padj < 0.05) %>% as.data.frame()




  # 4. Test B: Direct Positive vs. Negative comparison within CNV Loss (and CNV Gain) per feature
  pos_vs_neg_res <- all_counts %>%
    dplyr::filter(cnv_direction == "cnv_gain") %>% # Remove this line if you want both cnv_loss and cnv_gain evaluated separately
    dplyr::select(annot.type, cnv_direction, met_direction, n) %>%
    tidyr::pivot_wider(names_from = met_direction, values_from = n, values_fill = 0) %>%
    dplyr::group_by(cnv_direction) %>%
    dplyr::mutate(
      total_pos = sum(positive),
      total_neg = sum(negative)
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      ft = list(fisher.test(matrix(
        c(positive, total_pos - positive, negative, total_neg - negative),
        nrow = 2
      ))),
      or_pos_vs_neg = ft$estimate[[1]],
      log2_or       = log2(or_pos_vs_neg),
      p_value       = ft$p.value,
      enriched_in   = ifelse(or_pos_vs_neg > 1, "Positive (Loss + Hypo)", "Negative (Loss + Hyper)")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(cnv_direction) %>%
    dplyr::mutate(padj = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup() %>%
    dplyr::select(cnv_direction, annot.type, positive, negative, or_pos_vs_neg, log2_or, enriched_in, p_value, padj) %>%
    dplyr::arrange(cnv_direction, padj)

  print("--- Met Gain v Met Loss in CNV gain (FDR < 0.05) ---")
  pos_vs_neg_res %>% dplyr::filter(padj < 0.05) %>% as.data.frame()
}

quad_genes_all <- annotated_dmr[["cnv_state"]] %>%
  as.data.frame() %>%
  dplyr::mutate(cnv_window = sub("::.*", "", pair_id)) %>%
  dplyr::left_join(cnv_mean_df, by = "cnv_window") %>%
  dplyr::filter(
    adj_p_value < 0.05,
    abs(estimate) <= 10,
    !is.na(mean_tumor_cnv),
    mean_tumor_cnv != 2,
    !is.na(nearest_gene_name),
    nearest_gene_name != ""
  ) %>%
  dplyr::mutate(
    quadrant = dplyr::case_when(
      estimate > 0 & mean_tumor_cnv > 2 ~ "Gain + Hypermethylated",
      estimate < 0 & mean_tumor_cnv > 2 ~ "Gain + Hypomethylated",
      estimate < 0 & mean_tumor_cnv < 2 ~ "Loss + Hypermethylated",
      estimate > 0 & mean_tumor_cnv < 2 ~ "Loss + Hypomethylated"
    )
  ) %>%
  dplyr::left_join(cancer_ref, by = "nearest_gene_name")

#get top 20 of each quadrant
autosomal_top_genes <- quad_genes_all %>%
  dplyr::filter(
    seqnames != "chrX",
    !is.na(nearest_gene_id) & nearest_gene_id != "",
    overlaps_promoter == TRUE # Optional: restrict to promoter DMRs
  ) %>%
  dplyr::group_by(quadrant, nearest_gene_name) %>%
  dplyr::slice_max(order_by = abs(estimate), n = 1, with_ties = FALSE) %>%
  dplyr::group_by(quadrant) %>%
  dplyr::slice_max(order_by = abs(estimate), n = 10, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(quadrant, nearest_gene_name, seqnames, estimate, adj_p_value) %>% as.data.frame()





```

Plot CNV and DMR track together
```r
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(stringr)

# 1. Standard chromosome order
chr_order <- paste0("chr", c(1:22, "X"))


cell_meta <- meta %>%
  as.data.frame() %>%
  dplyr::mutate(cell_id = rownames(.)) %>%
  dplyr::filter(cell_id %in% colnames(obj@genomeMatrices$scquantum_cnv)) %>%
  dplyr::mutate(
    Group       = factor(Group, levels = c("DCIS", "Synchronous", "IDC")),
    clone_split = paste0(Sample, "_", cnv_clonename_500kb))

win_df <- data.frame(
  cnv_window = rownames(obj@genomeMatrices$scquantum_cnv),
  chr        = sub("_.*", "", rownames(obj@genomeMatrices$scquantum_cnv)),
  start      = as.numeric(stringr::str_extract(rownames(obj@genomeMatrices$scquantum_cnv), "(?<=_)[0-9]+(?=_)")),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(chr %in% chr_order) %>%
  dplyr::mutate(chr = factor(chr, levels = chr_order)) %>%
  dplyr::arrange(chr, start)

cnv_mat <- t(as.matrix(obj@genomeMatrices$scquantum_cnv[win_df$cnv_window, cell_meta$cell_id, drop = FALSE]))
cnv_mat_int <- round(pmin(pmax(cnv_mat, 0), 6))
mean_cnv_by_win <- colMeans(cnv_mat, na.rm = TRUE)


dmr_4class <- annotated_dmr[["ploidy"]] %>%
  as.data.frame() %>%
  dplyr::filter(adj_p_value < 0.05, abs(estimate) <= 10) %>%
  dplyr::mutate(
    cnv_window     = sub("::.*", "", pair_id),
    mean_tumor_cnv = mean_cnv_by_win[cnv_window]
  ) %>%
  dplyr::filter(!is.na(mean_tumor_cnv) & mean_tumor_cnv != 2) %>%
  dplyr::mutate(
    dmr_class = dplyr::case_when(
      estimate > 0 & mean_tumor_cnv > 2 ~ "Gain + Hypermethylated",
      estimate < 0 & mean_tumor_cnv > 2 ~ "Gain + Hypomethylated",
      estimate < 0 & mean_tumor_cnv < 2 ~ "Loss + Hypermethylated",
      estimate > 0 & mean_tumor_cnv < 2 ~ "Loss + Hypomethylated"
    )
  ) %>%
  dplyr::distinct(cnv_window, dmr_class)

  class_levels <- c(
  "Gain + Hypermethylated",
  "Gain + Hypomethylated",
  "Loss + Hypermethylated",
  "Loss + Hypomethylated"
)

dmr_track_df <- as.data.frame(matrix(
  "None",
  nrow = nrow(win_df),
  ncol = length(class_levels),
  dimnames = list(win_df$cnv_window, class_levels)
), stringsAsFactors = FALSE)

for (cls in class_levels) {
  hits_win <- intersect(dmr_4class$cnv_window[dmr_4class$dmr_class == cls], win_df$cnv_window)
  dmr_track_df[hits_win, cls] <- cls
}


# 5. Color palettes matching your copykit / ComplexHeatmap style
percent_met_col <- circlize::colorRamp2(
  c(min(cell_meta$mcg_pct, na.rm = TRUE), mean(cell_meta$mcg_pct, na.rm = TRUE), max(cell_meta$mcg_pct, na.rm = TRUE)),
  c("#FF00FF", "white", "black")
)

ploidy_col <- circlize::colorRamp2(
  c(1.5, 2.0, 3.5),
  c("#2166ac", "white", "#b2182b")
)

group_col <- c("DCIS" = "#66c2a5", "Synchronous" = "#fc8d62", "IDC" = "#8da0cb")

sample_levels <- unique(as.character(cell_meta$Sample))
sample_col <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(sample_levels)),
  sample_levels
)

batch_levels <- unique(as.character(cell_meta$batch_method))
batch_col <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(9, "Pastel1"))(length(batch_levels)),
  batch_levels
)

clone_levels <- unique(as.character(cell_meta$clone_split))
cancerclone_col <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(8, "Pastel2"))(length(clone_levels)),
  clone_levels
)

has_reads <- "unique_reads" %in% colnames(cell_meta)
if (has_reads) {
  reads_col <- circlize::colorRamp2(
    c(min(log10(cell_meta$unique_reads + 1), na.rm = TRUE), max(log10(cell_meta$unique_reads + 1), na.rm = TRUE)),
    c("white", "black")
  )
  ha <- ComplexHeatmap::rowAnnotation(
    reads       = log10(cell_meta$unique_reads + 1),
    cg_perc     = cell_meta$mcg_pct,
    ploidy      = cell_meta$cnv_scquantum_ploidy,
    Group       = as.character(cell_meta$Group),
    Sample      = as.character(cell_meta$Sample),
    batch       = as.character(cell_meta$batch_method),
    cancerclone = as.character(cell_meta$clone_split),
    col = list(
      reads       = reads_col,
      cg_perc     = percent_met_col,
      ploidy      = ploidy_col,
      Group       = group_col,
      Sample      = sample_col,
      batch       = batch_col,
      cancerclone = cancerclone_col
    ),
    show_legend = c(reads = TRUE, cg_perc = TRUE, ploidy = TRUE, Group = TRUE, Sample = TRUE, batch = TRUE, cancerclone = FALSE)
  )
} else {
  ha <- ComplexHeatmap::rowAnnotation(
    cg_perc     = cell_meta$mcg_pct,
    ploidy      = cell_meta$cnv_scquantum_ploidy,
    Group       = as.character(cell_meta$Group),
    Sample      = as.character(cell_meta$Sample),
    batch       = as.character(cell_meta$batch_method),
    cancerclone = as.character(cell_meta$clone_split),
    col = list(
      cg_perc     = percent_met_col,
      ploidy      = ploidy_col,
      Group       = group_col,
      Sample      = sample_col,
      batch       = batch_col,
      cancerclone = cancerclone_col
    ),
    show_legend = c(cg_perc = TRUE, ploidy = TRUE, Group = TRUE, Sample = TRUE, batch = TRUE, cancerclone = FALSE)
  )
}

# 6. Top Column Annotation: 4 DMR Classes aligned to 500kb windows
column_ha <- ComplexHeatmap::HeatmapAnnotation(
  `Gain + Hyper` = dmr_track_df[, "Gain + Hypermethylated"],
  `Gain + Hypo`  = dmr_track_df[, "Gain + Hypomethylated"],
  `Loss + Hyper` = dmr_track_df[, "Loss + Hypermethylated"],
  `Loss + Hypo`  = dmr_track_df[, "Loss + Hypomethylated"],
  col = list(
    `Gain + Hyper` = c("None" = "grey95", "Gain + Hypermethylated" = "#e05a5c"),
    `Gain + Hypo`  = c("None" = "grey95", "Gain + Hypomethylated"  = "#5c6bc0"),
    `Loss + Hyper` = c("None" = "grey95", "Loss + Hypermethylated" = "#7e57c2"),
    `Loss + Hypo`  = c("None" = "grey95", "Loss + Hypomethylated"  = "#f4a261")
  ),
  show_legend = FALSE,
  annotation_name_side = "left",
  annotation_name_gp   = grid::gpar(fontsize = 8, fontface = "bold")
)

# 7. Discrete integer copy number color palette (0 to 6+)
int_col <- c(
  "0" = "#053061",
  "1" = "#4393c3",
  "2" = "#f7f7f7",
  "3" = "#fddbc7",
  "4" = "#f4a582",
  "5" = "#d6604d",
  "6" = "#67001f"
)

# 8. Plot Heatmap (split by clone, clustering both clones and cells within clones)
plt5 <- ComplexHeatmap::Heatmap(
  cnv_mat_int,
  col                   = int_col,
  cluster_columns       = FALSE,
  cluster_rows          = TRUE,
  show_row_names        = FALSE,
  row_title_rot         = 0,
  row_title_gp          = grid::gpar(fontsize = 6),
  show_column_names     = FALSE,
  cluster_row_slices    = TRUE,
  top_annotation        = column_ha,
  left_annotation       = ha,
  name                  = "Single cell copy number",
  row_split             = cell_meta$clone_split,
  column_split          = win_df$chr,
  column_title_rot      = 90,
  column_title_gp       = grid::gpar(fontsize = 8, fontface = "bold"),
  use_raster            = TRUE,
  raster_quality        = 2,
  border                = FALSE
)

# Custom legend for the 4 DMR classes
dmr_legend <- ComplexHeatmap::Legend(
  labels    = class_levels,
  title     = "DMR Class (FDR < 0.05)",
  legend_gp = grid::gpar(fill = c("#e05a5c", "#5c6bc0", "#7e57c2", "#f4a261"))
)

pdf(paste0(outdir, "/scquantum_cnv.all_clones.integer_assignment.dmr_4class.ploidy.pdf"), width = 20, height = 14)
ComplexHeatmap::draw(plt5, annotation_legend_list = list(dmr_legend))
dev.off()