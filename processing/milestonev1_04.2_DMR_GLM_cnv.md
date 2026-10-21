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

library(annotatr)
library(fgsea)
#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="4_dmr"
wd=paste(sep="/",project_data_directory,processing_folder)
outdir=paste0(wd,"/","glm_cnv_results")

system(paste0("mkdir -p ",wd))
system(paste0("mkdir -p ",outdir))
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
#rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

#read GTF for RNA annotation
gtf<-import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf_markers<-gtf %>% as.data.frame() %>%  filter(type=="gene") %>% filter(gene_type=="protein_coding") %>% GRanges()


#make sure no underscores since we use that to concatenate groups in data.table
#list of metadata to append to clone name for latent variables
split_variables=c("Group","batch","method","Sample","Age")

meta<-obj@metadata %>% 
        dplyr::filter(celltype=="cancer") %>% 
        dplyr::filter(cnv_clonename_500kb!="NA") %>% 
        dplyr::filter(!is.na(cnv_clonename_500kb)) %>% 
        dplyr::filter(!grepl(cnv_clonename_500kb,pattern="diploid")) %>%
        dplyr::mutate(Sample=gsub(pattern="_",repl="-",Sample)) %>%
        dplyr::mutate(cnv_clonename_500kb=gsub(pattern="_",repl="-",cnv_clonename_500kb)) %>%
        dplyr::mutate(group = do.call(paste, c(across(all_of(split_variables)), sep = "_")))

#add a HBCA lumhr in as well for comparison
meta_lumhr<-obj@metadata %>%
        dplyr::filter(celltype=="lumhr") %>% 
        dplyr::filter(Group=="HBCA") %>% 
        dplyr::mutate(Sample=gsub(pattern="_",repl="-",Sample)) %>%
        dplyr::mutate(cnv_clonename_500kb="HBCA-lumhr") %>%
        dplyr::mutate(group = do.call(paste, c(across(all_of(split_variables)), sep = "_")))

meta<-rbind(meta,meta_lumhr)

#and set all cnv events to 2 for hbca cells
hbca_cell_names <- row.names(meta_lumhr)[!(row.names(meta_lumhr) %in% colnames(obj@genomeMatrices$scquantum_cnv))]
current_mat <- obj@genomeMatrices$scquantum_cnv
hbca_mat <- matrix(2, 
                   nrow = nrow(current_mat), 
                   ncol = length(hbca_cell_names),
                   dimnames = list(rownames(current_mat), hbca_cell_names))
obj@genomeMatrices$scquantum_cnv <- cbind(current_mat, hbca_mat)

#Using 5kb windows since clone coverage is much less than celltype coverage

#first make cnv data frame

#calculate consensus cnv call (mode) per clone and additional metadata 
get_mode <- function(x, na.rm = TRUE) {
  if (na.rm) {x <- x[!is.na(x)]}
  if (length(x) == 0) return(NA)
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

#add clone info into cnv_summary and summarize cnvs by mode (most common per clone)
cnv_summary <-obj@genomeMatrices$scquantum_cnv %>% 
    dplyr::select(any_of(row.names(meta))) %>%
    t() %>%
    as.data.frame() %>% 
    mutate(group=meta$group) %>% 
    group_by(group) %>% 
    summarize(across(where(is.numeric), ~ get_mode(.x)), .groups="drop") %>%
    tibble::column_to_rownames("group") %>%
    t() %>%
    as.data.frame() %>% 
    mutate(chr   = unlist(lapply(strsplit(rownames(.), "_"), "[", 1)),
      start = unlist(lapply(strsplit(rownames(.), "_"), "[", 2)),
      end   = unlist(lapply(strsplit(rownames(.), "_"), "[", 3))) %>%
    GRanges()

#then use those windows to cut 5kb tiles for methylation correlation
#split cnv windows into 5kb steps for methylation analysis
windows_5kb <- tile(cnv_summary, width = 2500)
annot=unlist(windows_5kb)
names(annot)<-paste(seqnames(annot),start(annot),end(annot),sep="_")
annot_dt <- data.table(
  window_id = names(annot),
  chr       = as.character(seqnames(annot)),
  w_start   = start(annot),
  w_end     = end(annot))

setkey(annot_dt, chr, w_start, w_end)

#input metadata columns to use as latent variables
model_list=split_variables #exclude sample since each clone is only one sample?

#because we are doing a custom merging and window-by-window glm fit i am breaking up the function to run
windows=annot_dt #data table formatted windows
model_variables=split_variables[split_variables!="Sample"] #variables input to glm model
numeric_variables=c("Age","cg_cov","cnv_scquantum_ploidy","global_mcg","cnv_state") #ensure variables are numeric on input
meta_df=meta #filtered metadata 
cg_cov_variable=TRUE #add cg_cov summary to glm (autocomputed)
global_mcg_variable=FALSE #add global_mcg summary to glm (autocomputed)
num_cores=100
min_cov_per_window=20


  setDT(meta_df)
  meta_df[, group := do.call(paste, c(mget(split_variables), sep = "_"))]

  group_met <- meta_df[, .(global_mcg = mean(mcg_pct, na.rm = TRUE),cg_cov=sum(cg_cov,na.rm=T),ploidy=mean(cnv_scquantum_ploidy)), by = .(group)]

  setkey(group_met, group)

  meta_by_h5 <- split(meta_df$cellid, meta_df$h5_path)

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
  cnv_dt <- as.data.table(as.data.frame(mcols(cnv_summary)[common_clones]), keep.rownames = "cnv_window")
  cnv_long <- melt(cnv_dt, id.vars = "cnv_window", variable.name = "group", value.name = "cnv_state")
  cnv_long[, group := as.character(group)]
  cnv_long[, group := gsub("\\.c([0-9]+)$", "-c\\1", group)] #correct column name changes

  #find window overlaps
  hits <- findOverlaps(cnv_summary, annot)
  overlap_map <- data.table(
    cnv_window = names(cnv_summary[hits@from]),
    met_window = names(annot[hits@to]))
  overlap_map[, pair_id := paste0(cnv_window, "::", met_window)]

  dt <- merge(met_long, overlap_map, by = "met_window")
  dt <- merge(cnv_long, dt, by = c("cnv_window", "group"))

  head(dt)
  dt[, (split_variables) := tstrsplit(group, "_", fixed = TRUE)]
  filtered_dt <- dt[, if(uniqueN(group) >= 3) .SD, by = .(met_window)]

  filtered_dt[group_met, `:=`(global_mcg = i.global_mcg,cg_cov= i.cg_cov,ploidy=i.ploidy), on = "group"]


  print("Factorizing named factor_variable input argument...")
  #enforce factorize values for Group (so HBCA is baseline)
  filtered_dt[, Group := relevel(factor(Group), ref = "HBCA")]

  print("Asserting named numeric_variables are numeric and scaling...")
  #enforce numeric values for numeric_variables input default: numeric_variables=c("Age","cg_cov","global_mcg"),
  #note also scale numeric variable, for model fitting
  for (var in numeric_variables) {
    if (var %in% names(filtered_dt) & !(var %in% c("ploidy","cnv_state"))) {
        raw_numeric <- as.numeric(as.character(filtered_dt[[var]]))
        filtered_dt[, (var) := as.numeric(scale(raw_numeric))]}}

  unique_windows <- unique(filtered_dt$met_window)
  window_chunks <- split(unique_windows, cut(seq_along(unique_windows), num_cores, labels = FALSE))

  # Generate the regression formula string based on model_variables parameter
  #can add global_mcg as variable as well

  active_covariates <- c("cnv_state","ploidy")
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
  print("Running fastglm with firth correction and binomial family...")

  raw_results_list <- mclapply(names(window_chunks), function(chunk_id) {
    target_windows <- window_chunks[[chunk_id]]
    sub_chunk_dt <- filtered_dt[met_window %in% target_windows]
    chunk_results <- sub_chunk_dt[, {
      res <- tryCatch({
       X <- model.matrix(model_formula, data = .SD)
      y <- cbind(.SD$c, .SD$t)
        fit <- fastglm::fastglm(x = X, y = y, family = binomial(), method = 0, intercept = FALSE, maxit=50, firth = FALSE)
        est_coefs <-  fit$coefficients
        est_se  <-  fit$se
        calc_z  <-  est_coefs / est_se
        calc_p  <-  2 * pnorm(-abs(calc_z))
        list(
          term  = colnames(X),
          estimate  = est_coefs,
          std.error = est_se,
          statistic = calc_z,
          p.value = calc_p
        )
      }, error = function(e) NULL)

      if (is.null(res)) {
        list(term = character(), estimate = numeric(), std.error = numeric(), statistic = numeric(), p.value = numeric())
      } else {
        res
      }
    }, by = .(pair_id)]
    return(chunk_results)
  }, mc.cores = num_cores)

  print(paste(Sys.time(), "| Merging results..."))
  lm_results <- rbindlist(raw_results_list, idcol = "met_window")
  lm_results[, 1 := NULL]
  lm_results <- lm_results[term != "(Intercept)"]
  lm_results[, adj_p_value := p.adjust(p.value, method = "BH"), by = term]
  lm_results[, sig := ifelse(p.value < 0.05, "sig", "notsig")]
  lm_results[, met_direction := ifelse(estimate > 0, "positive", "negative")]
  lm_results <- lm_results %>%
    separate_wider_delim(
      cols = pair_id,
      delim = "::",
      names = c("dna_window", "met_window"),cols_remove=FALSE)

  print("Returning significant results...")
  sig_results <- lm_results %>% filter(sig=="sig") %>% filter(abs(estimate)<8)
  #remove terms where the model failed to converge based on colinearity or missing data in windows

  saveRDS(sig_results,paste0(outdir,"/","cnv.glm.dmr.rds"))

  #annotate windows

  #convert dmr into list of granges for overlap with RNA markers
  dmr_list_split <-sig_results %>%
    as.data.frame() %>% 
    mutate(genomic_coord = str_replace(met_window, "^([^_]+)_([^_]+)_(.*)$", "\\1:\\2-\\3")) %>%
    split(sig_results$term)

  dmr_objects_list <- lapply(dmr_list_split, function(sub_df) {
    GRanges(
      seqnames = sub_df$genomic_coord,
      pair_id=sub_df$pair_id,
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
  return(sub_df)}) %>% 
  GRangesList()
names(annotated_dmr) <- names(dmr_objects_list)

saveRDS(annotated_dmr,paste0(outdir,"/","cnv.glm.dmr.annotated.rds"))

```


Annotate DMRs across CNVs with annotated genes

```R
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

annotate_dmrs<-function(dmr=dmr,
                        prefix="celltype_v_rest",
                        output_folder=output_plots_folder){

  hg38_lengths <- seqlengths(Seqinfo(genome = "hg38"))
  dmr<-GRanges(dmr)
  seqinfo(dmr) <- Seqinfo(
    seqnames = levels(seqnames(dmr)),
    seqlengths = hg38_lengths[levels(seqnames(dmr))],
    isCircular = rep(FALSE,length(levels(seqnames(dmr)))),
    genome = "hg38")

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


    #annotate regions of dmrs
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

annotated_dmr<-readRDS(paste0(outdir,"/","cnv.glm.dmr.annotated.rds"))

genes_of_interest<-c('BCAS2', 'DENND2C', 'AMPD1', 'NRAS', 'CSDE1', 'MCL1', 'SHC1', 'CKS1B', 'AKT3', 'SMYD3', 'GATA3', 'PTEN', 'FGFR2', 'CCND1', 'PAK1', 'KDM5A', 'CDKN1B', 'KRAS', 'CDK4', 'MDM2', 'ANKS1B', 'MPHOSPH8', 'BRCA2', 'RB1', 'FOXA1', 'AKT1', 'LTK', 'IGF1R', 'PLA2G10', 'WWOX', 'TP53', 'MAP2K4', 'ASIC2', 'CCL2', 'STARD3', 'ERBB2', 'GRB7', 'BRCA1', 'TUBD1', 'RPS6KB1', 'PPM1D', 'FOXK2', 'STK11', 'CCNE1', 'LRP1B', 'YWHAB', 'NCOA3', 'ZNF217', 'AURKA', 'PTK6', 'NF2', 'MST1R', 'FHIT', 'RUVBL1', 'PIK3CA', 'FGFR3', 'PDGFRA', 'COX18', 'FAT1', 'FGFR4', 'DUSP22', 'IRF4', 'EXOC2', 'HUS1B', 'NEDD9', 'PHF3', 'EGFR', 'INTS4', 'CDK6', 'MLL3','KMT2C', 'CSMD1', 'PPP2R2A', 'ZNF703', 'LSM1', 'BAG4', 'FGFR1', 'C8orf4', 'MTDH', 'MYC', 'PARP10', 'PTPRD', 'CDKN2A', 'CDKN2B')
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


for(term in c("ploidy","cnv_state","GroupDCIS","GroupSynchronous","GroupIDC","Age")){
  cnv_dmr<-annotated_dmr[[term]]

  top_labels=cnv_dmr %>% as.data.frame() %>%
            dplyr::filter(distance_to_gene<5000) %>% 
            dplyr::group_by(nearest_gene_name) %>% 
            dplyr::slice_max(abs(estimate),n=1)%>% 
            dplyr::filter(nearest_gene_name %in% genes_of_interest) %>%
            ungroup() %>%
            dplyr::select(pair_id,nearest_gene_name) %>% 
            dplyr::rename(label='nearest_gene_name')

  cnv_dmr<-cnv_dmr %>% 
              as.data.frame() %>% 
              dplyr::left_join(top_labels, by = "pair_id") %>% 
              dplyr::left_join(cancer_ref, by = "nearest_gene_name") %>%
              mutate(log_q = -log10(adj_p_value)) %>% filter(adj_p_value<0.05)

  n_neg<-annotated_dmr[[term]] %>% 
          as.data.frame() %>% 
          dplyr::filter(met_direction=="negative") %>% 
          dplyr::filter(adj_p_value<0.05) %>% 
          nrow()

   n_pos<-annotated_dmr[[term]] %>% 
          as.data.frame() %>% 
          dplyr::filter(met_direction=="positive") %>% 
          dplyr::filter(adj_p_value<0.05) %>% 
          nrow()
  plt <- cnv_dmr %>%
    ggplot(aes(x = estimate, y = log_q, color = met_direction,label=label)) +
      geom_point(alpha = 0.6, size = 1,shape = 16) +
      
      # Left Header: Anticorrelated count (Left-aligned at the negative edge)
      annotate("text", x = -text_x_margin, y = text_y_position, 
               label = paste0("Anticorrelated\n(n = ", n_neg, ")"), 
               color = "#acadd7", fontface = "bold", size = 3.5, hjust = 0) +
      
      # Right Header: Correlated count (Right-aligned at the positive edge)
      annotate("text", x = text_x_margin, y = text_y_position, 
               label = paste0("Correlated\n(n = ", n_pos, ")"), 
               color = "#f7a8a9", fontface = "bold", size = 3.5, hjust = 1) +
      
      geom_label_repel(max.overlaps=Inf,size=2,color="black",box.padding = unit(0.5, "lines"),point.padding = unit(0.3, "lines"))+
      scale_color_manual(values = c("positive" = "#f7a8a9", "negative" = "#acadd7")) +
      theme_bw() + ylim(c(0,20))+
      labs(
        title = paste0("DNA Methylation changes in response to ",term," changes"),
        x = paste0("Log-Odds Estimate (Effect Size per ",term," increase)"),
        y = "-Log10 (Q Value)",
        color = "Direction")
  ggsave(plt,file=paste0(outdir,"/","cnv.",term,".dmr.volcano.pdf"),width = 8, height = 7)


  met_genes<-annotated_dmr[[term]] %>% 
          as.data.frame() %>%
          dplyr::filter(adj_p_value<0.05) %>% 
          dplyr::filter(distance_to_gene<2000) 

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

  pdf(file=paste0(outdir,"/","cnv.",term,".dmr.oncogene_tsg_fgsea.pdf"))
  print(plotGseaTable(pathways, ranks, fgseaRes, gseaParam=0.5))
  dev.off()

  met_genes<-annotated_dmr[[term]] %>% 
          as.data.frame() %>%
          dplyr::filter(adj_p_value<0.05) %>% 
          dplyr::filter(distance_to_gene<2000) 

  gsea_across_sets(obj, 
                      lm_results=met_genes,
                      sample_name="all_aneuploid", 
                      prefix=term,
                      output_gsea_directory=outdir)


  met_genes<-annotated_dmr[[term]] %>% 
          as.data.frame() %>%
          dplyr::filter(adj_p_value<0.05) #no gene enrichment here

  annotate_dmrs(dmr=met_genes,
                  prefix=paste0(term,".met_cnv_corr"),
                  output_folder=outdir)
}


#also just pull some sites for labelling heatmap
term="ploidy"

```
annotated_dmr %>% as.data.frame() %>% filter(adj_p_value<0.05) %>% group_by(term,met_direction) %>% tally() %>% as.data.frame()

#what about instead we look at local effects of cnvs on methylation?
#what about groupwise hypomethylation?
annotated_dmr %>% 
as.data.frame() %>% 
filter(adj_p_value<0.05) %>% 
filter(term=="GroupIDC") %>% 
filter(met_direction=="negative") %>%
filter(distance_to_gene<5000) %>% arrange(desc(abs(estimate))) %>% 
select(nearest_gene_name) %>% unlist() %>% paste(collapse=",")

%>% group_by(term,met_direction) %>% tally()


saveRDS(cnv_dmr,paste0(outdir,"/","cnv.glm.dmr.annotated.rds"))

cnv_dmr %>% filter(adj_p_value<0.05) %>% 
    filter(met_direction=="positive") %>% filter(distance_to_gene<500) %>%
    slice_min(abs(adj_p_value),n=100) %>% 
    select(nearest_gene_name)%>% unlist() %>% paste(collapse=",")


cnv_dmr %>% filter(adj_p_value<0.05) %>% 
    filter(met_direction=="negative") %>% filter(distance_to_gene<500) %>%
    slice_min(abs(adj_p_value),n=100) %>% 
    select(nearest_gene_name)%>% unlist() %>% paste(collapse=",")
```

GSEA enrichment

```R



cnv_dmr<-

term="ploidy"


#modified gsea for lm results, using estimate column for gene rankings



Annotate CNV-pos and neg correlated methylation sites by genomic positions
```r

cnv_dmr<-readRDS(file=paste0(outdir,"/","cnv.glm.dmr.annotated.rds"))




```