
Running differential methylation across cell types (one v all strategy)

Running DMR comparisons across different sets.

Celltype comparisons
1. Cell type vs rest (all cells)
2. Cell type vs rest (HBCA only)

Clonal comparisons
4. Clone vs lumhr (per clone, for clones > 30 cells)
5. Cancer vs lumhr (per sample, sum of clones > 30 cells)

Group comparisons
6. Endothelial (HBCA) vs TEC (dcis, synch, idc)
7. Fibroblast (HBCA) vs CAF (dcis, synch, idc)
8. Macrophage (HBCA) vs TAM (dcis, synch, idc)

Running a GLM via fastglm without Firth correction (in case we get fully unmet of fully met windows) per cell type.
Running on 1000bp windows across the genome.
Data is summarized by groups of Sample+all listed variables to be run as replicates
Adding "Group","method","Age" as variables, with HBCA in group as the reference.
Also adding cg_cov as a variable, 
calculating global_mcg, but not using that, since i think it is a biologically relevant source of DMRs.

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
task_cpus=300
project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="4_dmr"
wd=paste(sep="/",project_data_directory,processing_folder)
outdir=paste0(wd,"/","glm_results")

system(paste0("mkdir -p ",wd))
system(paste0("mkdir -p ",outdir))
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")

gtf<-import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf_markers<- gtf %>% as.data.frame() %>% filter(type=="gene") %>% filter(gene_type=="protein_coding") 
gtf_markers<-gtf_markers %>% GRanges()

cgisland<-import("/data/rmulqueen/projects/scalebio_dcis/ref/cpgIslandExt.bed")


```


Perform RNA comparison set generation
Running one v rest and one v all for each cell type/group


```r

rna<-subset(rna,coarse_celltype!="suspected_doublet")
rna$celltype_group<-paste(rna$coarse_celltype,rna$Group,sep="_")
table(rna$celltype_group)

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
    if (ct == "cancer" && g == "HBCA") next     # Skip cancer cell type for HBCA since it has 0 cells
    target_ident <- paste(ct, g, sep = "_")
    other_groups <- groups[groups != g]
    if (ct == "cancer") other_groups <- other_groups[other_groups != "HBCA"] # Drop empty pool
    reference_idents <- paste(ct, other_groups, sep = "_")
    if (!target_ident %in% unique(Idents(rna))) next
    tryCatch({
      markers <- FindMarkers(
        object = rna,
        ident.1 = target_ident,
        ident.2 = reference_idents,
        latent.vars = covariates,
        assay = "RNA",
        test.use = "LR" # using LR to match met statistics 
      )
      markers$comparison<-"one_v_rest"
      markers$group_1<-target_ident
      markers$group_2<-"rest"
      write.table(markers, file = paste0(outdir,"/","markers_one_vs_rest","/",target_ident,".one_v_rest.de.tsv"),
                  sep = "\t", quote = FALSE, col.names = NA)
    }, error = function(e) { message(sprintf("Error processing %s %s: %s", ct, g, e$message)) })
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
    tryCatch({
      markers <- FindMarkers(
        object = rna,
        ident.1 = ident1,
        ident.2 = ident2,
        latent.vars = covariates,
        assay = "RNA",
        test.use = "LR"
      )
      markers$comparison<-"one_v_one"
      markers$group_1<-ident1
      markers$group_2<-ident2
      write.table(markers, file = paste0(outdir,"/","markers_one_vs_one","/",ident1,".",ident2,".one_v_one.de.tsv"),
                  sep = "\t", quote = FALSE, col.names = NA)
    }, error = function(e) { message(sprintf("Error processing %s %s: %s", ct, g, e$message)) })
  }
}




# 1. across cell types
comparison_generator_across_celltypes<-function(i){
    #1. One vs rest
    comparisons_one_v_rest <-  data.frame(
        name=paste0(i,"_v_rest"),
        A=paste(sample_comparisons[grep(sample_comparisons,pattern=i)],collapse=","),
        B=paste(sample_comparisons[grep(sample_comparisons,invert=T,pattern=i)],collapse=","))
    
    #2. One vs one (at cell type level across groups)
    comparisons_one_v_one <-do.call("rbind",lapply(celltypes,function(k){
          if(i!=k){
            data.frame(name=paste0(i,"_v_",k),
              A=paste(sample_comparisons[grep(sample_comparisons,pattern=i)],collapse=","),
              B=paste(sample_comparisons[grep(sample_comparisons,pattern=k)],collapse=","))
              }else{
              data.frame(name=NA,A=NA,B=NA)}}))

    comparisons_sample <- do.call("rbind",list(
                                            comparisons_one_v_rest,
                                            comparisons_one_v_one))
    return(comparisons_sample)
}


```
#function for dmr analysis

#input amethyst object with h5 files stored in metadata column
str(obj)

#input windows for DMR analysis

#split cnv windows into 5kb steps for methylation analysis
chr_length<-read.table("/data/rmulqueen/projects/scalebio_dcis/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/star/chrNameLength.txt")
colnames(chr_length)<-c("chr","end")
chr_length$start<-1
chr_length<-chr_length[chr_length$chr %in%  paste0("chr",c(1:22,"X")),]
chr_length$chr<-factor(chr_length$chr,levels=paste0("chr",c(1:22,"X")))
chr_length<-chr_length[order(chr_length$chr),]
chr_length<-GRanges(
                seqnames=paste0("chr",c(1:22,"X")),
                ranges=IRanges(chr_length$start,chr_length$end),
                seqlengths=setNames(nm=chr_length$chr,chr_length$end))

annot<-unlist(tile(GRanges(chr_length),width=1000))
names(annot)<-paste(seqnames(annot),start(annot),end(annot),sep="_")
#annot<-annot[1:10000,] #test set of windows
annot_dt <- data.table(
  window_id = names(annot),
  chr       = as.character(seqnames(annot)),
  w_start   = start(annot),
  w_end     = end(annot))
setkey(annot_dt, chr, w_start, w_end)


dmr_per_group<-function(obj=obj,
                windows=annot_dt, #data table formatted windows
                split_variables=c("Group","batch","method","Age","Sample"), #requires sample listed to split data, running on pseudobulked sample
                model_variables=c("Group","batch","method","Age"), #variables input to glm model
                factor_variables=c("Group"="HBCA"), #ensure factor variables have appropriate ref
                numeric_variables=c("Age","cg_cov","global_mcg"), #ensure variables are numeric on input
                meta_df=meta, #filtered metadata 
                cg_cov_variable=TRUE, #add cg_cov summary to glm (autocomputed)
                global_mcg_variable=FALSE, #add global_mcg summary to glm (autocomputed)
                num_cores=100,
                min_cov_per_window=20){
  setDT(meta_df)
  meta_df[, group := do.call(paste, c(mget(split_variables), sep = "_"))]

  group_met <- meta_df[, .(global_mcg = mean(mcg_pct, na.rm = TRUE),cg_cov=sum(cg_cov,na.rm=T)), by = .(group)]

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
  head(group_summary_dt)
  dt <- group_met[group_summary_dt]
  dt[, (split_variables) := tstrsplit(group, "_", fixed = TRUE)]
  filtered_dt <- dt[, if(uniqueN(Group) >= 2) .SD, by = .(met_window)]

  print("Factorizing named factor_variable input argument...")

  #enforce factorize values for Group (so HBCA is baseline)
  for (var_name in names(factor_variables)) {
      ref_level <- factor_variables[var_name]
      if (var_name %in% names(filtered_dt)) {
        filtered_dt[, (var_name) := relevel(factor(get(var_name)), ref = ref_level)]
    }
  }
    print("Asserting named numeric_variables are numeric...")

  #enforce numeric values for numeric_variables input default: numeric_variables=c("Age","cg_cov","global_mcg"),
  #note also scale numeric variable, for model fitting
  for (var in numeric_variables) {
    if (var %in% names(filtered_dt)) {
        raw_numeric <- as.numeric(as.character(filtered_dt[[var]]))
        filtered_dt[, (var) := as.numeric(scale(raw_numeric))]}}

  unique_windows <- unique(filtered_dt$met_window)
  window_chunks <- split(unique_windows, cut(seq_along(unique_windows), num_cores, labels = FALSE))
  print(paste("Running GLM on ",as.character(length(unique_windows)),"unique windows."))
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
  print("Running fastglm without firth correction and binomial family...")

  raw_results_list <- mclapply(names(window_chunks), function(chunk_id) {
    target_windows <- window_chunks[[chunk_id]]
    sub_chunk_dt <- filtered_dt[met_window %in% target_windows]
    chunk_results <- sub_chunk_dt[, {
      current_window <- as.character(.BY$met_window)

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
    }, by = .(met_window)]
    return(chunk_results)
  }, mc.cores = num_cores)
  print(paste(Sys.time(), "| Merging results..."))
  lm_results <- rbindlist(raw_results_list) 
  lm_results <- lm_results[term != "(Intercept)"]
  lm_results <- lm_results[!is.na(statistic) & is.finite(estimate)]
  lm_results <- lm_results[abs(estimate) < 6 & std.error < 5]
  lm_results[, adj_p_value := p.adjust(p.value, method = "BH"), by = term]
  lm_results[, sig := ifelse(adj_p_value < 0.05, "sig", "notsig")]
  lm_results[, met_direction := ifelse(estimate > 0, "positive", "negative")]
  print("Returning at least nominally significant results...")
  lm_results <- lm_results[p.value < 0.05,]
  return(lm_results)
}



```
Running DMRs per celltype based on group, batch method age and cg_cov

```R
#filtered metadata to just cells wanted
#make sure no underscores since we use that to concatenate groups in data.table
model_list=c("Group","method") #maybe include batch and age in this? but i think those have confounding design with group and sample
split_list=c("Group","method","Sample")

celltypes_list<-c("tcell","endothelial","myeloid","fibroblast","bcell","basal","pericyte","lumsec")
celltypes_list<-c("bcell","basal","pericyte","lumsec")

lapply(celltypes_list, function(celltype_in) {
  print(paste("Running...",celltype_in))
  meta<-obj@metadata %>% 
          as.data.frame() %>% 
          dplyr::mutate(Group=factor(Group,levels=c("HBCA","DCIS","Synchronous","IDC"))) %>%
          dplyr::mutate(Sample=gsub(pattern="_",repl="-",Sample)) %>%
          dplyr::filter(celltype==celltype_in)

  meta %>% 
    select(all_of(split_list)) %>% 
    skim()

  #run rna 
  rna_sub<-subset(rna,coarse_celltype==celltype_in)
  Idents(rna_sub)<-rna_sub$Group
  groups_to_test <- c("DCIS", "Synchronous", "IDC")
  hbca_de_list <- do.call("rbind",lapply(groups_to_test, function(target_group) {
    print(paste("Finding DE genes for...",target_group))
    markers <- FindMarkers(
      object    = rna_sub,
      ident.1   = target_group,
      ident.2   = "HBCA",
      assay     = "RNA",
      slot      = "data",
      test.use  = "wilcox",
      min.pct   = 0.10,
      logfc.threshold = 0.10,
      only.pos=FALSE)
      markers$ident.1=target_group
      markers$ident.2="HBCA"
      markers$gene<-row.names(markers)
      return(markers)}))
  saveRDS(hbca_de_list,paste0(outdir,"/",celltype_in,".rna_markers.group.rds"))

  dmr<-dmr_per_group(obj=obj,
                  windows=annot_dt,
                  split_variables=split_list, 
                  model_variables=model_list, 
                  factor_variables=c("Group"="HBCA"), 
                  numeric_variables=c("Age","cg_cov"), 
                  meta_df=meta,
                  cg_cov_variable=TRUE,
                  global_mcg_variable=FALSE,
                  num_cores=100,
                  min_cov_per_window=20)
  saveRDS(dmr,paste0(outdir,"/",celltype_in,".glm.dmr.rds"))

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
    return(sub_df)}) %>% 
    GRangesList()
  names(annotated_dmr) <- names(dmr_objects_list)
  saveRDS(annotated_dmr,paste0(outdir,"/",celltype_in,".glm.dmr.annotated.rds"))
})

library(purrr)

dmr_summary <- map_dfr(celltypes_list, function(celltype_in) {
  file_path <- paste0(outdir, "/", celltype_in, ".glm.dmr.annotated.rds")
  if (file.exists(file_path)) {
    annotated_dmr <- readRDS(file_path)
    df <- as.data.frame(annotated_dmr) %>%
      mutate(celltype = celltype_in) %>%
      filter(term %in% c("GroupDCIS", "GroupSynchronous", "GroupIDC")) %>% filter(adj_p_value<0.05)
  } else {NULL}
})

estimate_distributions <- dmr_summary %>%
  group_by(celltype, term) %>%
  summarise(
    min    = min(estimate),
    q25    = quantile(estimate, 0.25),
    median = median(estimate),
    mean   = mean(estimate),
    q75    = quantile(estimate, 0.75),
    max    = max(estimate),
    total_count = n(),
    .groups = "drop") 

dmr_summary <- dmr_summary %>%  %>% filter(adj_p_value<0.05)
summary(dmr_summary$estimate)

plot_dat<- dmr_summary %>% group_by(celltype, term, met_direction) %>%
  summarise(dmr_count = n(), .groups = "drop") %>%
  mutate(
    term = factor(term, levels = c("GroupDCIS", "GroupSynchronous", "GroupIDC"),labels = c("DCIS", "Synchronous", "IDC")),
    met_direction = factor(met_direction, levels = c("positive", "negative"),labels = c("Hypermethylated", "Hypomethylated")))

plt<-ggplot(plot_dat, aes(x = term, y = dmr_count, fill = met_direction)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  facet_wrap(~ celltype, scales = "free_y") + # Use free_y if celltype abundances vary drastically
  scale_fill_manual(values = c("Hypermethylated" = "#d73027", "Hypomethylated" = "#4575b4")) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_blank(),
    legend.position = "top"
  ) +
  labs(
    title = "DMR Counts Across Disease Groups by Cell Type",
    subtitle = "Relative to healthy reference baseline (HBCA)",
    x = "Disease Group",
    y = "Number of DMRs",
    fill = "Methylation Direction"
  )
ggsave(plt,file=paste0(outdir,"/","dmr_celltype_summarycounts.pdf"))

```

# Plot genes

```R

plot_gene_met<-function(celltype="basal",
                        gene_input="GNAS",
                        bp_added=5000,
                        winsize=500,
                        dmr_in=annotated_dmr,
                        de=de,
                        meta_df=meta,
                        split_variables="Group",
                        num_cores=50){
  #generate 500bp tiles of methylation per gene
    annot<-gtf_markers %>% 
      as.data.frame() %>% 
      dplyr::filter(gene_name==gene_input) %>% 
      slice(1) %>% 
      GRanges()

    annot<- trim(annot + bp_added)
    outsize=as.character(width(annot))
    annot<-unlist(tile(annot,width=winsize))
    print(paste("Generated",as.character(length(annot)),"windows at",as.character(winsize),"bp","spanning",outsize,"bp"))

    names(annot)<-paste(seqnames(annot),start(annot),end(annot),sep="_")
      annot_dt <- data.table(
        window_id = names(annot),
        chr       = as.character(seqnames(annot)),
        w_start   = start(annot),
        w_end     = end(annot))
      setkey(annot_dt, chr, w_start, w_end)

  #set up metadata methylation summary
  setDT(meta_df)
    meta_df[, group := do.call(paste, c(mget(split_variables), sep = "_"))]
    group_met <- meta_df[, .(global_mcg = mean(mcg_pct, na.rm = TRUE),cg_cov=sum(cg_cov,na.rm=T),cell_count=.N), by = .(group)]
    setkey(group_met, group)

  #calculate methylation data from h5 files
    meta_by_h5 <- split(meta_df$cellid, meta_df$h5_path)

    print("Calculating methylation per window for each cell, then merge by grouping...")

    #make a lookup table of the data.table style annot
    cell_group_map <- data.table(cellid = meta_df$cellid, group = meta_df$group)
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
        overlaps <- foverlaps(cell_dt, annot_dt, 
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
    setorder(dt, met_window, window_start)
    dt[, Group := factor(Group, levels = c("HBCA", "DCIS", "Synchronous", "IDC"))]
    global_avg_met <- mean(dt$percent_met, na.rm = TRUE)

  #calculate RNA expression per group
    rna_sub<-subset(rna,coarse_celltype==celltype)
    rna_sub <- FetchData(rna, vars = c(gene_input, "Group","coarse_celltype"), layer = "data") %>% 
                filter(coarse_celltype==celltype) %>% 
                as.data.table() 
    setnames(rna_sub, gene_input, "expression")
    rna_sub[, expression := as.numeric(scale(expression))]
    rna_sub[, Group := factor(Group, levels = c("HBCA", "DCIS", "Synchronous", "IDC"))]
    rna_sub[expression > 3, expression := 3]

  #Plot tracks
  plot_xmin <- min(dt$window_start)
  plot_xmax <- max(dt$window_start)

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
                              start <= plot_xmax & 
                              end >= plot_xmin]


      #calculate DMR overlaps per group
      dmr_dt <- as.data.table(dmr_in)
      dmr_dt[, Group := gsub("Group", "", term)]
      overlapping_dmrs <- dmr_dt[seqnames == gene_chr & 
                                  start <= plot_xmax & 
                                  end >= plot_xmin & 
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
                      coord_cartesian(xlim = c(min(dt$window_start), max(dt$window_start))) + 
                      scale_y_continuous(limits = c(0, 2)) +
                      scale_x_continuous(labels = scales::label_number(scale = 1e-6, suffix = "M", accuracy = 0.01)) +
                      labs(x = paste0(gene_input,"\nGenomic Coordinates (chr2)")) +
                      theme_void() + 
                      theme(
                        plot.margin = margin(t = 0, r = 5, b = 5, l = 5),
                        axis.text.x = element_text(color = "black", size = 11, margin = margin(t = 5)),
                        axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 10)))
                        

  plt_cgi<-ggplot() +
            geom_rect(data = overlapping_cgis,
                      aes(xmin = start, xmax = end, ymin = 0.6, ymax = 1.4),
                      fill = "green", color = NA, linewidth = 0) +
            coord_cartesian(xlim = c(min(dt$window_start), max(dt$window_start))) + 
            scale_y_continuous(limits = c(0.2, 2.2)) +
            theme_void() +
            theme(plot.margin = margin(t = 2, r = 5, b = 2, l = 5))

  plt_met<-ggplot(dt, aes(x = window_start, y = percent_met-global_avg_met, fill = Group)) +
              geom_col(linewidth=0,width = 499) + 
              facet_wrap(~Group,ncol=1) + 
              scale_fill_manual(values = c("HBCA" = "#2b8cbe", "DCIS" = "#feb24c", 
                                            "Synchronous" = "#f03b20", "IDC" = "#980043")) +
              labs(title = paste(gene_input),
                x = paste("Genomic Coordinates (", tstrsplit(dt$met_window[1], "_")[[1]], ")", sep=""),
                y = "Methylation Percentage (%)") +
              theme_minimal(base_size = 14) +
              theme(panel.grid.minor = element_blank(),
                    axis.title.x = element_blank(), 
                    axis.text.x = element_blank(),
                    legend.position = "none", 
                    title = element_blank()) 
  if (nrow(overlapping_dmrs) > 0) {
    built_plot <- ggplot_build(plt_met) #extract height of plt_met
    plt_met <- plt_met + 
      geom_rect(data = overlapping_dmrs, 
                aes(xmin = start, xmax = end, 
                    ymin = built_plot$layout$panel_params[[1]]$y.range[1], ymax = built_plot$layout$panel_params[[1]]$y.range[2], 
                    fill = met_direction, 
                    x = NULL, y = NULL), linewidth = 1, inherit.aes = FALSE, alpha = 0.5) +
      scale_fill_manual(values = c("HBCA" = "#2b8cbe", "DCIS" = "#feb24c", "Synchronous" = "#f03b20", "IDC" = "#980043",
      "positive" = "#d73027", "negative" = "#4575b4"))}

  plt_rna_violin <- ggplot(rna_sub, aes(x = expression, y = Group, fill = Group)) +
    geom_violin(scale = "width", alpha = 0.8, show.legend = FALSE, color = NA) +
    geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA, show.legend = FALSE, coef = 0) +
    facet_wrap(~Group, ncol = 1, scales = "free_y") + 
    scale_fill_manual(values = c("HBCA" = "#2b8cbe", "DCIS" = "#feb24c", 
                                  "Synchronous" = "#f03b20", "IDC" = "#980043")) +
    labs(x = paste(gene_input, "Expression\n(Normalized Log2)")) +
    theme_minimal(base_size = 14) +
    theme(axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(), 
      axis.ticks.y = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_blank(),
      plot.margin = margin(t = 10, r = 10, b = 0, l = 5))

    left_panel <- plt_met / plt_cgi / plt_gene_track + plot_layout(heights = c(6, 0.8, 1.4))
    right_panel <- plt_rna_violin / plot_spacer() / plot_spacer() +plot_layout(heights = c(6, 0.8, 1.4))
    plt <- (left_panel | right_panel) + 
      plot_layout(widths = c(3.5, 1)) +
      plot_annotation(caption = paste(gene_input),theme = theme(plot.caption = element_text(size = 14, hjust = 0.4,margin = margin(t = 15))))

    ggsave(plt,file=paste0(outdir,"/","methylation_track.",celltype,".",gene_input,".pdf"),width=10)
}

celltype="basal"
annotated_dmr<-readRDS(paste0(outdir,"/",celltype,".glm.dmr.annotated.rds"))
de<-readRDS(paste0(outdir,"/",celltype,".rna_markers.group.rds"))

meta<-obj@metadata %>% 
        as.data.frame() %>% 
        dplyr::mutate(Group=factor(Group,levels=c("HBCA","DCIS","Synchronous","IDC"))) %>%
        dplyr::filter(celltype==celltype)
        
#picking genes
#for group overlap RNA and MET by gene
group_list=c("DCIS","Synchronous","IDC")
group=group_list[1]

#positive logfold means higher in group over HBCA
group_de<-de %>% 
      filter(ident.1==group &
        ident.2=="HBCA" &
        p_val_adj<0.05 & 
        avg_log2FC > 0) %>%
      rename_with(~ paste0("RNA_", .), all_of(c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")))

group_dmr_de <-annotated_dmr[[paste0("Group",group)]] %>% 
  as.data.frame() %>%
  filter(distance_to_gene<10000) %>% 
  filter(p.value<0.05) %>%
  mutate(gene=nearest_gene_name) %>% left_join(group_de,by="gene")

group_dmr_de %>% 
  filter(!is.na(RNA_p_val)) %>% 
  slice_min(n=50,order_by=estimate) %>% 
  select(gene) %>% 
  unlist() %>% 
  paste(collapse=",")

tec_genes<-c('RGCC', 'MMP2', 'INSR', 'HECW2', 'ESM1', 'MAP1B')
de %>% filter(gene %in% tec_genes)
group_dmr_de %>% filter(gene %in% tec_genes)

cab_genes<-c('FN1', 'TIMP1', 'IGFBP7', 'S100A2', 'CHI3L1', 'PMEPA1', 'CALML3', 'MMP7')
de %>% filter(gene %in% cab_genes)
group_dmr_de %>% filter(gene %in% cab_genes)

annotated_dmr %>% data.frame() %>% filter(term=="GroupIDC") %>% filter(distance_to_gene<10000)  %>% slice_min(n=30,order_by=estimate)


plot_gene_met(
  celltype="basal",
  gene_input="IGFBP7",
  bp_added=5000,
  winsize=500,
  dmr_in=annotated_dmr,
  de=de,
  meta_df=meta,
  split_variables="Group",
  num_cores=50)



#calculate total DMRs per cell type per group





```
Functions
```R
```

## Run 500bp windows per celltype/group and per clone and lumhr

### Run per celltype x group
Running at 500bp window sizes

```R
output_directory=paste0(wd,"/","dmr_celltype_group")
system(paste0("mkdir -p ",output_directory))

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

obj@metadata$celltype_group<-paste(obj@metadata$celltype,obj@metadata$Group,sep="_")

obj<-generate_bigwig(obj=obj,
                        suffix="dmr_celltype_group_500bp",
                        groupBy="celltype_group",
                        step=500,
                        outdir=getwd())
             
```
Rerun with sample specificity too for replicates in DMR analysis
```R
output_directory=paste0(wd,"/","dmr_celltype_group_sample_specific")
system(paste0("mkdir -p ",output_directory))

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

obj@metadata$celltype_group_sample<-paste(obj@metadata$celltype,obj@metadata$Group,obj@metadata$Sample,sep="_")

obj<-generate_bigwig(obj=obj,
                        suffix="dmr_celltype_group_500bp",
                        groupBy="celltype_group_sample",
                        step=500,
                        outdir=getwd())
             
```


## Run 500bp windows per celltype/group and per clone and lumhr

### Run per clone 
Running at 500bp window sizes
Only run on cancer and lumhr

#Rerun
```R

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

dat<-subsetObject(obj,cells=row.names(obj@metadata[obj@metadata$celltype %in% c("cancer","lumhr"),]))

#add in lumhr as a class to also act as baseline
dat@metadata[(dat@metadata$Group=="HBCA") & (dat@metadata$celltype=="lumhr"),]$cnv_clonename_500kb<-"HBCA_lumhr"

table(dat@metadata$cnv_clonename_500kb,dat@metadata$celltype)

#note that "diploid" clones will only be lumhr/cancer cells because of initial cell type filters
#"cancer" is defined 
dat<-subsetObject(dat,cells=row.names(dat@metadata[!(dat@metadata$cnv_clonename_500kb %in% c("NA")),]))

#REMOVED CLONE FILTER, BECAUSE THEY CAN STILL BE USEFUL AS MERGED SETS
#CAN FILTER FOR SMALLER COMPARISONS AS NEEDED
#require at least 50 cells for clones passing filter
#clones_passing_filter <-table(dat@metadata$cnv_clonename_500kb)[table#(dat@metadata$cnv_clonename_500kb)>50]
#note that bigwig output in the dropbox will still be 50 cell requirement (since its hard to tell otherwise)

table(dat@metadata$cnv_clonename_500kb)
#dat<-subsetObject(dat,cells=row.names(dat@metadata[dat@metadata$cnv_clonename_500kb %in% names#(clones_passing_filter),]))

dat<-generate_bigwig(obj=dat,
                        suffix="dmr_clones_500bp",
                        groupBy="cnv_clonename_500kb",
                        step=500,
                        outdir=getwd())

```


### Run a larger 5kb window for cnv correlation
Running at 5000bp window sizes
Only run on cancer and lumhr

#Rerun
```R

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

dat<-subsetObject(obj,cells=row.names(obj@metadata[obj@metadata$celltype %in% c("cancer","lumhr"),]))

#add in lumhr as a class to also act as baseline
dat@metadata[(dat@metadata$Group=="HBCA") & (dat@metadata$celltype=="lumhr"),]$cnv_clonename_500kb<-"HBCA_lumhr"

table(dat@metadata$cnv_clonename_500kb,dat@metadata$celltype)

#note that "diploid" clones will only be lumhr/cancer cells because of initial cell type filters
#"cancer" is defined 
dat<-subsetObject(dat,cells=row.names(dat@metadata[!(dat@metadata$cnv_clonename_500kb %in% c("NA")),]))

#REMOVED CLONE FILTER, BECAUSE THEY CAN STILL BE USEFUL AS MERGED SETS
#CAN FILTER FOR SMALLER COMPARISONS AS NEEDED
#require at least 50 cells for clones passing filter
#clones_passing_filter <-table(dat@metadata$cnv_clonename_500kb)[table#(dat@metadata$cnv_clonename_500kb)>50]
#note that bigwig output in the dropbox will still be 50 cell requirement (since its hard to tell otherwise)

table(dat@metadata$cnv_clonename_500kb)
#dat<-subsetObject(dat,cells=row.names(dat@metadata[dat@metadata$cnv_clonename_500kb %in% names#(clones_passing_filter),]))

dat<-generate_bigwig(obj=dat,
                        suffix="dmr_clones_5kbp",
                        groupBy="cnv_clonename_500kb",
                        step=5000,
                        outdir=getwd())

```

