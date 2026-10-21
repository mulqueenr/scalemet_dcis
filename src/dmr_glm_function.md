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
library(pbapply) 
pboptions(type = "txt")


#function for dmr analysis

#input amethyst object with h5 files stored in metadata column
obj

#input windows
  #split cnv windows into 5kb steps for methylation analysis
  windows_5kb <- tile(cnv_summary, width = 5000)
  annot=unlist(windows_5kb)
  names(annot)<-paste(seqnames(annot),start(annot),end(annot),sep="_")
  annot_dt <- data.table(
    window_id = names(annot),
    chr       = as.character(seqnames(annot)),
    w_start   = start(annot),
    w_end     = end(annot)
  )
  setkey(annot_dt, chr, w_start, w_end)


#input metadata columns to use as latent variables
var_list=c("cnv_clonename_500kb","batch","method")

#filtered metadata to just cells wanted
meta<-obj@metadata %>% 
        filter(subclustering_celltype=="cancer") %>% 
        filter(cnv_clonename_500kb!="NA") %>% 
        filter(!is.na(cnv_clonename_500kb)) %>% 
        filter(!grepl(cnv_clonename_500kb,pattern="diploid"))
meta$clone<-unlist(lapply(1:nrow(meta), function(i) paste(meta[i,c(var_list)],collapse="_")))

#list of groups from metadata
group=meta$clone

dmr_per_group<-function(obj=obj,windows=annot_db,variables=var_list,meta_df=meta,group=group,num_cores=200,min_cov_per_window=5){
  setDT(meta_df)
  meta_df[, group := unlist(lapply(1:nrow(meta_df), function(i) paste(meta_df[i, ..variables], collapse = "_")))]
  
  meta_by_h5 <- split(rownames(meta_df), meta[rownames(meta_df), "h5_path"])

  print("Calculating methylation per window for each cell, then merge by grouping...")

  #make a lookup table of the data.table style annot
  cell_group_map <- data.table(cellid = rownames(meta), group  = group)
  setkey(cell_group_map, cellid)

  #read in each cell in the clone metadata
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

 group_summary_dt <- merge(out_met, cell_group_map, by = "cellid", all.x = TRUE)
  group_summary_dt <- group_summary_dt[, .(
    t = sum(t, na.rm = TRUE),
    c = sum(c, na.rm = TRUE)
  ), by = .(met_window = window_id, group)]

  group_summary_dt <- group_summary_dt[(c + t) >= min_cov_per_window]

  group_met <- meta_df[, .(global_mcg = mean(mcg_pct, na.rm = TRUE)), by = .(group)]
  setkey(group_met, group)
  setkey(group_summary_dt, group)
  
  master_dt <- group_met[group_summary_dt]
  master_dt[, (variables) := tstrsplit(group, "_", fixed = TRUE)]

filtered_dt <- master_dt[, if(uniqueN(group) >= 3) .SD, by = .(met_window)]
 
 filtered_dt[, core_chunk := (.GRP %% num_cores) + 1, by = .(met_window)]
  chunk_list <- split(filtered_dt, by = "core_chunk")
    pboptions(type = "txt")
  
  # Generate the regression formula string based on variables parameter
  formula_str <- paste("cbind(c, t) ~ global_mcg +", paste(variables, collapse = " + "))
  glm_formula <- as.formula(formula_str)

  raw_results <- pblapply(chunk_list, function(chunk_df) {
    setkey(chunk_df, met_window)
    chunk_df[, {
      fit <- tryCatch({
        glm(glm_formula, data = .SD, family = "binomial")
      }, error = function(e) NULL)
      
      if (is.null(fit)) list() else as.list(broom::tidy(fit))
    }, by = .(met_window)]
  }, cl = num_cores)

  lm_results <- rbindlist(raw_results)
  lm_results <- lm_results[term != "(Intercept)"]
  lm_results[, adj_p_value := p.adjust(p.value, method = "BH"), by = term]
  lm_results[, sig := ifelse(adj_p_value < 0.05, "sig", "notsig")]
  lm_results[, met_direction := ifelse(estimate > 0, "positive", "negative")]
  return(lm_results)
}




