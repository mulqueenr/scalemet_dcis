
Running differential methylation across cell types 

Running DMR comparisons across different sets.

Celltype comparisons
1. Cell type vs rest (all cells)
2. Cell type vs rest (HBCA only)

By Group comparisons
3. Celltype comparison one v one within group (i.e. DCIS fibroblast vs IDC fibroblast)
4. Celltype comparison one v rest within group (i.e. DCIS fioblast vs all other fibroblast)


```R

set.seed(111)
options(future.globals.maxSize= 500000*1024^2) #80gb limit for parallelizing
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
library(matrixStats)
library(sparseMatrixStats)
library(irlba)
library(rtracklayer)

project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
task_cpus=300
processing_folder="04_dmr"
wd=paste(sep="/",project_data_directory,processing_folder)
system(paste0("mkdir -p ",wd))
setwd(wd)

```
Functions
```R

#run DMR
testDMR <- function(sumMatrix, eachVsAll = TRUE, comparisons = NULL, nminTotal = 3,nminGroup = 3) {

  if (!eachVsAll && is.null(comparisons)) {
    stop("Please either specify eachVsAll = TRUE or provide a data frame of comparisons to make.")
  }

  # filter counts table
  data.table::setDT(sumMatrix)
  counts <- data.table::copy(sumMatrix)
  counts <- counts[rowSums(counts[, .SD, .SDcols = patterns("_c$|_t$")], na.rm = TRUE) >= nminTotal]

  # fast fisher's exact test developed by @zellerivo; see https://github.com/al2na/methylKit/issues/96
  fast.fisher <- function (
    cntg_table) {
    q <- cntg_table[1, 1]
    m <- cntg_table[1, 1] + cntg_table[2, 1]
    n <- cntg_table[1, 2] + cntg_table[2, 2]
    k <- cntg_table[1, 1] + cntg_table[1, 2]
    pval_right <- phyper(q = q, m = m, n = n, k = k, lower.tail = FALSE) +
      (0.5 * dhyper(q, m, n, k))
    pval_left <- phyper(q = q - 1, m = m, n = n, k = k, lower.tail = TRUE) +
      (0.5 * dhyper(q, m, n, k))
    return(ifelse(test = pval_right > pval_left, yes = pval_left *
                    2, no = pval_right * 2))
  }

  if (is.null(comparisons)) {
    # get unique groups
    groups <- as.list(sub("_c$", "", colnames(sumMatrix)[grep("_c$", colnames(sumMatrix))]))

    for (gr in groups) {
      m_c <- paste0(gr, "_c") # m = member
      m_t <- paste0(gr, "_t")

      nm_c <- setdiff(grep("_c$", colnames(counts), value = TRUE), m_c) # nm = nonmember
      nm_t <- setdiff(grep("_t$", colnames(counts), value = TRUE), m_t)

      counts <- counts[, `:=`(
        member_c = get(paste0(gr, "_c")),
        member_t = get(paste0(gr, "_t")),
        nonmember_c = rowSums(.SD[, mget(nm_c)]),
        nonmember_t = rowSums(.SD[, mget(nm_t)])
      )]

      # don't test where the minimum observations per group is not met
      counts <- counts[member_c + member_t <= nminGroup | nonmember_c + nonmember_t <= nminGroup, c("member_c", "member_t", "nonmember_c", "nonmember_t") := .(NA, NA, NA, NA)]

      # apply fast fishers exact test
      counts <- counts[, paste0(gr, "_all_pval") := apply(.SD, 1, function(x) fast.fisher(matrix(x, nrow = 2, byrow = TRUE))), .SDcols = c("member_c", "member_t", "nonmember_c", "nonmember_t")]
      counts <- counts[, paste0(gr, "_all_logFC") := round(log2((member_c / (member_c + member_t)) / (nonmember_c / (nonmember_c + nonmember_t))), 4)]
      counts <- counts[, c("member_c", "member_t", "nonmember_c", "nonmember_t") := NULL] # this line used to be outside the loop in < v1.0.2, causing nonmember variable buildup :(
      cat(paste0("Finished group ", gr, "\n"))
    }

  } else if (!is.null(comparisons)) {
    for (i in 1:nrow(comparisons)) {
      m <- unlist(strsplit(comparisons[i, "A"], ','))
      nm <- unlist(strsplit(comparisons[i, "B"], ',', fixed = FALSE))
      name <- comparisons[i, "name"]

      m_c <- paste0(m, "_c") # m = member
      m_t <- paste0(m, "_t")

      nm_c <- paste0(nm, "_c") # n = nonmember
      nm_t <- paste0(nm, "_t")

      counts <- counts[, `:=`(
        member_c = rowSums(.SD[, mget(m_c)]),
        member_t = rowSums(.SD[, mget(m_t)]),
        nonmember_c = rowSums(.SD[, mget(nm_c)]),
        nonmember_t = rowSums(.SD[, mget(nm_t)])
      )]

      # don't test where the minimum observations per group is not met
      counts <- counts[member_c + member_t <= nminGroup | nonmember_c + nonmember_t <= nminGroup, c("member_c", "member_t", "nonmember_c", "nonmember_t") := .(NA, NA, NA, NA)]

      # apply fast fishers exact test
      counts <- counts[, paste0(name, "_pval") := apply(.SD, 1, function(x) fast.fisher(matrix(x, nrow = 2, byrow = TRUE))), .SDcols = c("member_c", "member_t", "nonmember_c", "nonmember_t")]
      counts <- counts[, paste0(name, "_logFC") := round(log2((member_c / (member_c + member_t)) / (nonmember_c / (nonmember_c + nonmember_t))), 4)]
      counts <- counts[, c("member_c", "member_t", "nonmember_c", "nonmember_t") := NULL]
      cat(paste0("\nFinished testing ", name, ": ", paste0(m, collapse = ", "), " vs. ", paste0(nm, collapse = ", ")))
    }
  }
  return(counts)
}

comparison_set_dmr<-function(i){
  #calculate DMRs for group-wise comparisons across clones
  #run DMR analysis per row in comparisons
  print(paste("Running DMRs across cell types for:",i))
  dmrs <- testDMR(sum_mat, # Sum of c and t observations in each genomic window per group
          comparisons=comparisons[i,],
          nminTotal = 3, # Min number observations across all groups to include the region in calculations
          nminGroup = 3) # Min number observations across either members or nonmembers to include the region
  dmrs$type <- i
  saveRDS(dmrs,paste0(output_folder,"/","04.1.2.dmr.",suffix,".",i,".dmr.rds"))
  print(paste("Filtering DMRs across clones for:",i))
  dmrs <- filterDMR(dmrs, 
              method = "bonferroni", # c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr")
              filter = TRUE, # If TRUE, removes insignificant results
              pThreshold = 0.05 # Maxmimum adjusted p value to allow if filter = TRUE
              ) # Minimum absolute value of the log2FC to allow if filter = TRUE
  dmrs$type <- i
  saveRDS(dmrs,paste0(output_folder,"/","04.1.2.dmr.",suffix,".",i,".dmr.filt.rds"))
  collapsed_dmrs <- collapseDMR(obj, 
                          dmrs, 
                          maxDist = 2000, # Max allowable overlap between DMRs to be considered adjacent
                          minLength = 500, # Min length of collapsed DMR window to include in the output
                          reduce = T, # Reduce results to unique observations (recommended)
                          annotate = T) # Add column with overlapping gene names
  collapsed_dmrs$type <- i
  saveRDS(collapsed_dmrs,paste0(output_folder,"/","04.1.2.dmr.",suffix,".",i,".dmr.collapse.rds"))
  return(collapsed_dmrs)
  }

find_cluster_markers<-function(dat,celltype500bp_windows,comp,prefix){
  #comparisons: If eachVsAll is not desired, provide a data frame
   #       describing which tests to run. The data.frame should have
   #       three columns with rows describing conditions of each test.
   #       "name" determines the name of the test in the output; "A"
   #       lists group members, and "B" lists group nonmembers.

  pct_mat<-celltype500bpwindows[["pct_matrix"]] 
  sum_mat<-celltype500bpwindows[["sum_matrix"]] 

  #i dont like how it doesnt keep name in tact, running per row
  dmrs<-testDMR(sum_mat, # Sum of c and t observations in each genomic window per group
                        comparisons = comp, # If TRUE, each group found in the sumMatrix will be tested against all others
                        nminTotal = 3, # Min number observations across all groups to include the region in calculations
                        nminGroup = 3) # Min number observations across either members or nonmembers to include the region
  saveRDS(dmrs,file=paste0(prefix,".unfiltered.500bp.dmrs.rds"))

  dmrs <- filterDMR(dmrs, 
              method = "bonferroni", # c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr")
              filter = FALSE, # If TRUE, removes insignificant results
              pThreshold = 0.05, # Maxmimum adjusted p value to allow if filter = TRUE
              logThreshold = 1) # Minimum absolute value of the log2FC to allow if filter = TRUE
  test_name<-setNames(nm=as.data.frame(comp)$name,1:nrow(comp))
  dmrs$test<-names(test_name[dmrs$test])
  saveRDS(dmrs,file=paste0(prefix,".filtered.500bp.dmrs.rds"))

  collapsed_dmrs <- collapseDMR(dat, 
                        dmrs, 
                          maxDist = 1000, # Max allowable overlap between DMRs to be considered adjacent
                          minLength = 1, # Min length of collapsed DMR window to include in the output
                          reduce = T, # Reduce results to unique observations (recommended)
                          annotate = T) # Add column with overlapping gene names
  saveRDS(collapsed_dmrs,file=paste0(prefix,".collapsed.dmrs.rds"))
  return(collapsed_dmrs)
}

```

## Run 500 windows per celltype/group and per clone and lumhr

### Run per celltype
Running at 500bp and 250bp window sizes
Only run on cancer and lumhr

```R

output_directory=paste0(wd,"/","dmr_celltype_group")
system(paste0("mkdir -p ",output_directory))

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
celltype500kbwindows<-readRDS(file="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1/04_dmr/bigwig_output_dmr_celltype_group_500bp/03.1.VMR_umap.dmr_celltype_group_500bp.fine_cluster.500bp_windows.rds")
pct_mat<-celltype500kbwindows[["pct_matrix"]] 
sum_mat<-celltype500kbwindows[["sum_matrix"]] 

comparison_columns<-colnames(pct_mat)
celltypes<-unique(unlist(lapply(strsplit(comparison_columns[4:length(comparison_columns)],"_"),"[",1)))

# 1. across cell types
comparison_generator_across_celltypes<-function(i){
      sample_comparisons <-colnames(pct_mat)[!(colnames(pct_mat) %in% c("chr","start","end"))]

    #1. One vs rest
    comparisons_one_v_rest <-  data.frame(
        name=paste0(i,"_v_rest"),
        A=paste(sample_comparisons[grep(sample_comparisons,pattern=i)],collapse=","),
        B=paste(sample_comparisons[grep(sample_comparisons,invert=T,pattern=i)],collapse=","))
    
    #2. One vs one (at cell type level)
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

comparisons_without <- do.call("rbind",lapply(celltypes,comparison_generator_across_celltypes))
comparisons_without <- comparisons_without[complete.cases(comparisons_without),]
row.names(comparisons_without)<-comparisons_without$name

#run dmr
comparisons<-comparisons_without
output_folder<-paste(project_data_directory,"04_dmr","dmr_across_celltype","dmr_out",sep="/")
dir.create(output_folder)
suffix="dmr_across_celltype"
dmr_out<-parallel::mclapply(row.names(comparisons),comparison_set_dmr,mc.cores=100)
dmr_out<-do.call("rbind",dmr_out)

# 2. across cell types HBCA only (for normal set)
comparison_generator_within_HBCA<-function(i){
      sample_comparisons <-colnames(pct_mat)[endsWith(colnames(pct_mat),suffix="_HBCA")]

    #1. One vs rest
    comparisons_one_v_rest <-  data.frame(
        name=paste0(i,"_v_rest_HBCAonly"),
        A=paste(sample_comparisons[grep(sample_comparisons,pattern=i)],collapse=","),
        B=paste(sample_comparisons[grep(sample_comparisons,invert=T,pattern=i)],collapse=","))
    
    #2. One vs one (at cell type level)
    comparisons_one_v_one <-do.call("rbind",lapply(celltypes,function(k){
          if(i!=k){
            data.frame(name=paste0(i,"_v_",k,"_HBCAonly"),
              A=paste(sample_comparisons[grep(sample_comparisons,pattern=i)],collapse=","),
              B=paste(sample_comparisons[grep(sample_comparisons,pattern=k)],collapse=","))
              }else{
              data.frame(name=NA,A=NA,B=NA)}}))

    comparisons_sample <- do.call("rbind",list(
                                            comparisons_one_v_rest,
                                            comparisons_one_v_one))
    return(comparisons_sample)
}

comparisons_HBCA_only <- do.call("rbind",lapply(celltypes,comparison_generator_within_HBCA))
comparisons_HBCA_only <- comparisons_HBCA_only[complete.cases(comparisons_HBCA_only),]
row.names(comparisons_HBCA_only)<-comparisons_HBCA_only$name


comparisons<-comparisons_HBCA_only
output_folder<-paste(project_data_directory,"04_dmr","dmr_across_celltype_HBCAonly","dmr_out",sep="/")
dir.create(output_folder)
suffix="dmr_across_celltype_HBCAonly"
dmr_out<-parallel::mclapply(row.names(comparisons),comparison_set_dmr,mc.cores=100)


#3-4. do all one v one and one v rest comparisons per cell type
comparison_generator_within_celltypes<-function(i){
    sample_comparisons <-colnames(pct_mat)[grep(colnames(pct_mat),pattern=i)]

    #1. One vs rest
    comparisons_one_v_rest <-do.call("rbind",lapply(sample_comparisons,function(j){
      data.frame(
        name=paste0(j,"_v_rest"),
        A=j,
        B=paste(sample_comparisons[grep(sample_comparisons,invert=T,pattern=j)],collapse=","))}))
    #2. One vs one
    comparisons_one_v_one <-do.call("rbind",
      lapply(sample_comparisons,function(j){
        do.call("rbind",lapply(sample_comparisons,function(k){
          if(j!=k){data.frame(name=paste0(j,"_v_",k),A=j,B=k)
          }else{data.frame(name=NA,A=NA,B=NA)}}))}))

    comparisons_sample <- do.call("rbind",list(
                                            comparisons_one_v_rest,
                                            comparisons_one_v_one))
    return(comparisons_sample)
}

comparisons_within <- do.call("rbind",lapply(celltypes,comparison_generator_within_celltypes))
comparisons_within <- comparisons_within[complete.cases(comparisons_within),]
row.names(comparisons_within)<-comparisons_within$name

comparisons<-comparisons_within
output_folder<-paste(project_data_directory,"04_dmr","dmr_within_celltype_across_group","dmr_out",sep="/")
dir.create(output_folder)
suffix="within_celltype_across_group"
dmr_out<-parallel::mclapply(row.names(comparisons),comparison_set_dmr,mc.cores=100)
dmr_out<-do.call("rbind",dmr_out)
