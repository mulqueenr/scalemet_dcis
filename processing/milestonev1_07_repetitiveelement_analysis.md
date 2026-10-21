transposable element methylation analysis
# CORRECT THIS USING /Users/rmulqueen/Documents/GitHub/scalemet_dcis/processing/milestonev1_04.0_WIP_GLMM_DMR_test.md
# CORRECTED h5 READING

copy these to ref folder
- check cnv overlap with haploinsuffiency and triplosensitivity markers
- check methylation scores for repeats (expecting lower methylation in cancer for repeats)

## cgi
https://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_group=regulation&hgta_track=cpgIslandExt&hgta_table=cpgIslandExt&hgta_doSchema=describe+table+schema
```bash
cd /data/rmulqueen/projects/scalebio_dcis/ref
wget "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz"
/data/rmulqueen/projects/scalebio_dcis/ref/cpgIslandExt.bed
```


## haploinsufficiency and triplosensitivity tracks
https://genome.ucsc.edu/cgi-bin/hgTrackUi?hgsid=3596528659_3AWPx4Dyqv9CtPn24flp4abaaA3K&db=hg38&c=chr6&g=dosageSensitivity
```bash
cd /data/rmulqueen/projects/scalebio_dcis/ref
wget "https://zenodo.org/records/6347673/files/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz?download=1"
mv Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz?download=1 Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz
/data/rmulqueen/projects/scalebio_dcis/ref/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz
#pHaplo scores ≥0.86 indicate that the average effect sizes of deletions are as strong as the loss-of-function of genes known to be constrained against protein truncating variants (average OR≥2.7) (Karczewski et al., 2020). pHaplo scores ≥0.55 indicate an odds ratio ≥2.

#pTriplo scores ≥0.94 indicate that the average effect sizes of deletions are as strong as the loss-of-function of genes known to be constrained against protein truncating variants (average OR≥2.7) (Karczewski et al., 2020). pHaplo scores ≥0.68 indicate an odds ratio ≥2.
#gene symbols, pHaplo, and pTriplo scores
```

## repeats, lines sines ltr etc
https://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_group=rep&hgta_track=rmsk&hgta_table=rmsk&hgta_doSchema=describe+table+schema

```bash
cd /data/rmulqueen/projects/scalebio_dcis/ref
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
/data/rmulqueen/projects/scalebio_dcis/ref/rmsk.txt.gz
```

# Reading in amethyst object and summarizing methylation over different annotations.

```R
library(GenomicRanges)
library(amethyst)
library(rtracklayer)
library(rhdf5)
library(parallel)
library(ComplexHeatmap)
library(circlize)
library(tidyr)
library(dplyr)
library(data.table)
library(ggplot2)

#set environment and read in data
set.seed(111)
options(future.globals.maxSize= 200000*1024^2) #80gb limit for parallelizing

project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
task_cpus=300
processing_folder="04_repeat_analysis"
wd=paste(sep="/",project_data_directory,processing_folder)
system(paste0("mkdir -p ",wd))
setwd(wd)
outdir=wd

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))

repeats<-read.table("/data/rmulqueen/projects/scalebio_dcis/ref/rmsk.txt.gz")
repeats<-repeats[,c("V6","V7","V8","V10","V11","V12","V13")]
colnames(repeats)<-c("chr","start","end","strand","name","class","family")
repeats<-repeats[complete.cases(repeats),]
repeats$class_family<-paste(repeats$class,repeats$family)
repeats_fam<-GRanges(repeats) %>% split(~class_family,drop=TRUE)
length(repeats_fam)
#72 cases


#loop through all repeat element types (72 class_family) and summarize methylation over annotations
meta_dt <- as.data.table(obj@metadata, keep.rownames = "cellid")


# Loop through repeat elements and count met and unmet per element
for(annot_index in 1:length(repeats_fam)){
    annot_name <- mcols(repeats_fam[[annot_index]])$class_family[1]
    annot_name <- gsub(" ", "_", annot_name)
    annot_dt <- as.data.table(repeats_fam[[annot_index]])
    
    # extract only necessary columns
    annot_dt <- annot_dt[, .(seqnames, start, end)] 
    setkey(annot_dt, seqnames, start, end)
    
    # Run the parallel loop over cell IDs
    out <- mclapply(meta_dt$cellid, function(cid){
        print(paste("Calculating repeat type", annot_name, "for cellid", cid))
        h5_path <- meta_dt[cellid==cid, h5_path]
        cell_dat <- h5read(h5_path, paste0("/CG/", cid))
        cell_dt <- data.table(
            chr   = as.character(cell_dat$chr), # Ensure matching type
            start = cell_dat$pos,
            end   = cell_dat$pos + 1,
            t     = cell_dat$t,
            c     = cell_dat$c)
        overlaps <- cell_dt[annot_dt, 
                            on = .(chr == seqnames, start >= start, end <= end), 
                            nomatch = NULL]
        t_sum <- sum(overlaps$t, na.rm = TRUE)
        c_sum <- sum(overlaps$c, na.rm = TRUE)
        return(c(cellid = cid, annotation = annot_name, t = t_sum, c = c_sum))
    }, mc.cores = 200)
    out_df <- as.data.frame(rbindlist(lapply(out, as.list)))
    saveRDS(out_df, file = paste0("04_repeat_analysis.", annot_name, ".repeat_windows.rds"))
}

repeat_list<-lapply(1:length(repeats_fam), function(annot_index) {
    annot_name=mcols(repeats_fam[[annot_index]])$class_family[1]
    annot_name=gsub(annot_name,pattern=" ",repl="_")
    annot<-repeats_fam[[annot_index]]
    out<-mclapply(row.names(obj@metadata),function(cellid){
        print(paste("Calculating repeat type",annot_name,"for cellid",cellid))
        h5_path<-obj@metadata[cellid,]$h5_path
        cell_dat <- h5read(h5_path ,paste0("/CG/",cellid))
        cell_dat$start<-cell_dat$pos
        cell_dat$end<-cell_dat$pos+1
        cell_dat[] <- lapply(cell_dat, as.vector)
        cell_dat<-GRanges(cell_dat)
        overlaps<-suppressWarnings(GenomicRanges::findOverlaps(query=annot,subject=cell_dat))
        out<-c(cellid=cellid,annotation=annot_name,colSums(as.matrix(mcols(cell_dat[overlaps@to,])[c("t","c")])))
        return(out)},mc.cores=200)
    out<-as.data.frame(do.call("rbind",out))
})
repeat_elements<-rbindlist(repeat_list)
saveRDS(as.data.frame(repeat_elements),file=paste0(outdir,"/","04_repetitive_elements_methylation.rds"))

repeat_elements<-readRDS(file=paste0(outdir,"/","04_repetitive_elements_methylation.rds"))

repeat_elements<-repeat_elements %>% 
  mutate(across(c(c,t), as.numeric))  %>% 
  filter(sum(c+t)>=50) %>% #require 50 measurements per cell
  mutate(methylation=(c/(c+t))*100)

#initial plotting of repetitive elements
repeat_dat <- repeat_elements %>% 
            pivot_wider(id_cols=cellid,names_from=annotation, values_from=methylation,values_fill=NA) %>%
            right_join(obj@metadata,repeat_mat,by='cellid') %>% 
            filter(celltype %in% c("lumhr","cancer")) %>%
            select(celltype,Group,DNA_DNA:Unknown_Unknown) %>% 
            pivot_longer(cols=DNA_DNA:Unknown_Unknown,values_to="met",names_to="repeat_annotation") %>%
            mutate(Group=factor(Group,levels=c("HBCA","DCIS","Synchronous","IDC")),
                  celltype=factor(celltype,levels=names(celltype_col)))


plt<-ggplot(repeat_dat, aes(x = Group, y = met, color = Group)) +
  geom_boxplot(outlier.shape=NA) +
  facet_wrap(~ repeat_annotation , scales = "free_x") +  # Splits the plots by celltype
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) + # Tilts labels for readability
  labs(
    x = "Repeat Annotation", 
    y = "% Methylation"
  )
ggsave(plt,file=paste0(outdir,"/","04_repetitive_elements_methylation.celltype_group.pdf"),height=20,width=40)

#run a linear model to assess which repeat elements change through progression
#require 50 CG counts per annot
repeat_elements<-readRDS(file=paste0(outdir,"/","04_repetitive_elements_methylation.rds"))

library(broom)  

#fit a model per annotation for cancer cells
lm_results <- repeat_elements %>% 
                    left_join(obj@metadata,by="cellid") %>% 
                    filter(celltype %in% c("lumhr","cancer")) %>% 
                    mutate(across(c(c, t), as.numeric)) %>%
                    filter(c+t>50) %>% 
                    mutate(met=(c/(c+t))*100,
                        Group=factor(Group,levels=c("HBCA","DCIS","Synchronous","IDC")),
                        celltype=factor(celltype,levels=c("lumhr","cancer"))) %>% 
                    group_by(sample, Group, batch, method, annotation) %>%
                    summarize(met = mean(met, na.rm = TRUE),
                              c=sum(c,na.rm=T),
                              t=sum(t,na.rm=T),
                              mcg_pct = mean(mcg_pct, na.rm = TRUE),
                              ploidy = mean(cnv_scquantum_ploidy,na.rm=TRUE),
                              .groups = "drop") %>%
                    group_by(annotation) %>%
                    filter(sum(c+t > 0) >= 5) %>%
                    group_modify(~ {
                        fit <- tryCatch({
                              glm(cbind(c,t) ~ ploidy + batch + method + mcg_pct, data = .x, family="binomial") # not including global met
                                }, error = function(e) return(NULL))
                            if (is.null(fit)) return(data.frame())
                        tidy(fit)
                        }) %>% 
                    ungroup() %>%
                    group_by(term) %>% 
                    mutate(adj_p_value = p.adjust(p.value, method = "BH")) %>%
                    ungroup() %>%
                    mutate(
                    sig = ifelse(adj_p_value < 0.05, "sig", "notsig"),
                    met_direction = ifelse(estimate > 0, "positive", "negative"),
                    odds_ratio = exp(estimate))

saveRDS(lm_results,file=paste0(outdir,"/","04_repetitive_elements.lm.results.rds"))

#list by IDC effect
annotation_order <- lm_results %>%
  filter(term == "ploidy") %>%
  arrange(estimate) %>%
  pull(annotation)

#generate error bars at 95% confidence
top_hits <- lm_results %>% 
  filter(startsWith(term,prefix="ploidy")) %>%
  mutate(conf_low = exp(estimate - (1.96 * std.error)),
        conf_high = exp(estimate + (1.96 * std.error))) %>%
    group_by(annotation) %>%
    filter(any(sig == "sig")) %>% 
    ungroup() %>% 
    mutate(annotation = factor(annotation, levels = annotation_order))

plt<-ggplot(top_hits, aes(x = odds_ratio, y = annotation,color=term)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  geom_errorbar(aes(xmin = conf_low, xmax = conf_high), height = 0.2, position = position_dodge(width = 0.8),orientation="y") +
  geom_point(aes(shape = sig),size = 2,position = position_dodge(width = 0.8)) +
  theme_minimal() +
  labs(
    title = "Repetitive elements methylation changes from HBCA LumHR\n global cg, batch and method as latent variables",
      subtitle = "Values below 1.0 represent Hypomethylation, above 1.0 represent Hypermethylation",
    x = "Odds Ratio of Methylation (95% CI, Log Scale)",
    y = "Repetitive Element Annotation"
  ) + scale_y_discrete(limits = rev) + xlim(c(0,2))
ggsave(plt,file=paste0(outdir,"/","04_repetitive_elements.lm.results.forestplot.pdf"),height=10)
