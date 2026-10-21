#Plotting copy number calling and methylation clone comparisons

```R
library(amethyst)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(GenomicRanges)
library(matrixStats)
library(parallel)
library(ggrepel)
library(dplyr)
library(tidyr)
library(broom)
library(furrr)

#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="10_fig_plots"
wd=paste(sep="/",project_data_directory,processing_folder)
outdir=paste0(wd,"/","figure_3")

system(paste0("mkdir -p ",wd))
system(paste0("mkdir -p ",outdir))

setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")
meta<-obj@metadata
```

Set up color palettes

```R
class_col2=c("+"="black",
            "-"="grey",
            "N/A"="white",
            "Equivocal FISH pending"="#ebe8c7")

class_col=c("+"="black",
            "-"="grey",
            "N/A"="white")            
group_col=c("DCIS"="#278192",
            "HBCA"="#20223E",
            "Synchronous"="#00B089",
            "IDC"="#8FF7BD")

#color assignment is fluor as cancer associated cell type, rest muted versions
celltype_col=c(
#orange and reds
"pericyte"="#F1D302",
"fibroblast"="#780000",
"endothelial"="#F86624",

#blues
"myeloid"="#0B5563",
"bcell"="#98C1D9",
"tcell"="#43BCCD",

#purple and high contract green
"basal"="#f72585",
"lumsec"="#C490D1",
"lumhr"="#412854",
"cancer"="#99ffd3")


arm_col=c("p"="grey","q"="darkgrey")
band_col=c("acen"="#99746F","gneg"="white","gpos100"="black","gpos25"="lightgrey","gpos50"="grey","gpos75"="darkgrey","gvar"="#446879")
dip_cov=colorRamp2(c(0.5,1,1.5), c("white","grey","black"))
ploidy_col=colorRamp2(c(1,2,4), c("blue","white","darkred"))
                
percent_met_col<-colorRamp2(c(100,75,60),c("black","white","#FF00FF"))
           
reads_col=colorRamp2(c(min(log10(meta$unique_reads)),
                        max(log10(meta$unique_reads))),
                        c("white","black"))

int_col=c("0"="#053061","1"="#4393c3","2"="#f7f7f7","3"="#f4a582","4"="#b2182b","5"="#67001f","6"="#3d0229")
       
```

Read in clonal level 5000bp windows and correlate those to integer (note that integer is about 100X larger so use overlaps)

Based on same GLM model setup as DMR cell type calculations

#calculate clone methylation windows 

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


#go onto cosmics and get list of oncogenes and tumor supressors, calculate enrichment for direct vs anti
#make way to plot lm for met windows by ploidy
```

#ploidy by met (order clones by ploidy)
Calculating ploidy by integer counts. Weighing by window sizzes

```R
library(ggpubr) 
meta<-obj@metadata

#set up ploidy
plot_order<-meta %>% 
            filter(celltype %in% c("cancer")) %>%
            filter(cnv_clonename_500kb!="NA") %>%
            #filter(!endsWith(cnv_clonename_500kb,suffix="_diploid")) %>%
            group_by(cnv_clonename_500kb) %>% 
            summarize(mcg_pct=mean(mcg_pct),ploidy=mean(cnv_scquantum_ploidy),cell_count=n()) %>% 
            arrange(ploidy)

plot_dat<-meta %>% 
            filter(celltype %in% c("cancer")) %>% 
            filter(cnv_clonename_500kb!="NA") %>% 
            filter(!endsWith(cnv_clonename_500kb,suffix="_diploid"))

plot_dat$cnv_clonename_500kb<-factor(plot_dat$cnv_clonename_500kb,levels=plot_order$cnv_clonename_500kb)

plt1<-ggplot(plot_dat, aes(x=cnv_clonename_500kb,y=mcg_pct,fill=mcg_pct)) + 
geom_jitter(shape = 21, color = "black",stroke = 0.3, width = 0.2) + 
scale_fill_gradientn(colors=c("#FF00FF","white","black")) +
geom_boxplot(fill=NA,color="black") + 
theme_minimal() + ylim(c(0,100)) + 
theme(axis.text.x = element_text(angle = 90, hjust = 1),panel.grid.major = element_line(color = "grey95"), panel.border = element_rect(color = "grey70", fill = NA, size = 0.8))

plt2<-ggplot(plot_dat, aes(x=cnv_clonename_500kb,y=cnv_scquantum_ploidy,fill=cnv_scquantum_ploidy)) +
geom_jitter(shape = 21, color = "black",stroke = 0.3, width = 0.2) +
scale_fill_gradientn(colors=c("#313695","#FFFFFF","#A50026")) +
theme_minimal() + ylim(c(0,5)) + 
theme(axis.text.x = element_text(angle = 90, hjust = 1),panel.grid.major = element_line(color = "grey95"), panel.border = element_rect(color = "grey70", fill = NA, size = 0.8))

ggsave(plt1/plt2,file=paste0(outdir,"/","ploidy_met.mcg.pdf"),width=20,height=10)

#now run glm for ploidy across 1kb windows

```

#based on this looks like clone specific effects. can we tell which windows are most correlated in cg changes?

Plotting frequency of CNVs per window across groups

I think summarize this per sample, to not have single samples dominate. 
So reporting each window as percentage of cancer cells per sample with deletions.
By running at the sample level we correct for uneven capture of different samples and clones.

Plotting just based on groups for now
```R

cnv_int<-obj@genomeMatrices$scquantum_cnv
cnv_int<-cnv_int[grep(colnames(cnv_int),invert=T,pattern="metadata_")] #remove some window metadata

aneuploid_metadata<-obj@metadata %>% 
            filter(celltype %in% c("cancer")) %>%
            filter(Group!="HBCA") %>% group_by(sample) %>% filter(n() > 20) %>% ungroup()
            #filter(!endsWith(cnv_clonename_500kb,suffix="_diploid")) 

cnv_int<-cnv_int[,colnames(cnv_int) %in% aneuploid_metadata$cellid]

aneuploid_metadata <- aneuploid_metadata %>% filter(cellid %in% colnames(cnv_int))

#statistical test for enrichments (wilcoxon)
#do this amp vs not and del vs not

del_count<-t(cnv_int) %>%
    as.data.frame() %>% 
    mutate(group=aneuploid_metadata$Group, sample=aneuploid_metadata$sample) %>% 
    mutate(cnv_class="del") %>% 
    group_by(sample,group,cnv_class) %>% 
    summarise(across(where(is.numeric), ~ (sum(.x < 2, na.rm = TRUE) / n()) * 100),.groups = "drop")

amp_count<-t(cnv_int) %>% as.data.frame() %>%
    mutate(group=aneuploid_metadata$Group, sample=aneuploid_metadata$sample) %>% 
    mutate(cnv_class="amp") %>% 
    group_by(sample,group,cnv_class) %>% 
    summarise(across(where(is.numeric), ~ (sum(.x > 2, na.rm = TRUE) / n()) * 100),.groups = "drop")

neutral_count<-t(cnv_int) %>% as.data.frame() %>%
    mutate(group=aneuploid_metadata$Group, sample=aneuploid_metadata$sample) %>% 
    mutate(cnv_class="neutral") %>% 
    group_by(sample,group,cnv_class) %>% 
    summarise(across(where(is.numeric), ~ (sum(.x == 2, na.rm = TRUE) / n()) * 100),.groups = "drop")

cnv_frequency_tests <-bind_rows(del_count,amp_count,neutral_count)

cnv_frequency_long <- cnv_frequency_tests %>%
  pivot_longer(
    cols = starts_with("chr"), 
    names_to = "cnv_window", 
    values_to = "percentage"
  )

comparison_group<-unique(cnv_frequency_tests$group)

wilcoxon_results <- comparison_group %>%
  purrr::map_dfr(function(pair) {
    g1 <- pair
    cnv_frequency_long %>% 
        mutate(contrast_group = ifelse(group == g1, "Target", "Rest")) %>%
        group_by(cnv_window, cnv_class) %>%
        filter(sum(group == g1) >= 3, sum(!(group %in% g1)) >= 3) %>%
        group_modify(~ {
            fit <- tryCatch({wilcox.test(percentage ~ contrast_group, data = .x, exact = FALSE)}, error = function(e) return(NULL))
            if (is.null(fit)) return(data.frame())
            mean_g1 <- mean(.x$percentage[.x$contrast_group == "Target"], na.rm = TRUE)
            mean_g2 <- mean(.x$percentage[.x$contrast_group == "Rest"], na.rm = TRUE)
            data.frame(group=pair,p_value = fit$p.value, 
                mean_g1=mean_g1,
                mean_rest=mean_g2,
                mean_diff = mean_g1 - mean_g2)}) %>%
            ungroup() %>%
            mutate(comparison = paste0(g1, "_vs_", "rest"))})

final_wilcoxon_hits <- wilcoxon_results %>%
  group_by(comparison, cnv_class) %>%
  mutate(adj_p_value = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>% as.data.frame() %>% dplyr::rename(window=cnv_window,class=cnv_class)

final_wilcoxon_hits %>% group_by(class,comparison) %>% filter(p_value<0.05) %>% summarize(count=n())

saveRDS(final_wilcoxon_hits,file=paste0(outdir,"/","cnv_freq.enrichment.wilcoxon.rds"))
#neutral are the windows that didnt have sufficient coverage of clones to call

#plot of cnv event frequency per annotations
amp_count<-t(cnv_int) %>% 
    as.data.frame() %>% 
    mutate(group=aneuploid_metadata$Group) %>% 
    group_by(group) %>% 
    summarize(across(where(is.numeric), ~ mean(.x > 2, na.rm = TRUE) * 100), .groups = "drop") %>%
    tidyr::pivot_longer(cols= -group,
        names_to  = "window",
        values_to = "percentage") %>%
    mutate(class="amp")

del_count<-t(cnv_int) %>% 
    as.data.frame() %>% 
    mutate(group=aneuploid_metadata$Group) %>% 
    group_by(group) %>% 
    summarize(across(where(is.numeric), ~ -mean(.x < 2, na.rm = TRUE) * 100), .groups = "drop") %>%
    tidyr::pivot_longer(cols= -group,
        names_to  = "window",
        values_to = "percentage") %>%
    mutate(class="del")

cnv_freq<-rbind(amp_count,del_count)
cnv_freq$chr<-unlist(lapply(strsplit(cnv_freq$window,"_"),"[",1))
cnv_freq$chr<-factor(cnv_freq$chr,levels=paste0("chr",c(1:22,"X")))
cnv_freq$group<-factor(cnv_freq$group,levels=c("DCIS","Synchronous","IDC"))
cnv_freq <- cnv_freq %>% left_join(final_wilcoxon_hits,by=c("window","group","class"))
cnv_freq$window<-factor(cnv_freq$window,levels=row.names(cnv_int))

cnv_freq$outline_col<-ifelse(cnv_freq$class=="amp","#b2182b","#4393c3")
cnv_freq$bar_col<-cnv_freq$outline_col
cnv_freq[!is.na(cnv_freq$p_value) & cnv_freq$p_value<0.05,]$bar_col<-NA

#rug plot of significant changes between groups
plt<-ggplot(cnv_freq,aes(x=window,y=percentage,fill=outline_col,color=outline_col))+
    geom_bar(stat="identity",linewidth=0.1)+ylim(c(-100,100))+
    geom_rug(sides="b",data = subset(cnv_freq, p_value<0.05),aes(x = window))+
    scale_color_identity()+scale_fill_identity()+
    theme(axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank())+
    facet_grid(group~chr,scale="free_x",space="free_x")

ggsave(plt,file=paste0(outdir,"/","cnv_freq.pdf"),width=80,height=20,limitsize = FALSE)

```

```R
#######################################
############# Plotting #############
#######################################

cnv<-obj@genomeMatrices$scquantum_cnv[,!startsWith(prefix="metadata_",colnames(obj@genomeMatrices$scquantum_cnv))]
all_cnv_cells<-row.names(obj@metadata[!is.na(obj@metadata$cnv_clonename_500kb) & !endsWith(obj@metadata$cnv_clonename_500kb,suffix="_diploid"),])

lm_results<-readRDS(file="/data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1/4_dmr/glm_cnv_results/cnv.glm.dmr.annotated.rds")
lm_results <- lm_results %>% as.data.frame() %>% dplyr::filter(adj_p_value<0.05) %>% filter(term=="ploidy")
lm_results$cnv_coord<-sapply(strsplit(lm_results$pair_id, "::", fixed = TRUE), '[', 2)

cnv<-cnv[,colnames(cnv) %in% all_cnv_cells]
meta<-obj@metadata[colnames(cnv),]

cnv_ranges<-GRanges(data.frame(
    chr=unlist(lapply(strsplit(row.names(obj@genomeMatrices$scquantum_cnv),"_"),"[",1)),
    start=unlist(lapply(strsplit(row.names(obj@genomeMatrices$scquantum_cnv),"_"),"[",2)),
    end=unlist(lapply(strsplit(row.names(obj@genomeMatrices$scquantum_cnv),"_"),"[",3))))

cnv_ranges<-GRanges(cbind(as.data.frame(cnv_ranges),
                        obj@genomeMatrices$scquantum_cnv[,grep(pattern="metadata_",colnames(obj@genomeMatrices$scquantum_cnv))]))
                 
percent_met_col=colorRamp2(c(min(meta$mcg_pct),mean(meta$mcg_pct),
                        max(meta$mcg_pct)),
                        c("#FF00FF","white","black"))

clone_col=setNames(nm=unique(as.character(meta$cnv_clonename_500kb)),
                        colorRampPalette(brewer.pal(9, "Spectral"))(length(unique(as.character(meta$cnv_clonename_500kb)))))

#now add lm results for correlated and anticorrelated per window as annotations
lm_results_direct<-lm_results %>% as.data.frame() %>%
                    filter(adj_p_value<0.05) %>% 
                    filter(met_direction=="positive") %>%
                    mutate(seqnames=unlist(lapply(strsplit(cnv_coord,"_"),"[",1)),
                            start=unlist(lapply(strsplit(cnv_coord,"_"),"[",2)),
                            end=unlist(lapply(strsplit(cnv_coord,"_"),"[",3))) %>%
                    GRanges()

    lm_results_direct_overlaps<-findOverlaps(cnv_ranges,lm_results_direct)
    lm_list <- vector("list", length = length(cnv_ranges))
    overlap_values <- mcols(lm_results_direct)$estimate[subjectHits(lm_results_direct_overlaps)]
    split_values <- split(overlap_values, queryHits(lm_results_direct_overlaps))
    lm_list[as.numeric(names(split_values))] <- split_values
    lm_list <- lapply(lm_list, function(x) if(is.null(x)) numeric(0) else x)
    max_overlaps <- max(sapply(split_values, length))
    matrix_estimates_direct <- matrix(NA, nrow = length(cnv_ranges), ncol = max_overlaps)
    indices <- as.numeric(names(split_values))
    for(i in seq_along(split_values)) {
        row_idx <- indices[i]
        vals <- split_values[[i]]
        matrix_estimates_direct[row_idx, 1:length(vals)] <- vals
    }

    lm_dots_direct = anno_points(
            matrix_estimates_direct, 
            pch = 16,
            size = unit(1, "mm"),
            gp = gpar(col = "darkred"),
            height = unit(5, "cm"),
            axis_param = list(side = "left")
        )

lm_results_anti<-lm_results %>% as.data.frame() %>%
                    filter(adj_p_value<0.05) %>% 
                    filter(met_direction=="negative") %>%
                    mutate(seqnames=unlist(lapply(strsplit(cnv_coord,"_"),"[",1)),
                            start=unlist(lapply(strsplit(cnv_coord,"_"),"[",2)),
                            end=unlist(lapply(strsplit(cnv_coord,"_"),"[",3))) %>%
                    GRanges()

    lm_results_anti_overlaps<-findOverlaps(cnv_ranges,lm_results_anti)
    lm_list <- vector("list", length = length(cnv_ranges))
    overlap_values <- mcols(lm_results_anti)$estimate[subjectHits(lm_results_anti_overlaps)]
    split_values <- split(overlap_values, queryHits(lm_results_anti_overlaps))
    lm_list[as.numeric(names(split_values))] <- split_values
    lm_list <- lapply(lm_list, function(x) if(is.null(x)) numeric(0) else x)
    max_overlaps <- max(sapply(split_values, length))
    matrix_estimates_anti <- matrix(NA, nrow = length(cnv_ranges), ncol = max_overlaps)
    indices <- as.numeric(names(split_values))
    for(i in seq_along(split_values)) {
        row_idx <- indices[i]
        vals <- split_values[[i]]
        matrix_estimates_anti[row_idx, 1:length(vals)] <- vals
    }

    lm_dots_anti = anno_points(
            matrix_estimates_anti, 
            pch = 16,
            size = unit(1, "mm"),
            gp = gpar(col = "darkblue"),
            height = unit(5, "cm"),
            axis_param = list(side = "left")
        )

bottom_ha = HeatmapAnnotation(
    direct_corr=lm_dots_direct,
    anti_corr=lm_dots_anti)

#make column annotations
ha = rowAnnotation(
    group=meta$Group,
    er=meta$ER,
    pr=meta$PR,
    her2=meta$HER2,
    reads=log10(meta$unique_reads),
    cg_perc=meta$mcg_pct,
    ploidy=meta$cnv_scquantum_ploidy,
    clone=as.character(meta$cnv_clonename_500kb),
    col= list(
        group=group_col,
        er=class_col,
        pr=class_col,
        her2=class_col2,
        reads=reads_col,
        cg_perc=percent_met_col,
        ploidy=ploidy_col,
        clone=clone_col))

column_ha = HeatmapAnnotation(
    mappability=cnv_ranges$metadata_diploid_cov,
    arm = cnv_ranges$metadata_arm,
    band = cnv_ranges$metadata_stain,
    col=list(mappability=dip_cov,arm=arm_col,band=band_col))

print("Plotting heatmap...")
plt1<-Heatmap(t(cnv),
            col=int_col,
            cluster_columns=FALSE,
            cluster_rows=TRUE,
            show_row_names = FALSE, row_title_rot = 0,
            show_column_names = FALSE,
            cluster_row_slices = TRUE,
            top_annotation = column_ha, 
            left_annotation = ha,
            bottom_annotation=bottom_ha,
            name="Single cell copy number",
            row_split=meta[row.names(t(cnv)),]$cnv_clonename_500kb,
            column_split=cnv_ranges@seqnames,
            border = TRUE)

pdf_outname=paste0(outdir,"/","aneuploid.integer.heatmap.ploidy.pdf")
pdf(pdf_outname,width=40,height=20)
print(plt1)
dev.off()
```



```R

# hits <- findOverlaps(cnv_summary, cnv_met)
# #assuming each subjectHit is only assigned to one cnv window

# cnv_idx <- hits@from
# met_idx <- hits@to

# cnv_names <- names(cnv_summary)[cnv_idx]
# met_names <- names(cnv_met)[met_idx]

# mat_cnv <- as.matrix(mcols(cnv_summary))
# mat_met <- as.matrix(mcols(cnv_met))

# library(purrr)

# win_ploidy_mean <- rowMeans2(mat_cnv, na.rm = TRUE)[cnv_idx]
# win_ploidy_var  <- rowVars(mat_cnv, na.rm = TRUE)[cnv_idx]
# win_clones_with_cnvs <- rowSums2(mat_cnv!=2)[cnv_idx]
# win_meth_mean   <- rowMeans2(mat_met, na.rm = TRUE)[met_idx]
# win_meth_var    <- rowVars(mat_met, na.rm = TRUE)[met_idx]
# win_meth_obs    <- rowSums2(!is.na(mat_met))[met_idx]

# message("Computing correlations...")

# cor_stats <- do.call(rbind, mclapply(seq_along(hits), function(i) {
#   x_val <- mat_met[met_idx[i], ]
#   y_val <- mat_cnv[cnv_idx[i], ]
  
#   # Clean out missing values to find true complete observations
#   complete_idx <- !is.na(x_val) & !is.na(y_val)
#   x_clean <- x_val[complete_idx]
#   y_clean <- y_val[complete_idx]
  
#   # CRITICAL: If copy number or methylation is constant across samples, 
#   # correlation is mathematically impossible. Return NA immediately.
#   if (length(unique(x_clean)) < 2 || length(unique(y_clean)) < 2 || length(x_clean) < 5) {
#     return(c(wincor = NA_real_, winpval = NA_real_))
#   }
  
#   # Run native exact/approximate Spearman test
#   ct <- cor.test(x_clean, y_clean, method = "spearman", exact = FALSE)
  
#   return(c(wincor = as.numeric(ct$estimate), winpval = as.numeric(ct$p.value)))
# },mc.cores=100))


# window_cor <- data.frame(
#   hit_index       = seq_along(hits),
#   cnv_window      = cnv_names,
#   met_window      = met_names,
#   win_ploidy_var  = win_ploidy_var,
#   win_ploidy_mean = win_ploidy_mean,
#   win_clones_with_cnvs = win_clones_with_cnvs,
#   win_meth_var    = win_meth_var,
#   win_meth_mean   = win_meth_mean,
#   win_meth_obs    = win_meth_obs,
#   wincor          = cor_stats[,1],
#   winpval         = cor_stats[,2],
#   stringsAsFactors = FALSE
# )

# #get lumhr sum methylation for comparison with cancer clones
# lumhr_hbca_metadata<-obj@metadata %>% 
#             filter(celltype %in% c("lumhr")) %>%
#             filter(Group=="HBCA")

# #cnv_met_lumhr<-obj@genomeMatrices$scquantum_cnv_met_percentage[common_windows,row.names(lumhr_hbca_metadata)]
# #cnv_met_lumhr<-rowMeans(cnv_met_lumhr,na.rm=T)

# aneuploid_metadata <- aneuploid_metadata %>% filter(cellid %in% aneuploid_cells)

# window_cor <- window_cor %>% 
#     mutate(window_qval = p.adjust(winpval, method = "BH")) %>%
#     mutate(direction = ifelse(wincor > 0, "Positive", "Negative"))

# top_pos <- window_cor %>%
#   filter(direction == "Positive") %>%
#   slice_max(order_by = window_qval, n = 20, with_ties = FALSE)

# top_neg <- window_cor %>%
#   filter(direction == "Negative") %>%
#   slice_max(order_by = window_qval, n = 20, with_ties = FALSE)

# labeled_windows <- bind_rows(top_pos, top_neg)

# window_cor$label<-NA
# window_cor[window_cor$met_window %in% labeled_windows$met_window,]$label<-window_cor[window_cor$met_window %in% labeled_windows$met_window,]$met_window
# #window_cor$lumhr_met<-unlist(cnv_met_lumhr)

# #win_correlations$diff_met<-win_correlations$met_mean-win_correlations$lumhr_met

# colfun<-colorRamp2(rev(c(-20,0,40)),c("#2D2D2D","#808080","#ff1ca0"))
# plt<-ggplot(window_cor,aes(x=wincor,y= -log10(window_qval),size=win_clones_with_cnvs,color=win_meth_mean,label=label))+
#     geom_point(alpha=0.5)+ geom_text_repel(size=2)+
#     theme_minimal()+ scale_size(range = c(1, 3),name="Unique samples with CNV") +
#     scale_color_gradientn(colors=colfun(seq(-20, 40, length.out = 100)),name="LumHR-Cancer \ndeltaMet\nPinkerIsMoreCancerHypo")+
#     geom_hline(yintercept=-log10(0.05),color="red")+xlab("Correlation: Higher Ploidy means Higher Methylation")
# ggsave(plt,file=paste0(outdir,"/","test.var_win.pdf"),height=20,width=20)

```



Take the list of direct and anticorrelated genes and summarize RNA cancer cells in the same samples to
assess at the sample level (can't get to clones in RNA).

```r
library(DESeq2)

rna <- subset(rna,celltype == "cancer")

pseudobulk_matrix <- AggregateExpression(rna,
  group.by = "sample",
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE)

bulk_counts <- pseudobulk_matrix$RNA

bulk_metadata <- rna@meta.data %>% 
select(sample,diag,fine_celltype,Dx,Age,Race_Ethnicity,Menopause,BRCA,ER,PR,HER2,Grade,Group) %>% 
group_by(sample) %>% dplyr::slice(1) %>% tibble::column_to_rownames('sample') %>% as.data.frame()

sample_list=intersect(colnames(bulk_counts),row.names(bulk_metadata))

#make sure cnvs have enough cells for analysis too
aneuploid_metadata<-obj@metadata %>% 
            filter(celltype %in% c("cancer")) %>% filter(sample %in% sample_list) %>%
            group_by(sample) %>% filter(n() > 20) %>% ungroup()
            #filter(!endsWith(cnv_clonename_500kb,suffix="_diploid")) 

sample_list <- unique(aneuploid_metadata$sample)


#read GTF for RNA annotation
#summarize met cnv calls by sample (like before)
#filter to gnees with CNV windows
gtf<-import("/home/rmulqueen/ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/gencode.v44.annotation.gtf.gz")
gtf<-gtf %>% as.data.frame() %>%  filter(type=="gene") %>% filter(gene_type=="protein_coding") %>% GRanges()

cnv_int<-obj@genomeMatrices$scquantum_cnv
cnv_int<-cnv_int[grep(colnames(cnv_int),invert=T,pattern="metadata_")] #remove some window metadata
cnv_int<-cnv_int[,colnames(cnv_int) %in% aneuploid_metadata$cellid]
aneuploid_metadata <- aneuploid_metadata %>% filter(cellid %in% colnames(cnv_int))
cnv_window_index<-cnv_int %>% as.data.frame() %>% 
            mutate(chr=unlist(lapply(strsplit(row.names(cnv_int),"_"),"[",1)),
                    start=unlist(lapply(strsplit(row.names(cnv_int),"_"),"[",2)),
                    end=unlist(lapply(strsplit(row.names(cnv_int),"_"),"[",3))) %>%
            GRanges()
mcols(cnv_window_index)<-NULL   

hits<-findOverlaps(gtf,summarized_cnv_per_sample)
gtf$cnv_index<-NA
gtf[hits@from,]$cnv_index<-hits@to
gtf<-gtf[!is.na(gtf$cnv_index),]
gene_list<-gtf$gene_name
gene_list<-intersect(gtf$gene_name,row.names(bulk_counts))
gtf<-gtf[gtf$gene_name %in% gene_list,]

#do all rna normalization
dds <- DESeqDataSetFromMatrix(
  countData = bulk_counts[gene_list,colnames(bulk_counts) %in% sample_list],
  colData = bulk_metadata[row.names(bulk_metadata) %in% sample_list,],
  design = ~ Group
)
#filter, normalize and scale
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
vst_data <- vst(dds, blind = FALSE)
vst_matrix <- assay(vst_data)
z_vst_matrix <- t(scale(t(vst_matrix)))
z_vst_matrix <- z_vst_matrix[rowSums(is.na(z_vst_matrix)) == 0, ]
   

summarized_cnv_per_sample <- t(cnv_int) %>%
    as.data.frame() %>% 
    mutate(sample=aneuploid_metadata$sample) %>% 
    group_by(sample) %>% 
    summarise(across(where(is.numeric), ~ (mean(.x, na.rm = TRUE))),.groups = "drop") %>% 
    tibble::column_to_rownames('sample') %>% t()

cnv_per_gene<-summarized_cnv_per_sample[gtf$cnv_index, , drop = FALSE]
row.names(cnv_per_gene) <- gtf$gene_name
colnames(cnv_per_gene) == colnames(z_vst_matrix)
cnv_per_gene<-cnv_per_gene[row.names(z_vst_matrix),]

row.names(cnv_per_gene) == row.names(z_vst_matrix)

#now we got our matrices all lined up and we just have to correlate!
cnv_rna_cor<-as.data.frame(do.call("rbind",mclapply(row.names(cnv_per_gene),function(i){
    coroutput<-cor.test(x=cnv_per_gene[i,],y=z_vst_matrix[i,],method="spearman")
    return(data.frame(
        gene=i,
        mean_cnv=mean(cnv_per_gene[i,],na.rm=T),
        var_cnv=var(cnv_per_gene[i,],na.rm=T),
        mean_rna=mean(z_vst_matrix[i,],na.rm=T),
        var_rna=var(z_vst_matrix[i,],na.rm=T),
        pval=coroutput$p.value,
        rho=coroutput$estimate,
        method="spearman"
    ))
},mc.cores=100)))

cnv_rna_cor <- cnv_rna_cor %>% mutate(adj_p_value = p.adjust(pval, method = "BH")) 

#####use this to label cnv_rna_cor as direct, anti correlated and if a met window overlaps
direct_genes<-lm_results_granges %>% 
    filter(adj_p_value<0.05) %>% 
    filter(distance_to_gene<2000) %>% 
    filter(met_direction=="direct") %>% 
    select(nearest_gene_name) %>% unique() %>% unlist() 

anti_genes<-lm_results_granges %>% 
    filter(adj_p_value<0.05) %>% 
    filter(distance_to_gene<2000) %>% 
    filter(met_direction=="anti") %>% 
    select(nearest_gene_name) %>% unique() %>% unlist() 

cnv_rna_cor$met_window_overlap<-NA
cnv_rna_cor <- cnv_rna_cor %>% mutate(
    met_window_overlap = case_when(
      gene %in% direct_genes ~ "direct",
      gene %in% anti_genes ~ "anti",
      (gene %in% anti_genes) & (gene %in% direct_genes) ~ "both_overlap",
      TRUE ~ "none"))

#then label correlations with if there is a lm fit overlap of the gene
plt<-ggplot(cnv_rna_cor,aes(x=rho,y=-log10(adj_p_value),color=met_window_overlap,size=))+
    geom_hline(yintercept=-log10(0.05))+
    geom_point()+
    theme_minimal()

ggsave(plt,file=paste0(outdir,"/","met_cnv.lm.expression_cnv_correlation.pdf"),height=20,width=20)

cnv_rna_cor %>% filter(adj_p_value<0.05)






```