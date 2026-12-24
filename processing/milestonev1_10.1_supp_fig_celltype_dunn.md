
Running differential methylation across cell types (by global methylation)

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
library(dplyr)
library(tidyr)
library(rstatix)
library(ggplot2)
library(dplyr)
library(patchwork)
```

Set up environment

```R
#set colors
celltype_col=c(
    "pericyte"="#FF6600",
    "fibroblast"="#FF0066",
    "endothelial"="#FFCC00",
    "unknown"="#666666",
    "suspected_doublet"="#666666",

    "myeloid"="#00FFFF",
    "bcell"="#0099FF",
    "tcell"="#0033FF",

    "basal"="#6600FF",
    "lumsec"="#CC00FF",
    "lumhr"="#FF00CC",
    "cancer"="#00FF99")

group_col=c("HBCA"="#C7DBD8FF",
            "DCIS"="#C81B74FF",
            "Synchronous"="#993382FF",
            "IDC"="#3D227FFF")

#source("/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/amethyst_custom_functions.R") #to load in
set.seed(111)
options(future.globals.maxSize= 80000*1024^2) #80gb limit for parallelizing
task_cpus=300
project_data_directory="/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1"

#read in object from directory
processing_folder="05_dmr"
wd=paste(sep="/",project_data_directory,processing_folder)
outdir=paste0(wd,"/","dunn_test")

system(paste0("mkdir -p ",wd))
system(paste0("mkdir -p ",outdir))
setwd(wd)

obj<-readRDS(file=paste(project_data_directory,"03_fine_celltyping","03_scaledcis.final_celltypes.amethyst.rds",sep="/"))
rna<-readRDS("/sbio_data/rmulqueen/projects/scalebio_dcis/rna/tenx_dcis.pf.rds")
rna<-subset(rna,coarse_celltype!="suspected_doublet")
#dunn test of cell type proportions through groups
#exclude cancer/lumhr/lumsec

# calculate per-sample cell-type proportions from Seurat metadata
exclude_types <- c("lumhr", "lumsec", "cancer") #exclude luminal cells

#exclude DCIS SYNCH and IDC samples without cancer found in met (similar to DCIS paper)
aneuploid_samples <- obj@metadata %>%
  group_by(Sample) %>%
  summarise(has_aneuploid = any(cnv_ploidy_group_500kb == "aneuploid", na.rm = TRUE), .groups = "drop") %>%
  filter(has_aneuploid) %>%
  pull(Sample)
hbca_samples <- obj@metadata %>%
  as.data.frame() %>%
  dplyr::filter(Group == "HBCA") %>%
  dplyr::pull(Sample) %>%
  unique()
samples_filt<-c(hbca_samples,aneuploid_samples)

#min cells per sample
min_cells <- 50 

#run statistical tests
met_prop_df <- obj@metadata %>%
  as.data.frame() %>%
  filter(!celltype %in% exclude_types) %>%
  count(Sample, Group, celltype, name = "n_cells") %>%
  complete(nesting(Sample, Group), celltype, fill = list(n_cells = 0)) %>%
  group_by(Sample) %>%
  mutate(total_cells = sum(n_cells)) %>%
  filter(total_cells >= min_cells) %>%
  mutate(total_cells = sum(n_cells),prop = n_cells / total_cells) %>%
  ungroup()
samples_filt<-unique(met_prop_df$Sample) #grab final filtered list for RNA pairing

met_prop_df %>%
  distinct(Sample, Group, total_cells) %>%
  count(Group, name = "n_samples_kept")

met_kw_res <- met_prop_df %>%
  group_by(celltype) %>%
  kruskal_test(prop ~ Group) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

met_dunn_res <- met_prop_df %>%
  group_by(celltype) %>%
  dunn_test(prop ~ Group, p.adjust.method = "BH") %>%
  add_significance("p.adj")
met_dunn_res %>% filter(p < 0.05)

met_prop_df <- met_prop_df %>%
  mutate(Group = factor(Group, levels = names(group_col))) %>%
  mutate(celltype=factor(celltype,levels=names(celltype_col)[names(celltype_col) %in% celltype]))

met_group_summary_df <- met_prop_df %>%
  group_by(Group, celltype) %>%
  summarise(mean_prop = mean(prop), .groups = "drop")

met_plt_group <- ggplot(met_group_summary_df, aes(x = Group, y = mean_prop, fill = celltype)) +
  geom_col(position = "fill", width = 0.75, color = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values=celltype_col)+
  theme(axis.text.x = element_text(angle = 90, hjust = 1),panel.grid.major.x = element_blank()) +
  labs(title = "Mean Microenvironment Proportions by Group",x = NULL,y = "MET Mean Proportion",fill = "Cell Type")

met_plt_sample <- ggplot(met_prop_df, aes(x = Sample, y = prop, fill = celltype)) +
  geom_col(position = "fill", width = 0.85) +
  facet_grid(. ~ Group, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values=celltype_col)+
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),panel.grid.major.x = element_blank(),strip.text = element_text(face = "bold")) +
  labs(title = paste0("Per-Sample Proportions (n >= ", min_cells, " cells)"),x = NULL,y = "MET Proportion",fill = "Cell Type")

#filter rna to matched samples
samples #generated from met filters above

rna_prop_df <- rna@meta.data %>%
  as.data.frame() %>%
  filter(!coarse_celltype %in% exclude_types) %>%
  filter(Sample %in% samples_filt) %>%
  count(Sample, Group, coarse_celltype, name = "n_cells") %>%
  complete(nesting(Sample, Group), coarse_celltype, fill = list(n_cells = 0)) %>%
  group_by(Sample) %>%
  mutate(total_cells = sum(n_cells),prop = n_cells / total_cells) %>%
  ungroup()

rna_prop_df %>%
  distinct(Sample, Group, total_cells) %>%
  count(Group, name = "n_samples_kept")

rna_kw_res <- rna_prop_df %>%
  group_by(coarse_celltype) %>%
  kruskal_test(prop ~ Group) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

rna_dunn_res <- rna_prop_df %>%
  group_by(coarse_celltype) %>%
  dunn_test(prop ~ Group, p.adjust.method = "BH") %>%
  add_significance("p.adj")
rna_dunn_res %>% filter(p.adj < 0.05)

rna_prop_df <- rna_prop_df %>%
  mutate(Group = factor(Group, levels = names(group_col))) %>% 
  mutate(celltype=factor(coarse_celltype,levels=names(celltype_col)[names(celltype_col)%in% coarse_celltype]))

rna_group_summary_df <- rna_prop_df %>%
  group_by(Group, celltype) %>%
  summarise(mean_prop = mean(prop), .groups = "drop")

rna_plt_group <- ggplot(rna_group_summary_df, aes(x = Group, y = mean_prop, fill = celltype)) +
  geom_col(position = "fill", width = 0.75, color = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values=celltype_col)+
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),panel.grid.major.x = element_blank()) +
  labs(title = "Mean Microenvironment Proportions by Group",x = NULL,y = "RNA Mean Proportion",fill = "Cell Type")

rna_plt_sample <- ggplot(rna_prop_df, aes(x = Sample, y = prop, fill = celltype)) +
  geom_col(position = "fill", width = 0.85) +
  facet_grid(. ~ Group, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values=celltype_col)+
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),panel.grid.major.x = element_blank(),strip.text = element_text(face = "bold")) +
  labs(title = paste0("Per-Sample Proportions (n >= ", min_cells, " cells)"),x = NULL,y = "RNA Proportion",fill = "Cell Type")


ggsave(met_plt_group/rna_plt_group,  file=file.path(dir=outdir,filename = "microenv_proportions_by_group.stacked.pdf"),  width = 7,  height = 6)
ggsave(met_plt_sample/rna_plt_sample, file=file.path(dir=outdir,filename = "microenv_proportions_by_sample.stacked.pdf"), width = 14, height = 6)
saveRDS(met_dunn_res,file=file.path(dir=outdir,filename = "microenv_proportions_by_group.met.dunn.rds"))
saveRDS(rna_dunn_res,file=file.path(dir=outdir,filename = "microenv_proportions_by_group.rna.dunn.rds"))
```

Cell type bias per assay
```R
#plot bias of met compared to rna
paired_df <- bind_rows(
  met_prop_df %>% mutate(Assay = "Methylation"),
  rna_prop_df %>% mutate(Assay = "RNA",celltype=coarse_celltype)) %>%
  group_by(Sample, Assay) %>%
  mutate(prop = prop / sum(prop)) %>%
  ungroup()

# 2. Paired Wilcoxon signed-rank test per cell type across matched Samples
bias_stats <- paired_df %>%
  group_by(celltype) %>%
  wilcox_test(prop ~ Assay, paired = TRUE) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

bias_summary <- paired_df %>%
  select(Sample, celltype, Assay, prop) %>%
  pivot_wider(names_from = Assay, values_from = prop, values_fill = 0) %>%
  group_by(celltype) %>%
  summarise(
    mean_prop_Met = mean(Methylation),
    mean_prop_RNA = mean(RNA),
    mean_diff     = mean(Methylation - RNA),
    median_diff   = median(Methylation - RNA),
    log2FC_Met_vs_RNA = log2((mean(Methylation) + 1e-4) / (mean(RNA) + 1e-4)),
    .groups = "drop") %>%
  left_join(bias_stats, by = "celltype") %>%
  arrange(p.adj)

print(bias_summary)

plt_bias <- ggplot(paired_df, aes(x = Assay, y = prop, group = Sample, color = Group)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  scale_fill_manual(values=group_col)+
  scale_color_manual(values=group_col)+
  facet_wrap(~ celltype, scales = "free_y") +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal(base_size = 13) +
  labs(title = "Cell-Type Capture Bias: scRNA vs. scMethylation (Matched Samples)",
  x = NULL,y = "Cell-Type Proportion")

ggsave(plt_bias, filename = file.path(outdir, "assay_celltype_bias.paired.pdf"), width = 12, height = 8)
saveRDS(bias_summary,file=file.path(dir=outdir,filename = "assay_based_celltype_bias.wilcox.rds"))
saveRDS(paired_df,file=file.path(dir=outdir,filename = "assay_based_celltype_bias.counts.rds"))

```

Percent met per group
Treating lumhr and cancer together

Using a lm to address changes in method batch and age

```R

#%met per cell type per group

meta_df <- obj@metadata %>%
  mutate(Group = factor(Group, levels =names(group_col)))

meta_df[meta_df$celltype %in% c("lumhr","cancer"),]$celltype<-"lumhr"


#using a lm to account for covariates
library(dplyr)
library(broom)
library(emmeans)
model_variables=c("Group","Age","batch_method","cg_cov")

# 1. Aggregate to per-sample mean methylation per cell type (prevents cell-level pseudo-replication)
min_cells=1
sample_met_df <- obj@metadata %>%
  mutate(Group  = factor(Group, levels = names(group_col)),
    Age    = as.numeric(Age),
    batch_method  = as.factor(paste(batch,method,sep="_")),
    cg_cov = as.numeric(cg_cov),
    celltype= ifelse(as.character(celltype) == "cancer", "lumhr", as.character(celltype))) %>%
  group_by(Sample, Group, Age, batch_method, celltype) %>%
  summarise(n_cells = n(),
    mean_mcg_pct = mean(mcg_pct, na.rm = TRUE),
    mean_cg_cov = mean(cg_cov, na.rm = TRUE),
    .groups = "drop") %>%
  filter(n_cells >= min_cells)

sample_met_df$Age<-scale(sample_met_df$Age)

# 1. Fit linear model per cell type (each row = 1 Sample, weighted by `n_cells`)
# Add covariates if needed, e.g.: mean_met_pct ~ Group + batch_method + mean_coverage
lm_models <- sample_met_df %>%
  group_by(celltype) %>%
  group_map(~ {
    df <- droplevels(.x)
    terms <- c("Group")
    if (n_distinct(df$Age) > 1)    terms <- c(terms, "Age")
    if (n_distinct(df$batch_method) > 1)  terms <- c(terms, "batch_method")
    fml <- as.formula(paste("mean_mcg_pct ~", paste(terms, collapse = " + ")))
    fit <- lm(fml, data = df, weights = n_cells)
    coefs <- tidy(fit, conf.int = TRUE) %>%mutate(celltype = .y$celltype, formula = deparse(fml))
    emm <- emmeans(fit, ~ Group, weights = "proportional")
    pairs <- pairs(emm, adjust = "none") %>%
      as.data.frame() %>%
      mutate(celltype = .y$celltype)
    list(coefs = coefs, pairs = pairs)
  })

# 3. Table 1: Group effects vs. HBCA (adjusted for Age, batch, and method)
lm_vs_hbca <- bind_rows(lapply(lm_models, `[[`, "coefs")) %>%
  filter(grepl("^Group", term)) %>%
  group_by(term) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  relocate(celltype, term, estimate, std.error, conf.low, conf.high, statistic, p.value, p.adj)

print(lm_vs_hbca %>% filter(celltype == "lumhr"))

# 4. Table 2: All covariate-adjusted pairwise Group comparisons
lm_pairwise <- bind_rows(lapply(lm_models, `[[`, "pairs")) %>%
  group_by(celltype) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  relocate(celltype, contrast, estimate, SE, df, t.ratio, p.value, p.adj)

print(lm_pairwise %>% filter(celltype == "lumhr"))
saveRDS(lm_pairwise,file=file.path(outdir, "global_methylation_pct_by_group_celltype.lm_pairwise.rds"))
saveRDS(lm_models,file=file.path(outdir, "global_methylation_pct_by_group_celltype.lm_allmodels.rds"))

#plot methylation adjusted values
emm_df <- sample_met_df %>%
  group_by(celltype) %>%
  group_map(~ {
    df <- droplevels(.x)
    terms <- c("Group")
    if (n_distinct(df$Age) > 1)    terms <- c(terms, "Age")
    if (n_distinct(df$batch_method) > 1)  terms <- c(terms, "batch_method")    
    fml <- as.formula(paste("mean_mcg_pct ~", paste(terms, collapse = " + ")))
    fit <- lm(fml, data = df, weights = n_cells)
    as.data.frame(emmeans(fit, ~ Group, weights = "proportional")) %>%
      mutate(celltype = .y$celltype)
  }) %>%
  bind_rows()

  sig_brackets <- lm_pairwise %>%
  filter(p.adj < 0.05) %>%
  tidyr::separate(contrast, into = c("group1", "group2"), sep = " - ") %>%
  mutate(
    p.adj.label = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*"
    )
  ) %>%
  left_join(
    emm_df %>% group_by(celltype) %>% summarise(y_max = max(upper.CL, na.rm = TRUE)),
    by = "celltype"
  ) %>%
  group_by(celltype) %>%
  mutate(y.position = y_max + row_number() * 1.8) %>%
  ungroup()

library(ggpubr)

emm_df$celltype<-factor(emm_df$celltype,levels=names(celltype_col))
sig_brackets_gg$celltype<-factor(sig_brackets_gg$celltype,levels=names(celltype_col))
  plt_adj_bars <- ggplot(emm_df, aes(x = Group, y = emmean, fill = Group)) +
  geom_col(width = 0.68, alpha = 0.85, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.22, linewidth = 0.5) +
  facet_wrap(~ celltype, scales = "free_y") +
  scale_fill_manual(values = group_col) + ylim(c(0,100))+
  stat_pvalue_manual(
    sig_brackets,
    label = "p.adj.label",
    tip.length = 0.02,
    size = 4.5,
    inherit.aes = FALSE
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.text = element_text(face = "bold")
  ) +
  labs(
    title = "Covariate-Adjusted Global CpG Methylation (Age + Batch + Method)",
    x = NULL,
    y = "Adjusted Mean mCG (% ± 95% CI)"
  )

ggsave(plt_adj_bars, filename = file.path(outdir, "mcg_pct_adjusted_bars_sig.pdf"), width = 12, height = 8)


```