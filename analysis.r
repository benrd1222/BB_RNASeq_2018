# Load Libraries and data -----

library(conflicted)
library(DESeq2)
library(tidyverse)
library(EnhancedVolcano)
renv::install("bioc::BSgenome.Mmusculus.UCSC.mm39")
library("BSgenome.Mmusculus.UCSC.mm39")

library("AnnotationDbi")

load("./data/deseq2.dds.Rdata")
# Need to add a little more meta data to the dds object and a different design
dds$sample

dds$diet <- base::factor(rep(c("RGD", "HFD"), each = 5),levels=c("RGD", "HFD"))

design(dds)<- ~ diet

set.seed(54631)

# data organization ----

directories <- c(
  "./results",
  "./results/data",
  "./results/volcano",
  "./results/GSEA"
)

if (all(dir.exists(directories)) != TRUE) {
  for (i in 1:length(directories)) {
    if (!dir.exists(directories[i])) {
      dir.create(directories[i])
    }
  }
}


# Run DESeq2 ------

# smallestGroupSize <- 5 # the minimal number of samples where a non-zero count would be interesting
# dds <- dds[rowSums(counts(dds) >= 10) >= smallestGroupSize, ]
# 
# dds <- DESeq(dds)
# 
# saveRDS(dds,"./results/dds.rds")

dds<-readRDS("./results/dds.rds")


res<-results(dds,contrast = c("diet","HFD","RGD"))

# Extracting results ----

# There are only two options for the interecept in resultsNames, but I still
# want to make this more flexible so

results_dds_names <- resultsNames(dds)[-(resultsNames(dds)=="Intercept")]

res_list <- map(results_dds_names, ~ results(dds, name = .x))

names(res_list) <- results_dds_names

# This mapping lets us get a nice list of the group comparisons
# tacking on gene names to the results

genes_annot <- annot_gene_info[, 3:4] # this is just the external gene name and the description
rownames(genes_annot) <- annot_gene_info[, 1]

# but this makes it not a DDS object so I only want to temporarily do this as I save it
# I can do it permanently to the res_workable file
# merge(as.data.frame(res_list[[1]]),genes_annot,by='row.names', all=FALSE)

# raw
paths <- paste0("./results/data/", results_dds_names, ".csv")
tmp <- map(
  res_list,
  ~ merge(as.data.frame(.x), genes_annot, by = 'row.names', all = FALSE)
)
walk2(tmp, paths, write.csv)

#filtered
res_list_filtered <- map(res_list, ~ .x[.x$padj < 0.05 & !is.na(.x$padj), ])
tmp <- map(
  res_list_filtered,
  ~ merge(as.data.frame(.x), genes_annot, by = 'row.names', all = FALSE)
)

paths_filtered <- paste0(
  "./results/data/",
  results_dds_names,
  "_filtered_padj05.csv"
)

walk2(tmp, paths_filtered, write.csv)


# summary of filtered

summarize_dds_res <- function(x, y) {
  sink(sprintf("results/data/%s_filtered_summary.txt", y))
  print(summary(x))
  sink()
}

walk2(res_list_filtered, results_dds_names, summarize_dds_res)

# Making the results into filtered, ordered, and annotated dataframes
cutoff <- 0.5
res_workable <- list()
for (i in 1:length(res_list_filtered)) {
  tmp <- as.data.frame(res_list_filtered[[i]])
  tmp <- merge(tmp, genes_annot, by = 'row.names', all = FALSE)
  
  tmp <- tmp %>%
    mutate(
      dir = case_when(
        log2FoldChange > cutoff ~ "UP",
        log2FoldChange < -1 * cutoff ~ "DOWN",
        T ~ "NS"
      )
    ) %>%
    arrange(desc(log2FoldChange))
  
  res_workable[[i]] <- tmp
}

names(res_workable) <- results_dds_names

#Volcano Plots:

genes_annot <- annot_gene_info[, 3, drop = FALSE]
rownames(genes_annot) <- annot_gene_info[, 1]

volcano_dds <- function(x, y, ...) {
  tmp = merge(as.data.frame(x), genes_annot, by = 'row.names', all = FALSE)
  
  png(
    sprintf("results/Volcano/%s_.png", y),
    width = 800,
    height = 800,
    units = "px",
    pointsize = 12
  )
  print(EnhancedVolcano(
    tmp,
    lab = tmp$external_gene_name,
    x = 'log2FoldChange',
    y = 'padj',
    pCutoff = 0.05
  ))
  dev.off()
}

walk2(res_list, results_dds_names, ~ volcano_dds(.x, .y, genes_annot))

# Clustering -------

# for PCAs we need normalized counts and not LFC
rld_all <- rlog(dds, blind = FALSE)
rld_all_df <- as.data.frame(assay(rld_all))
#rld_all_BLIND <- rlog(dds, blind = TRUE)

PCA_plot_all <- plotPCA(
  rld_all,
  intgroup = "Group",
  returndata = TRUE,
  ntop = 1000
)
percentVar <- round(100 * attr(PCA_plot_all, "percentVar")) # this is weird, like no point in doing this

# we ordered everything the same so we can just slap extra metadata on here, which
# is why we seperated meta group
PCA_plot_all$Genotype <- meta$Genotype
PCA_plot_all$Age <- meta$Age
PCA_plot_all$Strain <- meta$Strain
PCA_plot_all$Group <- sub("_(?!.*_)", " ", PCA_plot_all$Group, perl = TRUE)

# could be interesting to plot some of the actual genes on here

PCA_group <- ggplot(
  PCA_plot_all,
  aes(x = PC1, y = PC2, color = Group, label = Genotype)
) +
  geom_point(size = 5) +
  scale_x_continuous(
    name = paste0("PC1: ", percentVar[1], "% variance"),
    limits = c(-20, 20)
  ) +
  scale_y_continuous(
    name = paste0("PC2: ", percentVar[2], "% variance"),
    limits = c(-20, 20)
  ) +
  coord_fixed() +
  ggforce::geom_mark_ellipse(aes(label = NULL, color = Group)) +
  geom_text_repel(
    size = 7,
    vjust = "inward",
    hjust = "inward",
    show.legend = FALSE,
    point.padding = 10
  ) +
  ggtitle("PCA") +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(
    axis.text = element_text(size = 20),
    axis.title = element_text(size = 25),
    title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 20)
  )
PCA_group

ggsave('results/Group_PCA.jpg', plot = PCA_group, width = 15, height = 15)

# we can see here that the the two middle aged groups are not very different
# whereas the middle aged compared to the young are quite different
