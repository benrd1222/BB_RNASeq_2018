# Load Libraries and data -----

library(conflicted)
library(DESeq2)
library(tidyverse)
library(EnhancedVolcano)
library("org.Mm.eg.db")
library("biomaRt")
library(circlize)
library(gridtext)
library(clusterProfiler)
library(BiocParallel)
library(VennDiagram)
library(glue)

load("./data/deseq2.dds.Rdata")
# Need to add a little more meta data to the dds object and a different design
dds$sample

dds$diet <- base::factor(
  rep(c("RGD", "HFD"), each = 5),
  levels = c("RGD", "HFD")
)

design(dds) <- ~diet

set.seed(54631)

# conditionally
rm_xy <- FALSE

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

dds <- readRDS("./results/dds.rds")

# Extracting results ----

# There are only two options for the interecept in resultsNames, but I still
# want to make this more flexible so

results_dds_names <- resultsNames(dds)[-(resultsNames(dds) == "Intercept")]

res_list <- map(results_dds_names, ~ results(dds, name = .x))

names(res_list) <- results_dds_names

# Mapping annotations to genes

ensembl <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl")
listensembl <- useEnsembl(biomart = "genes")

gene_annotations <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "mgi_symbol",
    "description",
    "chromosome_name"
  ),
  filters = "mgi_symbol",
  values = rownames(as.data.frame(res_list[[1]])),
  mart = ensembl
)
rm(ensembl, listensembl)
gc()

# Now we map back the found descriptions to the genes
#
# We would also like to keep the chromosome location so as to be able to filter
# out X Y chromosomes due to potentially imbalanced designs related to mouse
# sex, this will be a seperate switchable action that will merge with chromosome
# column and filter by not X or Y
test <- data.frame(
  'mgi_symbol' = rownames(as.data.frame(res_list[[1]]))
)
genes_annot <- full_join(test, gene_annotations, by = "mgi_symbol") |>
  group_by(mgi_symbol) |>
  summarise(
    CombinedDescription = paste(description, collapse = "; ")
  ) |>
  ungroup()

# TO DO: Functionality of xy chromosome filter- kind of broken by my dealing with duplicate descriptions
# filter out xy from out gene annot, but means we need have a step where all the
# genes listed in our filtered annotation are in the overall dds
if (rm_xy == TRUE) {
  genes_annot <- genes_annot |>
    filter(chromosome_name != X | chromosome_name != Y)
}

genes_annot <- as.data.frame(genes_annot)
rownames(genes_annot) <- genes_annot$mgi_symbol

# raw
paths <- paste0("./results/data/", results_dds_names, ".csv")
tmp <- map(
  res_list,
  ~ merge(as.data.frame(.x), genes_annot, by = 'row.names', all = FALSE)
)
walk2(tmp, paths, write.csv)
test <- merge(
  as.data.frame(res_list[[1]]),
  genes_annot,
  by = 'row.names',
  all = FALSE
)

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
cutoff <- 1
res_workable <- list()
for (i in 1:length(res_list_filtered)) {
  tmp <- as.data.frame(res_list_filtered[[i]])
  tmp <- merge(tmp, genes_annot, by = 'row.names', all = FALSE)

  tmp <- tmp |>
    mutate(
      dir = case_when(
        log2FoldChange > cutoff ~ "UP",
        log2FoldChange < -1 * cutoff ~ "DOWN",
        T ~ "NS"
      )
    ) |>
    arrange(desc(log2FoldChange))

  res_workable[[i]] <- tmp
}

names(res_workable) <- results_dds_names

#Volcano Plots:

volcano_annot <- genes_annot[, -2, drop = FALSE]

volcano_dds <- function(x, y, ...) {
  tmp = merge(as.data.frame(x), volcano_annot, by = 'row.names', all = FALSE)

  png(
    sprintf("results/Volcano/%s_.png", y),
    width = 800,
    height = 800,
    units = "px",
    pointsize = 12
  )
  print(EnhancedVolcano(
    tmp,
    lab = tmp[, 1],
    x = 'log2FoldChange',
    y = 'padj',
    pCutoff = 0.05
  ))
  dev.off()
}

walk2(res_list, results_dds_names, ~ volcano_dds(.x, .y, volcano_annot))

# Clustering -------

# for PCAs we need normalized counts and not LFC
rld_all <- rlog(dds, blind = FALSE)
rld_all_df <- as.data.frame(assay(rld_all))
#rld_all_BLIND <- rlog(dds, blind = TRUE)

#NOTE: this will need to be accounted for in the config of the snakemake profile,
# or we iterate on the full design. Also need to consider the metadata wanted in
# the plot, kind of hard to make this super customizable, maybe just keep it
# general for the workflow by only doing a color by intgroup
intgroup = "diet" # some user defined group

PCA_plot_all <- DESeq2::plotPCA(
  rld_all,
  intgroup = intgroup,
  returnData = TRUE,
  ntop = 1000
)
percentVar <- round(100 * attr(PCA_plot_all, "percentVar")) # this is weird, like no point in doing this

PCA <- ggplot(
  PCA_plot_all,
  aes_string(x = "PC1", y = "PC2", color = intgroup, label = intgroup),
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
  ggforce::geom_mark_ellipse(aes_string(label = "NULL", color = intgroup)) +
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

ggsave('results/basic_PCA.jpg', plot = PCA, width = 15, height = 15)

# GSEAs -----------
# Generalize to produce a GSEA for each res_list entry

# In:
# - res_list, res_list names
# - ontology type, default to BP
# Out:
# - ontology rds
# - ontology csv
# - dotplot

# we can definitley walk this if we create a generalist GSEA function
# this utility differs by source of data, from nfcore it is mgi from AGC it is ENSMUNG
# but I can change the AGC workflow to be mgi by this point

gsea_util <- function(result, names, ont = "BP", x = 1) {
  tmp <- as.data.frame(result)
  tmp <- tmp |>
    arrange(desc(log2FoldChange))

  list <- tmp$log2FoldChange
  names(list) <- rownames(tmp)

  bp_param <- SnowParam(
    workers = x,
    type = "SOCK",
    RNGseed = 42,
  )

  gse <- gseGO(
    geneList = list,
    ont = ont,
    keyType = "SYMBOL",
    minGSSize = 3,
    maxGSSize = 800,
    pvalueCutoff = 0.05,
    verbose = TRUE,
    OrgDb = "org.Mm.eg.db",
    pAdjustMethod = "BH",
    seed = TRUE,
    by = "fgsea",
    BPPARAM = bp_param
  )

  saveRDS(gse, glue("./results/GSEA/{name}.rds"))

  write.csv(gse@result, "./Results/GSEA/{name}.csv")

  png(
    "Results/GSEA/dotplo_{name}.png",
    width = 800,
    height = 800,
    units = "px",
    pointsize = 12
  )
  print(dotplot(gse, showCategory = 15, x = "NES"))
  dev.off()
}

# TODO: Confirm works then work on venn diagram generalization
walk2(res_list, res_dds_list, ~ gsea_util(.x, .y, x = 12))

# Venn Diagrams --------------

venn <- function(
  sets,
  cols,
  titles = NULL,
  pos = F,
  dist = F,
  fp = "./venn.png"
) {
  # takes in a list of sets, cols, and titles all of the same length
  # an output file path defaulting to venn.png
  # has adjustable rotation and distance of titles

  #defaults for the titles and the positioning of said titles if not given
  if (length(titles) <= 1) {
    for (i in 1:length(sets)) {
      titles <- append(titles, sprintf("Set%d", i))
    }
  }

  if (length(pos) <= 1) {
    pos = rep(0, length.out = length(sets))
  }
  if (length(dist) <= 1) {
    dist = rep(0.05, length.out = length(sets))
  }

  venn.diagram(
    x = sets,
    category.names = titles,
    filename = fp,
    output = TRUE,

    # Output features
    imagetype = "png",
    height = 880,
    width = 880,
    resolution = 300,
    compression = "lzw",

    # Circles
    lwd = 2,
    lty = 'blank',
    fill = cols,

    # Numbers
    cex = .5,
    fontface = "bold",
    fontfamily = "serif",

    # Set names
    cat.cex = 0.5,
    cat.fontface = "plain",
    cat.default.pos = "outer",
    cat.pos = pos,
    cat.dist = dist,
    cat.fontfamily = "serif"
  )
}

## UP OE vs Control & Young vs Control

set1 <- res_workable$Group_Ntf3_OE_61_vs_Control_61 %>%
  dplyr::filter(dir == "UP")

set2 <- res_workable$Group_WT_10_vs_Control_61 %>%
  dplyr::filter(dir == "UP")

sets <- list(rownames(set1), rownames(set2))

venn(
  sets,
  titles = c("Over Expressor\nvs Control", "Young\nvs Control"),
  cols = c("#C06832", "#C01800"),
  fp = "./Results/UP_same_OE_Young.png"
)

overlap <- data.frame(
  "OE" = set1[
    set1$external_gene_name %in% set2$external_gene_name,
  ]$log2FoldChange,
  "Young" = set2[
    set2$external_gene_name %in% set1$external_gene_name,
  ]$log2FoldChange,
  "external_gene_name" = set2[
    set2$external_gene_name %in% set1$external_gene_name,
  ]$external_gene_name,
  "Description" = set2[set2$description %in% set1$description, ]$description
)

write.csv(overlap, file = "Results/UP_same_OE_Young.csv")


## DOWN OE vs Control & Young vs Control

set1 <- res_workable$Group_Ntf3_OE_61_vs_Control_61 %>%
  dplyr::filter(dir == "DOWN")

set2 <- res_workable$Group_WT_10_vs_Control_61 %>%
  dplyr::filter(dir == "DOWN")

sets <- list(rownames(set1), rownames(set2))

venn(
  sets,
  titles = c("Over Expressor\nvs Control", "Young\nvs Control"),
  cols = c("#007185", "#ACD3A8"),
  fp = "./Results/DOWN_same_OE_Young.png"
)

overlap <- data.frame(
  "OE" = set1[
    set1$external_gene_name %in% set2$external_gene_name,
  ]$log2FoldChange,
  "Young" = set2[
    set2$external_gene_name %in% set1$external_gene_name,
  ]$log2FoldChange,
  "external_gene_name" = set2[
    set2$external_gene_name %in% set1$external_gene_name,
  ]$external_gene_name,
  "Description" = set2[set2$description %in% set1$description, ]$description
)

write.csv(overlap, file = "Results/DOWN_same_OE_Young.csv")
