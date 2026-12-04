# FDgrapher example (R part) for the GermaParl corpus.
# Run after fdgrapher_example.ipynb and after re-encoding the annotated .vrt
# as the CWB corpus GERMA_CLUSTERS (see Readme.md).
# Working directory: examples/germaparl

library(polmineR)
library(future)
source("../../R/fdgrapher.R")


# One-time setup ---------------------------------------------------------------
# Install GermaParl and export it as .vrt (see Readme.md), then continue in Python.
if (FALSE) {
  cwbtools::corpus_install(doi = "10.5281/zenodo.3742113")
  kwic("GERMAPARL", "Test")
}


# Configuration ----------------------------------------------------------------
options("polmineR.mc" = TRUE)
options("polmineR.cores" = max(1, availableCores() - 2))

cfg <- fd_config(
  corpus = "GERMA_CLUSTERS",
  # subcorpus -> s-attribute (see s_attributes("GERMA_CLUSTERS"))
  meta_s_att = list(
    "1990" = "decade", "2000" = "decade", "2010" = "decade",
    "CDU" = "party", "SPD" = "party", "FDP" = "party", "GRUENE" = "party", "LINKE" = "party"
  ),
  # subcorpus -> cluster p-attribute (see p_attributes("GERMA_CLUSTERS"))
  meta_p_att = list(
    "1990" = "dcluster", "2000" = "dcluster", "2010" = "dcluster",
    "CDU" = "pcluster", "SPD" = "pcluster", "FDP" = "pcluster", "GRUENE" = "pcluster", "LINKE" = "pcluster"
  ),
  cluster_words_file = "output/meta_cluster_words.json",
  output_dir = "output",
  # compare decades with the previous one instead of the whole corpus
  keyness_comparisons = list("2000" = "1990", "2010" = "2000"),
  method_keywords = "ll",
  method_collocs = "ll",
  keyness_threshold = 3.84,
  t_sim = 0.25
)


# Check the annotated corpus ---------------------------------------------------
test_cluster <- read_csv("output/t_clusters_LINKE.csv", show_col_types = FALSE)$label[[1]]
kwic(
  cfg$corpus,
  paste0("[pcluster = '", gsub("|", "\\|", test_cluster, fixed = TRUE), "']"),
  s_attributes = "party",
  cqp = TRUE
)


# Compute statistics and FDgraphs ----------------------------------------------
# writes output/FDgraphs/FDgraph_<meta>_<t_sim>.html
run_fdgrapher(cfg)


# Name recurring communities ---------------------------------------------------
# Once you recognise recurring communities in the FDgraphs, name them and give
# one cluster of each as an anchor. Named communities get consistent colours
# and a legend. These example anchors will not exist in your clusters.
communities <- list(
  "1990" = c(
    "1_Example1" = "90_Chance|Gelegenheit",
    "2_Example2" = "90_Gewinn|Vorteil|Nutzen",
    "3_Example3" = "90_Familien|Jugendlichen|Eltern"
  ),
  "2000" = c(
    "1_Example1" = "00_Möglichkeit|Chance|Gelegenheit",
    "2_Example2" = "00_Vorteil|Preis|Effekt",
    "3_Example3" = "00_Eltern|Familien|Kindern"
  ),
  "2010" = c(
    "1_Example1" = "10_Möglichkeit|Chance|Gelegenheit",
    "2_Example2" = "10_Bonus|Abschlag|Rabatt",
    "3_Example3" = "10_Kinder|Kindern"
  )
)
for (meta in names(communities)) {
  fix_groups(cfg, meta, communities[[meta]])
}
