# FDgrapher: R part of the pipeline.
#
# Computes keywords, collocations and cluster frequencies on the
# cluster-annotated CWB corpus (via polmineR) and turns them into FDgraphs.
# Source this file and create a configuration with fd_config().
# polmineR is only needed by the functions that query the corpus.

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})


# Configuration ----------------------------------------------------------------

#' @param corpus Name of the cluster-annotated CWB corpus.
#' @param meta_s_att Named list: subcorpus -> s-attribute (e.g. "CDU" = "party").
#' @param meta_p_att Named list: subcorpus -> cluster p-attribute (e.g. "CDU" = "pcluster").
#' @param cluster_words_file JSON written by fdgrapher.export_cluster_words().
#' @param output_dir Directory with the t_clusters_*.csv files; all output goes here.
#' @param keyness_comparisons Named list: subcorpus -> reference subcorpus (same
#'   s-attribute). Subcorpora without an entry are compared to the whole corpus.
#' @param method_keywords,method_collocs polmineR statistic ("ll", "chisquare", ...).
#' @param keyness_threshold Minimum keyness for a word to count as a keyword
#'   (3.84 is the critical value for ll/chisquare at p < 0.05).
#' @param t_sim Minimum cosine similarity to the thematic centroid for a cluster
#'   to become a node (independent of the Python t_sim used for the centroid).
#' @param min_weight Edges need a collocation statistic above this value. Signed
#'   statistics such as polmineR's ll are negative for pairs that occur less often
#'   than expected; these are dropped by the default of 0.
fd_config <- function(corpus,
                      meta_s_att,
                      meta_p_att,
                      cluster_words_file,
                      output_dir = "output",
                      keyness_comparisons = list(),
                      method_keywords = "ll",
                      method_collocs = "ll",
                      keyness_threshold = 3.84,
                      window = 5L,
                      t_sim = 0.25,
                      min_weight = 0,
                      max_edges_per_node = 20L,
                      tooltip_words = 15L,
                      seed = 1L) {
  stopifnot(setequal(names(meta_s_att), names(meta_p_att)))
  dir.create(file.path(output_dir, "FDgraphs"), recursive = TRUE, showWarnings = FALSE)
  list(
    corpus = corpus,
    meta_s_att = meta_s_att,
    meta_p_att = meta_p_att,
    cluster_words = jsonlite::read_json(cluster_words_file, simplifyVector = TRUE),
    output_dir = output_dir,
    keyness_comparisons = keyness_comparisons,
    method_keywords = method_keywords,
    method_collocs = method_collocs,
    keyness_threshold = keyness_threshold,
    window = window,
    t_sim = t_sim,
    min_weight = min_weight,
    max_edges_per_node = max_edges_per_node,
    tooltip_words = tooltip_words,
    seed = seed
  )
}

output_file <- function(cfg, ...) {
  file.path(cfg$output_dir, paste0(...))
}

t_sim_tag <- function(t_sim) {
  gsub(".", "", as.character(t_sim), fixed = TRUE)
}

# Name of the column holding a polmineR statistic, with a helpful error if missing.
stat_column <- function(df, method) {
  if (!method %in% names(df)) {
    stop("Column '", method, "' not found. Available columns: ",
         paste(names(df), collapse = ", "), call. = FALSE)
  }
  method
}


# Corpus statistics (polmineR) -------------------------------------------------

subcorpus <- function(cfg, meta, p_attribute = NULL) {
  s_att <- cfg$meta_s_att[[meta]]
  part <- polmineR::partition(cfg$corpus, def = setNames(list(meta), s_att))
  if (!is.null(p_attribute)) part <- polmineR::enrich(part, p_attribute = p_attribute)
  part
}

compute_keywords <- function(cfg, meta) {
  if (meta %in% names(cfg$keyness_comparisons)) {
    reference <- subcorpus(cfg, cfg$keyness_comparisons[[meta]], "word")
    included <- FALSE
  } else {
    reference <- cfg$corpus
    included <- TRUE
  }
  keywords <- polmineR::features(
    subcorpus(cfg, meta, "word"),
    reference,
    method = cfg$method_keywords,
    included = included
  )
  saveRDS(keywords, output_file(cfg, "keywords_", meta, ".rds"))
  keywords
}

compute_collocations <- function(cfg, meta) {
  p_att <- cfg$meta_p_att[[meta]]
  collocs <- polmineR::Cooccurrences(
    subcorpus(cfg, meta, p_att),
    p_attribute = p_att,
    left = cfg$window,
    right = cfg$window
  )
  # these modify the object in place
  switch(cfg$method_collocs,
    ll = polmineR::ll(collocs),
    pmi = polmineR::pmi(collocs),
    chisquare = polmineR::chisquare(collocs),
    t_test = polmineR::t_test(collocs),
    stop("Unknown collocation statistic: ", cfg$method_collocs, call. = FALSE)
  )
  polmineR::decode(collocs)
  saveRDS(collocs, output_file(cfg, "collocs_", meta, ".rds"))
  collocs
}

# Frequency per million words of every word of every cluster of a subcorpus.
compute_cluster_frequencies <- function(cfg, meta) {
  part <- subcorpus(cfg, meta)
  cluster_freq <- map(cfg$cluster_words[[meta]], function(words) {
    freq_df <- tibble::as_tibble(polmineR::count(part, query = words, cqp = FALSE))
    freq_df$freq <- round(freq_df$freq * 1e6, 2)
    freq_df
  })
  saveRDS(cluster_freq, output_file(cfg, "cluster_freq_", meta, ".rds"))
  cluster_freq
}


# FDgraph construction ---------------------------------------------------------

cluster_tooltip <- function(words, keyword_hits, keyword_stat, freq_df, n_top = 15L) {
  hits <- keyword_hits %>%
    filter(word %in% words) %>%
    arrange(desc(.data[[keyword_stat]]))
  n_key <- nrow(hits)
  key_lines <- paste(hits$word, round(hits[[keyword_stat]], 2), sep = ": ")
  freq_lines <- if (is.null(freq_df)) character(0) else {
    top <- freq_df %>% arrange(desc(freq)) %>% head(n_top)
    paste(top$query, top$freq, sep = ": ")
  }
  paste0(
    "<i>n = ", length(words), "</i><br>",
    "<b>Keyness (", toupper(keyword_stat), ") n_key = ", n_key, " = ",
    round(n_key / length(words) * 100, 2), " %</b><br>",
    paste(head(key_lines, n_top), collapse = "<br>"),
    "<br><br><b>Frequency</b><br>",
    paste(freq_lines, collapse = "<br>")
  )
}

#' Nodes (clusters) and edges (collocations between clusters) of an FDgraph.
#'
#' @param collocs Collocation table with columns a_<p_att>, b_<p_att> and colloc_stat.
#' @param keywords Keyword table with columns word and keyword_stat.
#' @param cluster_freq Named list: cluster id -> frequency table (query, freq).
#' @param clusters Thematic similarity table (label, cluster) from Python.
#' @param cluster_words Named list: cluster id -> words.
fdgraph_from_data <- function(collocs, keywords, cluster_freq, clusters, cluster_words,
                              p_att, colloc_stat, keyword_stat, keyness_threshold,
                              tooltip_words = 15L) {
  column_a <- paste0("a_", p_att)
  column_b <- paste0("b_", p_att)
  colloc_stat <- stat_column(collocs, colloc_stat)
  keyword_stat <- stat_column(keywords, keyword_stat)
  label_to_id <- setNames(as.character(clusters$cluster), clusters$label)
  label_to_id <- label_to_id[!duplicated(names(label_to_id))]

  t_collocs <- collocs %>%
    filter(.data[[column_a]] != "-", .data[[column_b]] != "-") %>%
    mutate(
      a_id = unname(label_to_id[.data[[column_a]]]),
      b_id = unname(label_to_id[.data[[column_b]]])
    ) %>%
    filter(!is.na(a_id), !is.na(b_id))

  keyword_hits <- keywords %>% filter(.data[[keyword_stat]] >= keyness_threshold)
  nodes <- t_collocs %>%
    distinct(a_id, .keep_all = TRUE) %>%
    transmute(id = a_id, label = .data[[column_a]])
  nodes$title <- map_chr(nodes$id, function(id) {
    cluster_tooltip(cluster_words[[id]], keyword_hits, keyword_stat, cluster_freq[[id]], tooltip_words)
  })

  edges <- t_collocs %>% transmute(from = a_id, to = b_id, value = .data[[colloc_stat]])
  list(nodes, edges)
}

build_fdgraph <- function(cfg, meta) {
  collocs <- tibble::as_tibble(readRDS(output_file(cfg, "collocs_", meta, ".rds"))@stat)
  keywords <- readRDS(output_file(cfg, "keywords_", meta, ".rds"))@stat
  nodes_edges <- fdgraph_from_data(
    collocs = collocs,
    keywords = keywords,
    cluster_freq = readRDS(output_file(cfg, "cluster_freq_", meta, ".rds")),
    clusters = read_csv(output_file(cfg, "t_clusters_", meta, ".csv"), show_col_types = FALSE),
    cluster_words = cfg$cluster_words[[meta]],
    p_att = cfg$meta_p_att[[meta]],
    colloc_stat = cfg$method_collocs,
    keyword_stat = cfg$method_keywords,
    keyness_threshold = cfg$keyness_threshold,
    tooltip_words = cfg$tooltip_words
  )
  saveRDS(nodes_edges, output_file(cfg, "fdgraph_", meta, ".rds"))
  nodes_edges
}


# Communities and visualisation ------------------------------------------------

#' Spinglass communities, computed per connected component (spinglass
#' fails on disconnected graphs). Edge weights are taken from edges$weight.
detect_communities <- function(nodes, edges, seed = 1L) {
  g <- igraph::graph_from_data_frame(
    edges %>% select(from, to, weight),
    directed = TRUE,
    vertices = nodes %>% select(id)
  )
  comps <- igraph::components(g, mode = "weak")
  group <- integer(igraph::vcount(g))
  next_group <- 0L
  set.seed(seed)
  for (comp in order(-comps$csize)) {
    members <- which(comps$membership == comp)
    if (length(members) == 1) {
      membership <- 1L
    } else {
      sub <- igraph::induced_subgraph(g, members)
      membership <- as.integer(igraph::membership(igraph::cluster_spinglass(sub)))
    }
    group[members] <- membership + next_group
    next_group <- next_group + max(membership)
  }
  group
}

#' Keep clusters similar to the thematic centroid, renumber nodes, keep the
#' strongest edges per node and detect communities.
frame_graph <- function(nodes, edges, t_clusters, t_sim, max_edges_per_node = 20L, seed = 1L,
                        min_weight = 0) {
  t_clusters <- t_clusters %>% filter(thematic_similarity >= t_sim)
  nodes <- nodes %>%
    inner_join(t_clusters %>% select(label, n_words), by = "label") %>%
    mutate(old_id = as.integer(id)) %>%
    distinct(old_id, .keep_all = TRUE) %>%
    arrange(old_id) %>%
    mutate(id = row_number())

  new_id <- setNames(nodes$id, nodes$old_id)
  edges <- edges %>%
    mutate(
      from = unname(new_id[as.character(as.integer(from))]),
      to = unname(new_id[as.character(as.integer(to))])
    ) %>%
    filter(!is.na(from), !is.na(to)) %>%
    select(from, to, weight = value) %>%
    filter(weight > min_weight) %>%
    arrange(from, to) %>%
    group_by(from) %>%
    slice_max(order_by = weight, n = max_edges_per_node) %>%
    ungroup()

  nodes <- nodes %>%
    select(id, label, title, n_words) %>%
    mutate(shape = case_when(n_words >= 200 ~ "star", n_words >= 100 ~ "diamond", TRUE ~ "dot"))
  nodes$group <- detect_communities(nodes, edges, seed)
  list(nodes, edges %>% rename(value = weight))
}

# vis.js default group colours: border, background, highlight background
GROUP_PALETTE <- list(
  c("#2B7CE9", "#97C2FC", "#D2E5FF"),
  c("#FFA500", "#FFFF00", "#FFFFA3"),
  c("#FA0A10", "#FB7E81", "#FFAFB1"),
  c("#41A906", "#7BE141", "#A1EC76"),
  c("#E129F0", "#EB7DF4", "#F0B3F5"),
  c("#7C29F0", "#AD85E4", "#D3BDF0"),
  c("#C37F00", "#FFA807", "#FFCA66"),
  c("#4220FB", "#6E6EFD", "#9B9BFD"),
  c("#FD5A77", "#FFC0CB", "#FFD1D9"),
  c("#4AD63A", "#C2FABC", "#E6FFE3")
)

#' Interactive network; named groups get a palette colour and a legend entry.
fdgraph_widget <- function(nodes, edges, groups = character(0), palette = GROUP_PALETTE) {
  stopifnot(length(groups) <= length(palette))
  widget <- visNetwork::visNetwork(nodes, edges, height = "1250px", width = "100%") %>%
    visNetwork::visIgraphLayout(layout = "layout_with_mds") %>%
    visNetwork::visOptions(
      highlightNearest = list(enabled = TRUE, degree = 1, hover = FALSE, labelOnly = FALSE),
      nodesIdSelection = TRUE
    ) %>%
    visNetwork::visEdges(scaling = list(max = 5), color = list(opacity = 0.6), smooth = TRUE) %>%
    visNetwork::visPhysics(
      solver = "forceAtlas2Based",
      forceAtlas2Based = list(springConstant = 0.785),
      stabilization = FALSE
    ) %>%
    visNetwork::visNodes(font = list(size = 14, strokeWidth = 4), size = 11)

  for (i in seq_along(groups)) {
    colors <- palette[[i]]
    highlight <- list(border = colors[1], background = colors[3])
    widget <- widget %>% visNetwork::visGroups(
      groupname = groups[[i]],
      color = list(border = colors[1], background = colors[2], highlight = highlight, hover = highlight)
    )
  }
  if (length(groups) > 0) widget <- widget %>% visNetwork::visLegend(width = 0.08, position = "right")

  widget %>%
    visNetwork::visConfigure(enabled = TRUE) %>%
    visNetwork::visInteraction(navigationButtons = TRUE, multiselect = TRUE) %>%
    visNetwork::visLayout(randomSeed = 1)
}

save_widget <- function(widget, path) {
  path <- normalizePath(path, mustWork = FALSE)
  visNetwork::visSave(widget, path)
  # the html file is self-contained; visSave leaves its dependency folder behind
  unlink(paste0(tools::file_path_sans_ext(path), "_files"), recursive = TRUE)
}

visualize_frame <- function(cfg, meta) {
  nodes_edges <- readRDS(output_file(cfg, "fdgraph_", meta, ".rds"))
  t_clusters <- read_csv(output_file(cfg, "t_clusters_", meta, ".csv"), show_col_types = FALSE)
  graph <- frame_graph(
    nodes_edges[[1]], nodes_edges[[2]], t_clusters,
    cfg$t_sim, cfg$max_edges_per_node, cfg$seed, cfg$min_weight
  )
  message(meta, ": ", n_distinct(graph[[1]]$group), " communities")

  tag <- t_sim_tag(cfg$t_sim)
  saveRDS(graph, output_file(cfg, "t_clusters_", meta, "_", tag, "_visualisation.rds"))
  save_widget(
    fdgraph_widget(graph[[1]], graph[[2]]),
    output_file(cfg, "FDgraphs/FDgraph_", meta, "_", tag, ".html")
  )
  invisible(graph)
}

#' Rename communities after an anchor cluster each.
#' @param communities Named character vector/list: community name -> anchor cluster label.
name_communities <- function(nodes, communities) {
  original <- as.character(nodes$group)
  group <- original
  used <- character(0)
  for (name in names(communities)) {
    anchor <- communities[[name]]
    anchor_group <- original[nodes$label == anchor]
    if (length(anchor_group) == 0) {
      warning("Anchor cluster '", anchor, "' of community '", name, "' is not in the graph.", call. = FALSE)
      next
    }
    if (anchor_group[1] %in% used) {
      warning("Community '", name, "' shares its group with an earlier community.", call. = FALSE)
    }
    used <- c(used, anchor_group[1])
    group[original == anchor_group[1]] <- name
  }
  nodes$group <- group
  nodes
}

#' Re-draw an FDgraph with named, coloured communities.
fix_groups <- function(cfg, meta, communities, palette = GROUP_PALETTE) {
  tag <- t_sim_tag(cfg$t_sim)
  graph <- readRDS(output_file(cfg, "t_clusters_", meta, "_", tag, "_visualisation.rds"))
  nodes <- name_communities(graph[[1]], communities) %>% arrange(group, label)
  edges <- graph[[2]]

  saveRDS(list(nodes, edges), output_file(cfg, "t_clusters_", meta, "_", tag, "_visualisation_fixed_groups.rds"))
  save_widget(
    fdgraph_widget(nodes, edges, groups = names(communities), palette = palette),
    output_file(cfg, "FDgraphs/FDgraph_", meta, "_", tag, "_fixed_groups.html")
  )
  invisible(list(nodes, edges))
}


# Whole pipeline ---------------------------------------------------------------

run_fdgrapher <- function(cfg, metas = names(cfg$meta_s_att)) {
  for (meta in metas) {
    message("Processing ", meta)
    compute_keywords(cfg, meta)
    compute_collocations(cfg, meta)
    compute_cluster_frequencies(cfg, meta)
    build_fdgraph(cfg, meta)
    visualize_frame(cfg, meta)
  }
}
