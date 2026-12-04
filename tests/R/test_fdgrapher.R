# Run from the repository root: Rscript -e 'testthat::test_dir("tests/R")'
library(testthat)
source(file.path(testthat::test_path(), "..", "..", "R", "fdgrapher.R"), chdir = FALSE)

clusters <- tibble::tibble(
  label = c("90_Arbeit|Beruf", "90_Lohn|Gehalt", "90_Regen|Wind", "90_Kind|Eltern", "90_Haus|Wohnung"),
  cluster = c(0L, 1L, 2L, 3L, 4L),
  n_words = c(250L, 120L, 2L, 2L, 2L),
  thematic_similarity = c(0.9, 0.7, 0.05, 0.4, 0.3)
)
cluster_words <- list(
  "0" = c("Arbeit", "Beruf"), "1" = c("Lohn", "Gehalt"), "2" = c("Regen", "Wind"),
  "3" = c("Kind", "Eltern"), "4" = c("Haus", "Wohnung")
)
pairs <- tibble::tribble(
  ~a, ~b, ~ll,
  "90_Arbeit|Beruf", "90_Lohn|Gehalt", 50,
  "90_Lohn|Gehalt", "90_Arbeit|Beruf", 50,
  "90_Arbeit|Beruf", "90_Regen|Wind", 4,
  "90_Regen|Wind", "90_Arbeit|Beruf", 4,
  "90_Kind|Eltern", "90_Haus|Wohnung", 12,
  "90_Haus|Wohnung", "90_Kind|Eltern", 12,
  "90_Arbeit|Beruf", "-", 99,
  "-", "90_Arbeit|Beruf", 99
)
collocs <- pairs %>% rename(a_dcluster = a, b_dcluster = b)
keywords <- tibble::tibble(word = c("Arbeit", "Lohn", "Beruf", "Regen"), ll = c(20, 10, 2, 30))
cluster_freq <- list("0" = tibble::tibble(query = c("Arbeit", "Beruf"), freq = c(100, 5)))

make_graph <- function(stat = "ll") {
  fdgraph_from_data(collocs, keywords, cluster_freq, clusters, cluster_words,
                    p_att = "dcluster", colloc_stat = stat, keyword_stat = "ll",
                    keyness_threshold = 3.84)
}

test_that("fdgraph_from_data drops unannotated tokens and maps labels to ids", {
  graph <- make_graph()
  nodes <- graph[[1]]
  edges <- graph[[2]]
  expect_setequal(nodes$id, c("0", "1", "2", "3", "4"))
  expect_false(any(c(edges$from, edges$to) == "-" | is.na(c(edges$from, edges$to))))
  expect_equal(nrow(edges), 6)
  expect_equal(edges$value[edges$from == "0" & edges$to == "1"], 50)
})

test_that("tooltips list keywords above the threshold and frequencies", {
  title <- make_graph()[[1]] %>% filter(id == "0") %>% pull(title)
  expect_match(title, "n = 2", fixed = TRUE)
  expect_match(title, "Keyness (LL) n_key = 1 = 50 %", fixed = TRUE)
  expect_match(title, "Arbeit: 20<br><br><b>Frequency</b><br>Arbeit: 100<br>Beruf: 5", fixed = TRUE)
})

test_that("a missing statistic column gives a clear error", {
  expect_error(make_graph("pmi"), "Column 'pmi' not found")
})

test_that("frame_graph filters by t_sim and handles disconnected graphs", {
  graph <- make_graph()
  framed <- frame_graph(graph[[1]], graph[[2]], clusters, t_sim = 0.25)
  nodes <- framed[[1]]
  edges <- framed[[2]]

  expect_equal(nodes$label, clusters$label[c(1, 2, 4, 5)])
  expect_equal(nodes$id, 1:4)
  expect_equal(nodes$shape, c("star", "diamond", "dot", "dot"))
  expect_true(all(c(edges$from, edges$to) %in% nodes$id))
  # two components -> at least two communities, never shared across components
  expect_false(any(nodes$group[1:2] %in% nodes$group[3:4]))
})

test_that("frame_graph keeps only the strongest edges per node", {
  graph <- make_graph()
  framed <- frame_graph(graph[[1]], graph[[2]], clusters, t_sim = 0, max_edges_per_node = 1)
  expect_equal(framed[[2]] %>% count(from) %>% pull(n) %>% max(), 1)
  expect_equal(framed[[2]]$value[framed[[2]]$from == 1], 50)
})

test_that("frame_graph drops negative associations", {
  graph <- make_graph()
  graph[[2]]$value[graph[[2]]$from == "0" & graph[[2]]$to == "1"] <- -50
  framed <- frame_graph(graph[[1]], graph[[2]], clusters, t_sim = 0)
  expect_true(all(framed[[2]]$value > 0))
  expect_false(any(framed[[2]]$from == 1 & framed[[2]]$to == 2))
})

test_that("communities are reproducible", {
  graph <- make_graph()
  a <- frame_graph(graph[[1]], graph[[2]], clusters, t_sim = 0, seed = 3)
  b <- frame_graph(graph[[1]], graph[[2]], clusters, t_sim = 0, seed = 3)
  expect_equal(a[[1]]$group, b[[1]]$group)
})

test_that("name_communities renames anchored groups and warns on unknown anchors", {
  nodes <- tibble::tibble(label = c("a", "b", "c"), group = c(1L, 1L, 2L))
  named <- name_communities(nodes, list("1_Work" = "b", "2_Family" = "c"))
  expect_equal(named$group, c("1_Work", "1_Work", "2_Family"))
  expect_warning(name_communities(nodes, list("X" = "zzz")), "not in the graph")
})

test_that("visualize_frame and fix_groups write html files", {
  dir <- withr::local_tempdir()
  cfg <- list(output_dir = dir, t_sim = 0.25, max_edges_per_node = 20L, seed = 1L, min_weight = 0)
  dir.create(file.path(dir, "FDgraphs"))
  readr::write_csv(clusters, file.path(dir, "t_clusters_1990.csv"))
  saveRDS(make_graph(), file.path(dir, "fdgraph_1990.rds"))

  visualize_frame(cfg, "1990")
  fixed <- fix_groups(cfg, "1990", list("1_Work" = "90_Arbeit|Beruf"))

  expect_true(file.exists(file.path(dir, "FDgraphs", "FDgraph_1990_025.html")))
  expect_true(file.exists(file.path(dir, "FDgraphs", "FDgraph_1990_025_fixed_groups.html")))
  expect_true("1_Work" %in% fixed[[1]]$group)
  expect_false(dir.exists(file.path(dir, "FDgraphs", "FDgraph_1990_025_files")))
})
