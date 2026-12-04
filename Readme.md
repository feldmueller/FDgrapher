# Frame and Discourse Grapher (FDgrapher)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18274343.svg)](https://doi.org/10.5281/zenodo.18274343)

The Frame and Discourse Grapher (FDgrapher) is a result of my PhD thesis ("Das Framing von Extremismusvarianten im medialen Diskurs der Jahre 1999 – 2021. Eine corpus-driven Methode zur Erschließung und Visualisierung semantischer Frames", handed in on 28.03.2024 at Leipzig University), published open access as:

> Feldmüller, Tim. 2026. *Das Framing von Extremismusvarianten im medialen Diskurs der Jahre 1999–2021: Eine corpus-driven Methode zur Erschließung und Visualisierung semantischer Frames* (Frame-Based Approaches to Semantics 2). Berlin: Language Science Press. DOI: [10.5281/zenodo.18274343](https://doi.org/10.5281/zenodo.18274343)

If you use FDgrapher, please cite this book.

## Repository layout

* `src/fdgrapher/`: Python package (corpus streaming, word embedding clusters, thematic centroid, corpus annotation)
* `R/fdgrapher.R`: R functions (keywords, collocations, cluster frequencies, FDgraphs)
* `examples/germaparl/`: example notebook and R script using the GermaParl corpus
* `tests/`: tests for both parts

## Installation

* clone this repository and create a new **Python 3.9** environment (the gensim fork used by TWEC does not run on newer Python versions)
* build the gensim fork that [TWEC](https://github.com/valedica/twec) needs: `scripts/install_gensim_fork.sh`
    * installing the fork directly from git silently produces a pure-Python build that trains about 1000× slower
* install the Python requirements from the repository root: `pip install -r requirements.txt` (the `fdgrapher` package, TWEC and the pinned libraries)
    * if you bring your own Word2Vec models, `pip install -e .` is sufficient (Python ≥ 3.9, gensim 3 or 4)
* install the [Corpus Workbench](https://cwb.sourceforge.io) (CWB). You can find an excellent (German) tutorial [here](https://www.bubenhofer.com/korpuslinguistik/kurs/index.php?id=cwb_start.html).
* install the R packages: `install.packages(c("polmineR", "future", "dplyr", "purrr", "readr", "tibble", "jsonlite", "igraph", "visNetwork"))`
    * cwbtools (only used to download GermaParl in the example) is currently not on CRAN for R 4.5; alternatively, extract the corpus tarball yourself and point `CORPUS_REGISTRY` to its registry directory
    * saving the FDgraphs as standalone HTML files needs [pandoc](https://pandoc.org)

## Prerequisites

* trained Word2Vec Word Embedding Models, one per subcorpus
    * in the provided example, you can train models using [TWEC](https://github.com/valedica/twec)
* a CWB corpus
    * in the provided example, you can download the (German) GermaParl corpus (v1.0.6, CC BY 4.0) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3742113.svg)](https://doi.org/10.5281/zenodo.3742113) via polmineR [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4042093.svg)](https://doi.org/10.5281/zenodo.4042093).

## Usage

FDgrapher is based on Python and R. `examples/germaparl/fdgrapher_example.ipynb` and `examples/germaparl/fdgrapher_example.R` illustrate its use with the GermaParl corpus. Adapt the configuration at the top of both files to your needs; run both from `examples/germaparl`.

FDgrapher can be used in 5 steps:

1. Export the .vrt file of your CWB corpus:

   `cwb-decode -Cx -r PATH/registry GERMAPARL -ALL > germaparl.vrt`

   Check the corpus encoding with `cwb-describe-corpus -r PATH/registry GERMAPARL` and set `SOURCE_ENCODING` in the notebook accordingly.
2. (if you haven't trained your Word Embedding Models yet, the notebook can do so)
3. Enter parameters in `fdgrapher_example.ipynb` and run it. Your .vrt will be enriched with annotations of word embedding clusters (UTF-8, one column per s-attribute in `SUBCORPORA`).
4. Reimport the .vrt file as a new CWB corpus (make sure to enter all relevant attributes) using

   `cwb-encode -s -c utf8 -x -v -d PATH/CORPUS/germa_clusters -f germaparl_decades_clusters.vrt -R PATH/REGISTRY/registry/germa_clusters -P pcluster -P dcluster -V corpus -V party -V parliamentary_group -V speaker -V lp -V session -V date -V role -V interjection -V agenda_item -V agenda_item_type -V src -V url -V decade -V year`

   and then

   `cwb-makeall -r PATH/REGISTRY/registry GERMA_CLUSTERS`

   The `-P` attributes must match the order of `SUBCORPORA` (and come after the original layers if you set `keep_layers`).
5. Enter parameters in `fdgrapher_example.R` and run it. The FDgraphs are written to `output/FDgraphs/`.

## Tests

```bash
pip install -e ".[test]" && pytest
Rscript -e 'testthat::test_dir("tests/R")'
```

## Interpretation

* Word Embedding clusters can be read as elements of Semantic Frames and – combined with a collocation analysis – model complex frame / discourse structures
* Nodes represent frame elements and edges relations between the frame elements
* Tooltips provide keyness and frequency information of the contained words

## Licence

FDgrapher is released under the [MIT Licence](LICENSE).

## Third-party licences

FDgrapher uses, but does not include or distribute, the following software and data:

| Component | Licence | Used for |
|---|---|---|
| numpy, scipy, pandas, scikit-learn, Jupyter | BSD-3-Clause | Python part |
| matplotlib | Matplotlib licence (PSF-based) | `explore_models.ipynb` |
| [TWEC](https://github.com/valedica/twec) | MIT | training aligned word embeddings |
| gensim and the [gensim fork](https://github.com/valedica/gensim) used by TWEC | LGPL-2.1 | word embeddings |
| smart_open | MIT | dependency of gensim |
| Cython | Apache-2.0 | building the gensim fork only |
| polmineR, RcppCWB | GPL-3 | corpus statistics in R |
| igraph | GPL (≥ 2) | community detection |
| dplyr, purrr, readr, tibble, jsonlite, visNetwork (vis.js: Apache-2.0/MIT), htmlwidgets | MIT | R part, interactive graphs |
| future | LGPL (≥ 2.1) | parallel processing in the example |
| [Corpus Workbench](https://cwb.sourceforge.io), [pandoc](https://pandoc.org) | GPL | external command-line tools |
| GermaParl v1.0.6 | CC BY 4.0 | example corpus |

Models, annotated corpora and FDgraphs derived from a corpus are subject to that corpus's terms: results based on GermaParl may be shared with attribution (CC BY 4.0); results based on copyrighted corpora (e.g. newspaper texts) usually may not be redistributed.
