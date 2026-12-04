"""Thematic centroid: a reference point for the clusters relevant to a discourse."""

import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from .clustering import annotation_label, cosine_similarities, vocabulary


def seed_clusters(wv, clusters, seed_words, neighbors, cutoff):
    """Clusters that are dense with neighbours of the seed words.

    For every seed word, its ``len(vocabulary) / neighbors`` nearest words are
    looked up. A cluster is selected if at least ``cutoff`` (a share) of its
    words are among these neighbours. Returns ``(selected clusters, {cluster: share})``.
    """
    topn = max(1, len(vocabulary(wv)) // neighbors)
    hits = Counter()
    missing = [seed for seed in seed_words if seed not in wv]
    if missing:
        warnings.warn(f"Seed words not in model: {', '.join(missing)}", stacklevel=3)
    for seed in seed_words:
        if seed in wv:
            hits.update(clusters.word_cluster[w] for w, _ in wv.most_similar(seed, topn=topn))

    shares = {c: n / len(clusters.cluster_words[c]) for c, n in hits.items()}
    selected = {c for c, share in shares.items() if share >= cutoff}
    return selected, dict(sorted(shares.items(), key=lambda item: item[1], reverse=True))


def thematic_centroid(wv, clusters, seed_words, t_sim, neighbors, cutoff):
    """Return ``(thematic clusters, thematic centroid)``.

    The centroid of the seed clusters is expanded by all clusters whose
    centroid has a cosine similarity above ``t_sim`` to it and then recomputed.
    """
    selected, _ = seed_clusters(wv, clusters, seed_words, neighbors, cutoff)
    if not selected:
        raise ValueError(
            "No cluster reached the cutoff. Add seed words that occur in the model "
            "or lower the cutoff."
        )
    ids = list(clusters.cluster_centroid)
    centers = np.array([clusters.cluster_centroid[c] for c in ids])

    centroid = np.mean([clusters.cluster_centroid[c] for c in selected], axis=0)
    sims = cosine_similarities(centers, centroid)
    expanded = {c for c, sim in zip(ids, sims) if sim > t_sim} | selected
    centroid = np.mean([clusters.cluster_centroid[c] for c in expanded], axis=0)
    return expanded, centroid


def thematic_similarity_table(meta, clusters, centroid, shorthand=None):
    """All clusters of a model with their cosine similarity to the thematic centroid."""
    ids = list(clusters.cluster_label)
    centers = np.array([clusters.cluster_centroid[c] for c in ids])
    table = pd.DataFrame(
        {
            "label": [annotation_label(meta, clusters.cluster_label[c], shorthand) for c in ids],
            "cluster": ids,
            "n_words": [len(clusters.cluster_words[c]) for c in ids],
            "thematic_similarity": cosine_similarities(centers, centroid),
        }
    )
    return table.sort_values("thematic_similarity", ascending=False, ignore_index=True)


def get_t_centroid_clusters(
    meta,
    wv,
    clusters,
    seed_words,
    t_sim,
    neighbors,
    cutoff,
    shorthand=None,
    output_dir=None,
):
    """Thematic clusters, centroid and similarity table of one model.

    If ``output_dir`` is given, the table is written to
    ``output_dir/t_clusters_<meta>.csv`` (read by the R scripts).
    """
    t_clusters, t_centroid = thematic_centroid(wv, clusters, seed_words, t_sim, neighbors, cutoff)
    table = thematic_similarity_table(meta, clusters, t_centroid, shorthand)
    if output_dir is not None:
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        table.to_csv(Path(output_dir) / f"t_clusters_{meta}.csv", index=False)
    return t_clusters, t_centroid, table
