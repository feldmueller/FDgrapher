"""Word embedding models and their k-Means clusters."""

import json
import pickle
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans


def vocabulary(wv):
    """Words of a gensim KeyedVectors object (gensim 3 and 4) in index order."""
    try:
        return list(wv.key_to_index)
    except AttributeError:
        return list(wv.index2word)


def cosine_similarities(vectors, other):
    """Row-wise cosine similarity of ``vectors`` to ``other`` (a vector or matrix of equal shape)."""
    vectors = np.asarray(vectors, dtype=float)
    other = np.asarray(other, dtype=float)
    norms = np.linalg.norm(vectors, axis=-1) * np.linalg.norm(other, axis=-1)
    dots = (vectors * other).sum(axis=-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(norms > 0, dots / norms, 0.0)


def load_models(model_paths):
    """Load ``{meta: path}`` Word2Vec models and return ``{meta: KeyedVectors}``."""
    from gensim.models import Word2Vec

    return {meta: Word2Vec.load(str(path)).wv for meta, path in model_paths.items()}


def train_twec(slice_paths, compass_path, model_dir, size=200, window=6, workers=10, **twec_kwargs):
    """Train a TWEC compass and one aligned model per slice text.

    Requires the ``twec`` package. Further keyword arguments go to ``TWEC``,
    e.g. ``siter``/``diter`` (epochs of compass/slices, default 10).
    Models are saved as ``model_dir/<meta>.model``.
    Returns ``{meta: model path}`` including ``"compass"``.
    """
    from twec.twec import TWEC

    aligner = TWEC(
        size=size, min_count=1, window=window, workers=workers, opath=str(model_dir), **twec_kwargs
    )
    aligner.train_compass(str(compass_path), overwrite=True)
    for path in slice_paths.values():
        aligner.train_slice(str(path), save=True)
    metas = list(slice_paths) + ["compass"]
    return {meta: Path(model_dir) / f"{meta}.model" for meta in metas}


def n_clusters_for(n_words, k):
    """``k`` as an absolute number of clusters; a float is read as a share of the vocabulary."""
    return max(1, int(n_words * k)) if isinstance(k, float) else int(k)


def load_or_train_kmeans(models, model_paths, k, retrain=False, random_state=0, n_init="auto"):
    """Return ``{meta: KMeans}``, loading ``<model path>.kmeans.pkl`` if present.

    Models are (re)trained if no pickle exists or ``retrain`` is set; newly
    trained models are pickled next to the embedding model.
    """
    meta_km = {}
    for meta, wv in models.items():
        path = Path(f"{model_paths[meta]}.kmeans.pkl")
        if path.exists() and not retrain:
            with open(path, "rb") as f:
                km = pickle.load(f)
        else:
            print(f"Clustering model {meta}: {datetime.now():%H:%M:%S}")
            words = vocabulary(wv)
            km = KMeans(
                n_clusters=n_clusters_for(len(words), k),
                random_state=random_state,
                n_init=n_init,
            ).fit(wv[words])
            with open(path, "wb") as f:
                pickle.dump(km, f)
        if len(km.labels_) != len(vocabulary(wv)):
            raise ValueError(
                f"k-Means model {path} has {len(km.labels_)} labels, but model {meta} "
                f"has {len(vocabulary(wv))} words. Retrain it with retrain=True."
            )
        meta_km[meta] = km
    return meta_km


@dataclass
class Clusters:
    """k-Means clusters of one embedding model.

    ``cluster_words`` lists each cluster's words by closeness to the cluster
    centroid; ``cluster_label`` names a cluster after its three most central words.
    """

    word_cluster: dict
    cluster_words: dict
    cluster_centroid: dict
    cluster_label: dict


def build_clusters(wv, km):
    """Assign words to clusters, sort them by centrality and label the clusters."""
    words = vocabulary(wv)
    labels = np.asarray(km.labels_, dtype=int)
    centers = np.asarray(km.cluster_centers_)
    sims = cosine_similarities(wv[words], centers[labels])
    order = np.lexsort((-sims, labels))

    cluster_words = {}
    for i in order:
        cluster_words.setdefault(int(labels[i]), []).append(words[i])

    return Clusters(
        word_cluster={word: int(c) for word, c in zip(words, labels)},
        cluster_words=cluster_words,
        cluster_centroid={c: centers[c] for c in cluster_words},
        cluster_label={c: "|".join(ws[:3]) for c, ws in cluster_words.items()},
    )


def annotation_label(meta, label, shorthand=None):
    """Corpus annotation of a cluster, e.g. ``"90_Arbeit|Lohn|Gehalt"``."""
    prefix = shorthand.get(meta, meta) if shorthand else meta
    return f"{prefix}_{label}"


def word_labels(clusters, meta, shorthand=None):
    """``{word: corpus annotation}`` for all words of a model."""
    annotations = {
        c: annotation_label(meta, label, shorthand) for c, label in clusters.cluster_label.items()
    }
    return {word: annotations[c] for word, c in clusters.word_cluster.items()}


def export_cluster_words(meta_clusters, path):
    """Write ``{meta: {cluster id: [words]}}`` as JSON (read by the R scripts)."""
    data = {
        meta: {str(c): words for c, words in clusters.cluster_words.items()}
        for meta, clusters in meta_clusters.items()
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False)
