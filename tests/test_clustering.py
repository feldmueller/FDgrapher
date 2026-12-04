import json

import numpy as np
import pandas as pd
import pytest

from fdgrapher.centroid import get_t_centroid_clusters, seed_clusters
from fdgrapher.clustering import (
    build_clusters,
    export_cluster_words,
    load_or_train_kmeans,
    n_clusters_for,
    vocabulary,
    word_labels,
)


class FakeVectors:
    """Minimal stand-in for gensim's KeyedVectors."""

    def __init__(self, words, vectors):
        self.key_to_index = {w: i for i, w in enumerate(words)}
        self.vectors = np.asarray(vectors, dtype=float)

    def __contains__(self, word):
        return word in self.key_to_index

    def __getitem__(self, words):
        if isinstance(words, str):
            return self.vectors[self.key_to_index[words]]
        return self.vectors[[self.key_to_index[w] for w in words]]

    def most_similar(self, word, topn):
        v = self[word]
        sims = self.vectors @ v / (np.linalg.norm(self.vectors, axis=1) * np.linalg.norm(v))
        words = list(self.key_to_index)
        ranked = [(words[i], sims[i]) for i in np.argsort(-sims) if words[i] != word]
        return ranked[:topn]


class FakeVectorsGensim3(FakeVectors):
    """Like FakeVectors, but with gensim 3's ``index2word`` instead of ``key_to_index``."""

    def __init__(self, words, vectors):
        super().__init__(words, vectors)
        self._index = self.key_to_index
        del self.key_to_index
        self.index2word = list(words)

    def __contains__(self, word):
        return word in self._index

    def __getitem__(self, words):
        if isinstance(words, str):
            return self.vectors[self._index[words]]
        return self.vectors[[self._index[w] for w in words]]

    def most_similar(self, word, topn):
        self.key_to_index = self._index
        try:
            return super().most_similar(word, topn)
        finally:
            del self.key_to_index


# three well separated groups: work, money, weather
WORDS = {
    "Arbeit": [1.0, 0.0, 0.0],
    "Tätigkeit": [0.95, 0.1, 0.0],
    "Beruf": [0.9, 0.0, 0.1],
    "Lohn": [0.6, 0.8, 0.0],
    "Gehalt": [0.55, 0.85, 0.0],
    "Regen": [0.0, 0.0, 1.0],
    "Sonne": [0.1, 0.0, 0.95],
    "Wind": [0.0, 0.1, 0.9],
}


@pytest.fixture(params=[FakeVectors, FakeVectorsGensim3], ids=["gensim4", "gensim3"])
def wv(request):
    return request.param(list(WORDS), list(WORDS.values()))


@pytest.fixture
def clusters(wv, tmp_path):
    km = load_or_train_kmeans({"SPD": wv}, {"SPD": tmp_path / "SPD.model"}, k=3)["SPD"]
    return build_clusters(wv, km)


def test_n_clusters_for():
    assert n_clusters_for(1000, 0.024) == 24
    assert n_clusters_for(1000, 50) == 50
    assert n_clusters_for(10, 0.01) == 1


def test_build_clusters_sorts_by_centrality(clusters):
    work = clusters.word_cluster["Arbeit"]
    assert set(clusters.cluster_words[work]) == {"Arbeit", "Tätigkeit", "Beruf"}
    assert clusters.cluster_words[work] == ["Arbeit", "Tätigkeit", "Beruf"]  # by closeness to the centroid
    assert clusters.cluster_label[work] == "|".join(clusters.cluster_words[work])
    assert clusters.word_cluster["Regen"] == clusters.word_cluster["Wind"]
    assert all(isinstance(c, int) for c in clusters.cluster_words)


def test_kmeans_is_cached_and_reproducible(wv, tmp_path):
    paths = {"SPD": tmp_path / "SPD.model"}
    first = load_or_train_kmeans({"SPD": wv}, paths, k=3)["SPD"]
    assert (tmp_path / "SPD.model.kmeans.pkl").exists()
    cached = load_or_train_kmeans({"SPD": wv}, paths, k=3)["SPD"]
    retrained = load_or_train_kmeans({"SPD": wv}, paths, k=3, retrain=True)["SPD"]
    assert np.array_equal(first.labels_, cached.labels_)
    assert np.array_equal(first.labels_, retrained.labels_)


def test_kmeans_mismatch_is_detected(wv, tmp_path):
    paths = {"SPD": tmp_path / "SPD.model"}
    load_or_train_kmeans({"SPD": wv}, paths, k=3)
    smaller = FakeVectors(list(WORDS)[:5], list(WORDS.values())[:5])
    with pytest.raises(ValueError, match="retrain=True"):
        load_or_train_kmeans({"SPD": smaller}, paths, k=3)


def test_seed_clusters(wv, clusters):
    with pytest.warns(UserWarning, match="schuften"):
        selected, shares = seed_clusters(wv, clusters, ["Arbeit", "schuften"], neighbors=4, cutoff=0.5)
    assert selected == {clusters.word_cluster["Arbeit"]}
    assert list(shares)[0] == clusters.word_cluster["Arbeit"]


def test_t_centroid_table(wv, clusters, tmp_path):
    t_clusters, centroid, table = get_t_centroid_clusters(
        "1990", wv, clusters, ["Arbeit"], t_sim=0.5, neighbors=4, cutoff=0.5,
        shorthand={"1990": "90"}, output_dir=tmp_path,
    )
    work, money, weather = (clusters.word_cluster[w] for w in ("Arbeit", "Lohn", "Regen"))
    assert t_clusters == {work, money}
    assert set(table["cluster"][:2]) == {work, money}
    assert table["cluster"].iloc[-1] == weather
    assert "90_" + clusters.cluster_label[work] in set(table["label"])
    assert list(pd.read_csv(tmp_path / "t_clusters_1990.csv")["cluster"]) == list(table["cluster"])


def test_t_centroid_without_seed_words_fails(wv, clusters):
    with pytest.raises(ValueError, match="No cluster"), pytest.warns(UserWarning):
        get_t_centroid_clusters("SPD", wv, clusters, ["schuften"], 0.5, 4, 0.5)


def test_labels_match_table_and_json(wv, clusters, tmp_path):
    labels = word_labels(clusters, "1990", {"1990": "90"})
    _, _, table = get_t_centroid_clusters("1990", wv, clusters, ["Arbeit"], 0.5, 4, 0.5, {"1990": "90"})
    assert set(labels.values()) == set(table["label"])

    export_cluster_words({"1990": clusters}, tmp_path / "words.json")
    data = json.loads((tmp_path / "words.json").read_text())
    assert data["1990"][str(clusters.word_cluster["Lohn"])] == clusters.cluster_words[clusters.word_cluster["Lohn"]]


def test_real_gensim_vectors(tmp_path):
    gensim_models = pytest.importorskip("gensim.models")
    # train a tiny model and replace its vectors (works with gensim 3 and 4)
    size = "vector_size" if "vector_size" in gensim_models.Word2Vec.__init__.__code__.co_varnames else "size"
    model = gensim_models.Word2Vec([list(WORDS)], min_count=1, workers=1, **{size: 3})
    kv = model.wv
    kv.vectors[:] = [WORDS[w] for w in vocabulary(kv)]

    km = load_or_train_kmeans({"x": kv}, {"x": tmp_path / "x.model"}, k=3)["x"]
    clusters = build_clusters(kv, km)
    t_clusters, _, _ = get_t_centroid_clusters("x", kv, clusters, ["Arbeit"], 0.5, 4, 0.5)
    assert clusters.word_cluster["Arbeit"] in t_clusters
