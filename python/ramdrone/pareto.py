"""Pareto-front extraction and design-cluster analysis.

`pareto_front(Y, sense)` returns the indices of non-dominated rows of Y.
`cluster_designs(Y, k)` runs a small k-means (sklearn-free) to partition
the surviving population into balanced/heavy/light clusters.

Sense vector: +1 = maximise, -1 = minimise.
"""
from dataclasses import dataclass
from typing import Sequence

import numpy as np


def pareto_front(Y: np.ndarray, sense: Sequence[int]) -> np.ndarray:
    """Indices of Pareto-optimal rows. O(N²) — fine for N≲5000."""
    Y = np.asarray(Y, dtype=float)
    s = np.asarray(sense, dtype=float)
    Z = Y * s                                 # all maximised
    N = Z.shape[0]
    keep = np.ones(N, dtype=bool)
    for i in range(N):
        if not keep[i]:
            continue
        dominates_i = np.all(Z >= Z[i], axis=1) & np.any(Z > Z[i], axis=1)
        if dominates_i.any():
            keep[i] = False
    return np.where(keep)[0]


def _kmeans(X: np.ndarray, k: int, n_iter: int = 50,
            seed: int = 0) -> tuple:
    """Tiny Lloyd's-algorithm k-means. Returns (labels, centroids)."""
    rng = np.random.default_rng(seed)
    N, D = X.shape
    Xs = (X - X.mean(0)) / (X.std(0) + 1e-9)   # standardise
    idx = rng.choice(N, size=k, replace=False)
    C = Xs[idx].copy()
    labels = np.zeros(N, dtype=int)
    for _ in range(n_iter):
        d = ((Xs[:, None, :] - C[None, :, :]) ** 2).sum(-1)
        new = d.argmin(1)
        if np.all(new == labels):
            break
        labels = new
        for j in range(k):
            if (labels == j).any():
                C[j] = Xs[labels == j].mean(0)
    return labels, C


@dataclass
class ClusterReport:
    labels: np.ndarray              # cluster id per design
    centers_unstd: np.ndarray       # centroids in original units (k, D)
    names: tuple                    # human-readable label per cluster id
    sizes: np.ndarray


CLUSTER_LEGEND = {
    "A_light":    "🟢 light · low-Mach",
    "B_balanced": "🟡 balanced ramjet corridor",
    "C_heavy":    "🔴 heavy · high-Mach mixed-comp",
}


def label_clusters(centers: np.ndarray,
                   feature_names: Sequence[str]) -> tuple:
    """Heuristically tag each cluster by inspecting (mass, M_max).

    Expected feature_names ordering: ['M_max', 'm_total', ...].
    """
    fn = list(feature_names)
    i_M = fn.index("M_max")
    i_m = fn.index("m_total")
    order_mass = np.argsort(centers[:, i_m])
    tags = [""] * centers.shape[0]
    tags[order_mass[0]] = "A_light"
    if centers.shape[0] >= 2:
        tags[order_mass[-1]] = "C_heavy"
    if centers.shape[0] >= 3:
        for j in order_mass[1:-1]:
            tags[j] = "B_balanced"
    return tuple(tags)


def cluster_designs(Y: np.ndarray, feature_names: Sequence[str],
                    k: int = 3, seed: int = 0) -> ClusterReport:
    Y = np.asarray(Y, dtype=float)
    if Y.shape[0] < k:
        return ClusterReport(
            labels=np.zeros(Y.shape[0], dtype=int),
            centers_unstd=Y.mean(0, keepdims=True),
            names=("A_light",), sizes=np.array([Y.shape[0]]),
        )
    labels, _ = _kmeans(Y, k=k, seed=seed)
    centers = np.array([Y[labels == j].mean(0) for j in range(k)])
    sizes   = np.array([(labels == j).sum() for j in range(k)])
    names   = label_clusters(centers, feature_names)
    return ClusterReport(labels=labels, centers_unstd=centers,
                         names=names, sizes=sizes)
