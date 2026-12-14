#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""haritica-clustering-helper

Stand-alone GPL-3 PyInstaller binary that runs Leiden / Louvain community
detection on an h5ad input and writes labels CSV. Invoked via subprocess by
the main Haritica sidecar when the user opts into community-detection
clustering.

Distribution: GPL-3 source repo at github.com/ThomasXielt/haritica-cloud-gpl-extras
(staged at helper-repo/ in the Haritica monorepo).
License: GPL-3.0-or-later. See LICENSE and WRITTEN_OFFER.txt.

Implementation note (v1.0.2): historically this wrapper called
``scanpy.pp.neighbors`` + ``scanpy.tl.leiden``/``louvain``. Scanpy
transitively imports numba + llvmlite, which load native llvmlite.dll
at import time and require the matching MSVC runtime — a dep chain that
PyInstaller's onefile bundler cannot reliably reproduce across the
matrix of Windows/macOS/Linux build hosts. Dropping scanpy in favor of
sklearn.NearestNeighbors for KNN + leidenalg/louvain directly removes
~200 MB from the binary and makes the build deterministic.

Implementation note (v1.0.6): the graph is now built EXACTLY as scanpy builds it
for ``scanpy.tl.leiden(flavor="leidenalg")`` and ``scanpy.tl.louvain(flavor="vtraag")``
(``scanpy._utils.get_igraph_from_adjacency(adjacency, directed=True)``): a directed
graph with one edge per non-zero of the connectivities, with scanpy's defaults on it:
Leiden weighted by the connectivities (float64) and iterated to convergence, Louvain
unweighted (scanpy's ``use_weights=False``), both with the seed. The labels are scanpy's own
on the same graph, not an approximation (v1.0.5 built an undirected graph with every
pair twice). Haritica's SC3 pins this against scanpy.

Implementation note (v1.0.5): the wrapper now consumes the WEIGHTED
``obsp['connectivities']`` graph the client marshals in (when present) and
runs leidenalg with ``n_iterations=-1`` (iterate to convergence), matching
``scanpy.tl.leiden`` / the cloud path. Previously it always rebuilt an
unweighted euclidean kNN graph and used leidenalg's default 2 iterations, so
desktop labels diverged from scanpy. Falls back to the kNN graph only when
connectivities are absent (older clients / direct CLI use).
"""
from __future__ import annotations

import argparse
import csv
import sys
import traceback

import anndata
import igraph as ig
import leidenalg
import numpy as np
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

# `louvain` is imported lazily inside the louvain branch of main() so the
# (default) leiden path — and `import helper` for testing — works even if the
# louvain package isn't installed. The PyInstaller bundle still ships it.

__version__ = "1.0.6"


def _build_weighted_graph_from_connectivities(connectivities, directed: bool = True) -> ig.Graph:
    """Build the WEIGHTED igraph scanpy.tl.leiden uses, from
    ``obsp['connectivities']``.

    The Haritica client marshals scanpy's neighbor-graph connectivities into the
    slim h5ad precisely so the desktop partition matches the cloud (scanpy) path.
    This mirrors ``scanpy._utils.get_igraph_from_adjacency``: every non-zero of
    the (symmetric) connectivity matrix becomes an undirected edge whose weight
    is the connectivity, so leidenalg/louvain optimise modularity on the SAME
    weighted graph scanpy does — not an unweighted euclidean kNN graph.
    """
    adj = sp.csr_matrix(connectivities)
    sources, targets = adj.nonzero()
    weights = np.asarray(adj[sources, targets]).ravel().astype(np.float64)
    g = ig.Graph(directed=directed)
    g.add_vertices(adj.shape[0])
    g.add_edges(list(zip(sources.tolist(), targets.tolist())))
    try:
        g.es["weight"] = weights.tolist()
    except Exception:
        pass
    return g


def _build_knn_graph(
    X: np.ndarray, n_neighbors: int
) -> ig.Graph:
    """KNN graph on the embedding — same shape as scanpy.pp.neighbors with
    method='gauss' would build (undirected, k nearest neighbors per cell,
    unweighted edges)."""
    n_obs = X.shape[0]
    # n_neighbors includes the cell itself in sklearn; ask for k+1 then drop self-loops.
    knn = NearestNeighbors(
        n_neighbors=min(n_neighbors + 1, n_obs),
        algorithm="auto",
        metric="euclidean",
        n_jobs=-1,
    )
    knn.fit(X)
    _, indices = knn.kneighbors(X)
    sources: list[int] = []
    targets: list[int] = []
    for i in range(n_obs):
        for j in indices[i]:
            if i == j:
                continue  # drop self-loop
            sources.append(int(i))
            targets.append(int(j))
    g = ig.Graph(n=n_obs, edges=list(zip(sources, targets)), directed=False)
    g.simplify(multiple=True, loops=True)
    return g


def main() -> int:
    p = argparse.ArgumentParser(prog="haritica-clustering-helper")
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--in", dest="in_path", required=True, help="Input h5ad path")
    p.add_argument("--out", dest="out_path", required=True, help="Output CSV path")
    p.add_argument("--method", choices=["leiden", "louvain"], required=True)
    p.add_argument("--resolution", type=float, default=1.0)
    p.add_argument("--random-state", type=int, default=0)
    p.add_argument("--n-neighbors", type=int, default=15)
    p.add_argument("--use-rep", default="X_pca")
    p.add_argument("--n-pcs", type=int, default=None)
    args = p.parse_args()

    try:
        ad = anndata.read_h5ad(args.in_path)
        if args.use_rep not in ad.obsm:
            sys.stderr.write(
                f"ERROR: embedding '{args.use_rep}' not found in input .obsm. "
                f"Available: {list(ad.obsm.keys())}\n"
            )
            return 1

        X = np.asarray(ad.obsm[args.use_rep], dtype=np.float64)
        if args.n_pcs is not None:
            X = X[:, : args.n_pcs]

        # Prefer scanpy's weighted connectivities (marshalled in by the client)
        # so the result matches scanpy.tl.leiden / the cloud path. Fall back to
        # the unweighted euclidean kNN graph only when connectivities are absent
        # (older clients / direct CLI use).
        conn = None
        try:
            if "connectivities" in ad.obsp:
                conn = sp.csr_matrix(ad.obsp["connectivities"])
        except Exception:
            conn = None
        if conn is not None and conn.shape[0] == X.shape[0] and conn.nnz > 0:
            g = _build_weighted_graph_from_connectivities(conn)
            use_weights = True
        else:
            g = _build_knn_graph(X, args.n_neighbors)
            use_weights = False

        if args.method == "leiden":
            # n_iterations=-1 → iterate to convergence (scanpy's default), not
            # leidenalg's default of 2; weights= uses the connectivity edge
            # weights when available.
            leiden_kwargs = dict(
                resolution_parameter=args.resolution,
                seed=args.random_state,
                n_iterations=-1,
            )
            if use_weights:
                # scanpy passes the weights as a float64 array, not the attribute name
                leiden_kwargs["weights"] = np.array(g.es["weight"]).astype(np.float64)
            partition = leidenalg.find_partition(
                g, leidenalg.RBConfigurationVertexPartition, **leiden_kwargs
            )
        else:
            import louvain  # lazy: keeps the leiden path import-light
            # louvain-igraph optimises to convergence by default (no
            # n_iterations knob); just pass the edge weights when available.
            louvain_kwargs = dict(
                resolution_parameter=args.resolution,
                seed=args.random_state,
            )
            # scanpy.tl.louvain's default is use_weights=False (unlike leiden's True):
            # the same directed graph, unweighted, so the partition is scanpy's.
            partition = louvain.find_partition(
                g, louvain.RBConfigurationVertexPartition, **louvain_kwargs
            )

        labels = np.asarray(partition.membership, dtype=np.int64)

        with open(args.out_path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["cell_index", "cluster"])
            for idx, lbl in zip(ad.obs.index, labels):
                w.writerow([str(idx), str(int(lbl))])
        return 0
    except Exception as e:
        traceback.print_exc(file=sys.stderr)
        sys.stderr.write(f"\nERROR: {e}\n")
        return 1


if __name__ == "__main__":
    sys.exit(main())
