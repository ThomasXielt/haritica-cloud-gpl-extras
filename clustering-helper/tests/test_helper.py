"""Tiny round-trip test for haritica-clustering-helper.

Generates a synthetic h5ad with a known PCA, invokes the helper as a
subprocess, parses the CSV output, and asserts that:
  - the file is the expected shape (one row per cell + header)
  - the cluster labels are non-negative integers
  - exit code is zero

This test does NOT verify cluster *quality* (that's covered in the main
Haritica repo's `tests/test_singlecell_helper_e2e.py`).
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np


def _make_fixture(tmpdir: Path) -> Path:
    rng = np.random.default_rng(0)
    n_cells = 200
    n_pcs = 10
    X_pca = rng.standard_normal((n_cells, n_pcs)).astype(np.float32)
    obs_index = [f"cell_{i:04d}" for i in range(n_cells)]
    a = ad.AnnData(X=np.zeros((n_cells, 0), dtype=np.float32))
    a.obs.index = obs_index
    a.obsm["X_pca"] = X_pca
    p = tmpdir / "in.h5ad"
    a.write_h5ad(p)
    return p


def test_round_trip_leiden():
    here = Path(__file__).parent.parent
    helper = sys.executable, str(here / "helper.py")  # run via python in dev
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        in_path = _make_fixture(td)
        out_path = td / "out.csv"
        cmd = list(helper) + [
            "--in", str(in_path),
            "--out", str(out_path),
            "--method", "leiden",
            "--resolution", "0.5",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        assert proc.returncode == 0, proc.stderr or proc.stdout
        with open(out_path) as f:
            rows = list(csv.reader(f))
        assert rows[0] == ["cell_index", "cluster"]
        assert len(rows) == 201  # 1 header + 200 cells
        for r in rows[1:]:
            assert r[0].startswith("cell_")
            int(r[1])  # parseable as int


def _scanpy_case(tmpdir: Path, method: str, resolution: float, seed: int):
    """The h5ad the Haritica client sends (X_pca + scanpy's connectivities), and the
    labels scanpy itself gives on that graph with that seed."""
    import pytest

    sc = pytest.importorskip("scanpy")
    pytest.importorskip("leidenalg")
    if method == "louvain":
        pytest.importorskip("louvain")
    # Overlapping groups (as real PCA embeddings are), so the partition depends on the
    # graph's details: well-separated blobs would give every method the same answer.
    n = 900
    rng = np.random.default_rng(1)
    centers = rng.normal(scale=1.2, size=(8, 20))
    lab = rng.integers(0, 8, n)
    a = ad.AnnData(X=np.zeros((n, 0), dtype=np.float32))
    a.obs.index = [f"cell_{i:04d}" for i in range(n)]
    a.obsm["X_pca"] = (centers[lab] + rng.normal(size=(n, 20))).astype(np.float32)
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=20, use_rep="X_pca", random_state=seed)
    ref = a.copy()
    if method == "leiden":
        sc.tl.leiden(ref, resolution=resolution, random_state=seed, flavor="leidenalg")
    else:
        sc.tl.louvain(ref, resolution=resolution, random_state=seed, flavor="vtraag")
    slim = ad.AnnData(X=np.zeros((n, 0), dtype=np.float32), obs=a.obs[[]].copy())
    slim.obsm["X_pca"] = a.obsm["X_pca"]
    slim.obsp["connectivities"] = a.obsp["connectivities"]
    p = tmpdir / "client.h5ad"
    slim.write_h5ad(p)
    return p, ref.obs[method].astype(str).tolist()


def _run(in_path: Path, out_path: Path, method: str, resolution: float, seed: int):
    here = Path(__file__).parent.parent
    cmd = [
        sys.executable, str(here / "helper.py"),
        "--in", str(in_path), "--out", str(out_path),
        "--method", method, "--resolution", str(resolution),
        "--random-state", str(seed), "--n-neighbors", "15", "--n-pcs", "20",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr or proc.stdout
    with open(out_path) as f:
        return [r[1] for r in list(csv.reader(f))[1:]]


def _same_partition(a, b) -> bool:
    """Label-permutation-free equality of two partitions."""
    m = {}
    for x, y in zip(a, b):
        if m.setdefault(x, y) != y:
            return False
    return len(set(m.values())) == len(m)


def test_leiden_labels_are_scanpys_on_the_same_graph():
    """v1.0.6: the helper builds the graph exactly as scanpy.tl.leiden does (directed, the
    connectivities as weights, iterate to convergence, the seed), so the partition is
    scanpy's own, not an approximation of it."""
    for resolution in (0.3, 0.5, 1.0):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            p, ref = _scanpy_case(td, "leiden", resolution, 42)
            got = _run(p, td / "out.csv", "leiden", resolution, 42)
            assert _same_partition(got, ref), f"resolution {resolution}"


def test_louvain_labels_are_scanpys_on_the_same_graph():
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        p, ref = _scanpy_case(td, "louvain", 0.5, 42)
        got = _run(p, td / "out.csv", "louvain", 0.5, 42)
        assert _same_partition(got, ref)


def test_version_is_1_0_6():
    here = Path(__file__).parent.parent
    proc = subprocess.run(
        [sys.executable, str(here / "helper.py"), "--version"], capture_output=True, text=True
    )
    assert proc.stdout.strip() == "1.0.6"


if __name__ == "__main__":
    test_round_trip_leiden()
    print("OK")
