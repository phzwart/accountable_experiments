"""
Triangle campaigns on the synthetic map: a curvature score built from small measured triangles.

Every visited site is measured as an equilateral triangle of side DELTA (random orientation, drawn in
advance), whose three curves fix a plane per channel and so a local gradient. The score of an unmeasured
site is the disagreement between the gradients of its six nearest triangle sites, in units of the
profile tolerance: a plane has one gradient, so disagreement marks curvature, which is what natural-
neighbour interpolation gets wrong. Two arms:

    all     every measured site is a triangle (three measurements each)
    sparse  only seed and calibration sites are triangles

Claim, budget and rule as the profile arm of Appendix D (matched profile claim, budget 0.20 at 0.80,
joint-threshold rule, natural-neighbour interpolation), so that arm is the paired baseline (same seeds,
same calibration draws). Labels are judged on the curve at the site itself.

    python -m experiments.analysis.triangle_run 50
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from accountable import SpectrumRoute, run_campaign
from accountable.campaign import INTERP
from accountable.scores import Score
from accountable.tails import worst_case_tail
from experiments.analysis import metric_hetero as MH
from experiments.synthetic_saxs import forward

OUTD = Path("results/analysis/triangle_run")
DELTA = 0.013          # the finest spacing of the design
K = 6                  # triangle sites per gradient-disagreement estimate


def key(p):
    return (round(float(p[0]), 8), round(float(p[1]), 8))


def triangle_gradients(P, q, seed=12345):
    """Per-channel gradient at every design site from a triangle of side DELTA, orientation drawn in advance."""
    rng = np.random.default_rng(seed)
    r = DELTA / np.sqrt(3)
    G = np.full((len(P), len(q), 2), np.nan)
    for i, x in enumerate(P):
        for _ in range(500):
            th = rng.uniform(0, 2 * np.pi)
            V = x + r * np.array([[np.cos(th + 2 * np.pi * k / 3), np.sin(th + 2 * np.pi * k / 3)] for k in range(3)])
            if np.all(V >= 0) and np.all(V.sum(1) <= 1):
                break
        else:                                   # a corner site: shrink the triangle until it fits
            V = x + 0.3 * r * np.array([[np.cos(2 * np.pi * k / 3), np.sin(2 * np.pi * k / 3)] for k in range(3)])
            V = np.clip(V, 0, None)
        Iv = forward.saxs(V[:, 0], V[:, 1], q)
        coef = np.linalg.solve(np.c_[np.ones(3), V - V.mean(0)], Iv)
        G[i] = coef[1:].T
    return G


class TriangleCurvatureScore(Score):
    """Disagreement of the gradients of the K nearest measured triangle sites, in tolerance units."""

    name = "triangle_curvature"

    def __init__(self, grad_by_key, triangle_keys, crit):
        self.grad = grad_by_key
        self.tri = triangle_keys          # None: every measured site carries a triangle
        self.crit = crit

    def fit(self, ms):
        keys = [key(p) for p in ms.P]
        use = [i for i, k in enumerate(keys) if (self.tri is None or k in self.tri) and k in self.grad]
        self.Pt = ms.P[use]
        self.It = ms.I[use]
        self.Gt = np.stack([self.grad[keys[i]] for i in use])
        self.tree = cKDTree(self.Pt)

    def score(self, points):
        points = np.atleast_2d(points)
        k = min(K, len(self.Pt))
        _, nb = self.tree.query(points, k=k)
        nb = np.atleast_2d(nb)
        out = np.empty(len(points))
        for j in range(len(points)):
            Gn = self.Gt[nb[j]]                                    # (k, channels, 2)
            spread = np.linalg.norm(Gn - Gn.mean(0), axis=2).mean(0)
            tau = self.crit.atol + self.crit.rtol * np.abs(self.It[nb[j]].mean(0))
            out[j] = float(np.mean(spread / tau))
        return out


def calibration_sites(ds, seed, cal_size=40, seed_level=2):
    """The calibration draws of a campaign depend only on its seed and the level sizes, so they can be
    listed in advance; the sparse arm uses this to know which sites carry triangles."""
    rng = np.random.default_rng(seed)
    lev = np.asarray(ds.levels)
    cand = np.asarray(ds.candidate, bool)
    out = []
    for L in range(seed_level + 1, int(lev[cand].max()) + 1):
        idx = np.flatnonzero((lev == L) & cand)
        m = max(1, min(cal_size, len(idx)))
        out.extend(idx[np.sort(rng.choice(len(idx), size=m, replace=False))])
    return np.array(out, int)


_C = {}


def setup():
    if "G" not in _C:
        C = MH.setup()
        ds = C["ds"]
        P = np.asarray(ds.points, float)
        cand = np.flatnonzero(ds.candidate)
        G = triangle_gradients(P[cand], np.asarray(ds.axis, float))
        _C.update(C, G={key(P[i]): G[j] for j, i in enumerate(cand)})
    return _C


def one(arm, seed):
    C = setup()
    A, ds, crit = C["A"], C["ds"], C["crits"]["profile"]
    P = np.asarray(ds.points, float)
    lev = np.asarray(ds.levels)
    cand = np.asarray(ds.candidate, bool)
    cal = calibration_sites(ds, seed)
    seed_sites = np.flatnonzero(cand & (lev <= 2))
    tri = None if arm == "all" else {key(P[i]) for i in np.r_[seed_sites, cal]}
    cfg = A.config(ds, target="envelope", mode="interp", policy="nested_path", eps=MH.EPS, confidence=MH.CONF,
                   seed=seed, nn_method="watson")
    images = getattr(cfg.predictor, "images", None)
    cfg.criterion = crit
    cfg.predictor = SpectrumRoute(crit, images=images, nn_method="watson")
    cfg.final_labels = False
    cfg.post_labels = False
    for c in cfg.certificates:
        if c.name == INTERP:
            c.score = TriangleCurvatureScore(C["G"], tri, crit)
    res = run_campaign(ds, cfg)
    ci, nn, bnd = C["cand"], C["nn"], C["bnd"]
    is_cal = np.asarray(res.is_cal, bool)
    assert set(np.flatnonzero(is_cal)) == set(cal.tolist()), "calibration draws differ from the listed ones"
    fail = np.asarray(res.fail_prior, bool)[ci]
    sk = np.asarray(res.skipped, bool)[ci]
    reason = np.asarray(res.reason).astype(str)[ci]
    wrong = sk & (reason == "interpolable") & fail
    g = lev[ci] > 2
    measured = int((~sk).sum())
    n_tri = measured if arm == "all" else len(seed_sites) + len(cal)
    checks = []
    for lv in res.per_level:
        if lv.get("empty"):
            continue
        k = lv["certificates"][INTERP]["k"]
        checks.append(dict(L=int(lv["L"]), picked=float(worst_case_tail(k, MH.EPS, lv["n_cal"], lv["n_level"], "hypergeometric")),
                           rate=float(lv["level"]["E_rate"]), exceeded=bool(lv["level"]["E_rate"] > MH.EPS + 1e-12)))
    return dict(arm=arm, seed=seed, measured=measured, measurements=measured + 2 * n_tri, triangles=n_tri,
                wrong=int(wrong.sum()), wrong_share=float(wrong.sum() / g.sum()),
                wrong_at_boundary=float(bnd[wrong].mean()) if wrong.any() else float("nan"), checks=checks)


def main(n=50, arms=("all", "sparse")):
    OUTD.mkdir(parents=True, exist_ok=True)
    f = OUTD / "campaigns.jsonl"
    done = set()
    if f.exists():
        done = {(r["arm"], r["seed"]) for r in map(json.loads, f.read_text().splitlines())}
    for arm in arms:
        for s in range(n):
            if (arm, s) in done:
                continue
            row = one(arm, s)
            with open(f, "a") as fh:
                fh.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 50)
