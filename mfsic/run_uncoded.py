"""Uncoded Monte-Carlo experiments reproducing Figs. 1-2 and the SAC statistics
of the MF-SIC paper, plus variants testing suspected issues.

Usage:  python run_uncoded.py <exp> [--workers N] [--quick]
  exp in {users, qam16, tradeoff, sacstats, all}
Results -> results/<exp>.json
SNR convention: unit-energy symbols per user, sigma_v^2 = 1/(log2(C) * Eb/N0).
"""
import argparse
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import detectors as D


def noise_var(job, bps, K):
    """'total': sum transmit power normalised to 1 -> sigma^2 scales with K.
    This reproduces the paper's Fig.2 levels (see calib.py). 'peruser': each user
    has unit symbol energy and Eb/N0 is per user."""
    scale = K if job.get("snrdef", "total") == "total" else 1.0
    return scale / (bps * 10 ** (job["ebn0"] / 10))


def make_det(name, K, cfg, st=None):
    """return f(r, H, sigma2, A) for detector `name` with options cfg"""
    o = dict(order=cfg.get("order", "norm"), unbias=cfg.get("unbias", False))
    if name == "LMMSE":
        return lambda r, H, s2, A: D.lmmse(r, H, s2, A)
    if name == "ML":
        return lambda r, H, s2, A: D.ml(r, H, A)
    if name == "SIC":
        return lambda r, H, s2, A: D.sic(r, H, s2, A, **o)
    if name == "MF-SIC":
        return lambda r, H, s2, A: D.mf_sic(r, H, s2, A, M=cfg["M"], dth=cfg["dth"],
                                            sac_unbias=cfg.get("sac"), stats=st, **o)
    if name in ("MB-MF-SIC", "MB-SIC"):
        pats = D.fsb_patterns(K, cfg["codebook"])
        return lambda r, H, s2, A: D.mb_mf_sic(r, H, s2, A, pats, M=cfg.get("M", 1),
                                               dth=cfg.get("dth", 0.5),
                                               use_mf=(name == "MB-MF-SIC"), **o)
    raise ValueError(name)


def ber_point(job):
    """job: dict(det, cfg, mod, N, K, ebn0, seed, min_err, max_bits, batch)"""
    rng = np.random.default_rng(job["seed"])
    A, bits = D.constellation(job["mod"])
    C = len(A)
    bps = int(np.log2(C))
    N, K = job["N"], job["K"]
    s2 = noise_var(job, bps, K)
    st = {"trig": np.zeros(K), "n": np.zeros(K), "cand": 0}
    det = make_det(job["det"], K, job["cfg"], st)
    B = job["batch"]
    nerr = nbits = 0
    t0 = time.time()
    while nerr < job["min_err"] and nbits < job["max_bits"]:
        H = (rng.standard_normal((B, N, K)) + 1j * rng.standard_normal((B, N, K))) / np.sqrt(2)
        idx = rng.integers(0, C, (B, K))
        x = A[idx]
        v = np.sqrt(s2 / 2) * (rng.standard_normal((B, N)) + 1j * rng.standard_normal((B, N)))
        r = np.einsum("bnk,bk->bn", H, x) + v
        xh = det(r, H, s2, A)
        ih = D.slice_idx(xh, A)
        nerr += int(np.sum(bits[idx] != bits[ih]))
        nbits += B * K * bps
    out = {k: job[k] for k in ("det", "cfg", "mod", "N", "K", "ebn0", "label")}
    out.update(ber=nerr / nbits, nerr=nerr, nbits=nbits, sec=time.time() - t0)
    if st["n"].sum():
        out["trig"] = float(st["trig"].sum() / st["n"].sum())
    return out


def sac_point(job):
    rng = np.random.default_rng(job["seed"])
    A, _ = D.constellation(job["mod"])
    C, bps = len(A), int(np.log2(len(A)))
    N, K = job["N"], job["K"]
    s2 = noise_var(job, bps, K)
    st = {"trig": np.zeros(K), "n": np.zeros(K), "cand": 0}
    for _ in range(job["iters"]):
        B = job["batch"]
        H = (rng.standard_normal((B, N, K)) + 1j * rng.standard_normal((B, N, K))) / np.sqrt(2)
        x = A[rng.integers(0, C, (B, K))]
        v = np.sqrt(s2 / 2) * (rng.standard_normal((B, N)) + 1j * rng.standard_normal((B, N)))
        r = np.einsum("bnk,bk->bn", H, x) + v
        D.mf_sic(r, H, s2, A, M=job["M"], dth=job["dth"], unbias=job["unbias"],
                 sac_unbias=job.get("sac_unbias"), stats=st)
    frac = (st["trig"] / st["n"]).tolist()
    return dict(label=job["label"], ebn0=job["ebn0"], per_layer=frac,
                mean=float(np.mean(frac)), N=N, K=K, mod=job["mod"])


def jobs_users(q):
    """paper Fig.2: QPSK, N=4, Eb/N0=12 dB (total-power normalisation), BER vs K"""
    js = []
    variants = [
        ("LMMSE", {}, "LMMSE"),
        ("SIC", {}, "SIC"),
        ("MF-SIC", dict(M=2, dth=0.5), "MF-SIC M=2"),
        ("MF-SIC", dict(M=4, dth=0.5), "MF-SIC M=4"),
        ("MF-SIC", dict(M=4, dth=0.0), "MF-SIC M=4, MF on every layer (dth=0)"),
        ("MB-MF-SIC", dict(M=4, dth=0.5, codebook=[1, 2]), "MB-MF-SIC L=2"),
        ("MB-MF-SIC", dict(M=4, dth=0.5, codebook=[1, 2, 3, 5]), "MB-MF-SIC L=4"),
        ("ML", {}, "ML"),
    ]
    for K in range(3, 9):
        for det, cfg, lab in variants:
            js.append(dict(det=det, cfg=cfg, label=lab, mod="qpsk", N=4, K=K, ebn0=12.0))
        # same detectors with per-user Eb/N0 to show the axis-definition effect
        for det, cfg, lab in (variants[1], variants[3], variants[-1]):
            js.append(dict(det=det, cfg=cfg, label=lab + " [per-user Eb/N0]", mod="qpsk",
                           N=4, K=K, ebn0=12.0, snrdef="peruser"))
    return js


def jobs_qam16(q):
    """paper Fig.3: 16QAM, 4x4, BER vs Eb/N0 (5..13 dB)"""
    js = []
    variants = [
        ("SIC", {}, "SIC"),
        ("MF-SIC", dict(M=8, dth=0.05), "MF-SIC M=8 dth=0.05"),
        ("MF-SIC", dict(M=8, dth=0.2), "MF-SIC M=8 dth=0.2"),
        ("MF-SIC", dict(M=2, dth=0.15), "MF-SIC M=2 dth=0.15"),
        ("MF-SIC", dict(M=4, dth=0.15), "MF-SIC M=4 dth=0.15"),
        ("MF-SIC", dict(M=8, dth=0.15), "MF-SIC M=8 dth=0.15"),
        ("MB-MF-SIC", dict(M=8, dth=0.15, codebook=[1, 2]), "MB-MF-SIC M=8 dth=0.15 L=2"),
        ("MB-MF-SIC", dict(M=8, dth=0.15, codebook=[1, 2, 3, 4, 5, 6]), "MB-MF-SIC M=8 dth=0.15 L=6"),
        ("ML", {}, "ML"),
        # fixes / new ideas
        ("SIC", dict(unbias=True), "SIC [unbiased slicer]"),
        ("MF-SIC", dict(M=8, dth=0.15, unbias=True, sac=False), "MF-SIC M=8 dth=0.15 [unbiased slicer]"),
        ("MF-SIC", dict(M=8, dth=0.05, unbias=True, sac="post"), "MF-SIC M=8 [unbiased slicer + posterior SAC 0.05]"),
    ]
    for e in range(5, 14, 2):
        for det, cfg, lab in variants:
            js.append(dict(det=det, cfg=cfg, label=lab, mod="16qam", N=4, K=4, ebn0=float(e)))
    return js


def jobs_tradeoff(q):
    """BER vs fraction of layers sent to MF, for the three reliability tests."""
    js = []
    sweeps = {
        "distance, biased u (paper)": (dict(sac=False), [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]),
        "distance, unbiased u": (dict(sac=True), [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0]),
        "posterior P(error) (new)": (dict(sac="post"), [1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2]),
    }
    for lab, (base, ths) in sweeps.items():
        for th in ths:
            js.append(dict(det="MF-SIC", cfg=dict(M=4, dth=th, **base), label=lab, mod="qpsk",
                           N=4, K=4, ebn0=12.0))
            js.append(dict(det="MF-SIC", cfg=dict(M=4, dth=th, **base), label=lab, mod="qpsk",
                           N=4, K=6, ebn0=12.0))
    return js


def jobs_sac(q):
    js = []
    for e in [0, 4, 8, 12, 16, 20, 24]:
        for snrdef in ("total", "peruser"):
            js.append(dict(label=f"biased SAC [{snrdef}]", mod="qpsk", N=4, K=4, ebn0=float(e),
                           M=4, dth=0.5, unbias=False, iters=20 if not q else 2, batch=5000,
                           snrdef=snrdef))
    return js


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exp")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    os.makedirs("results", exist_ok=True)
    exps = ["sacstats", "tradeoff", "users", "qam16"] if a.exp == "all" else [a.exp]
    for exp in exps:
        t0 = time.time()
        if exp == "sacstats":
            js = jobs_sac(a.quick)
            fn = sac_point
        else:
            js = {"users": jobs_users, "qam16": jobs_qam16, "tradeoff": jobs_tradeoff}[exp](a.quick)
            fn = ber_point
            for j in js:
                ml16 = j["det"] == "ML" and (j["mod"] == "16qam" or j["K"] >= 7)
                j.update(min_err=100 if a.quick else 1000,
                         max_bits=(2e5 if a.quick else (3e6 if ml16 else 4e7)),
                         batch=200 if ml16 else 2000)
        for i, j in enumerate(js):
            j["seed"] = 1000 + i
        with Pool(a.workers) as p:
            res = p.map(fn, js, chunksize=1)
        with open(f"results/{exp}.json", "w") as f:
            json.dump(res, f, indent=1)
        print(f"{exp}: {len(res)} points in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
