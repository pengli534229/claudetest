"""Find which noise normalisation reproduces the paper's Fig.2 / SAC numbers.
Paper (4x4 QPSK): 12 dB -> SIC~5e-3, SD~5e-4 ; 16 dB SAC rates 13.34/5.21/2.51/3.15 %."""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import detectors as D

HYP = {"per-user Eb (ours)": lambda K, N: 1.0,
       "total Tx power=1 (x K)": lambda K, N: K,
       "per-Rx-antenna (x N)": lambda K, N: N,
       "x K*N": lambda K, N: K * N,
       "Es/N0 instead of Eb/N0 (x2)": lambda K, N: 2.0}

def run(args):
    hyp, ebn0, seed = args
    rng = np.random.default_rng(seed)
    A, bits = D.constellation("qpsk"); N = K = 4
    s2 = HYP[hyp](K, N) / (2 * 10 ** (ebn0 / 10))
    st = {"trig": np.zeros(K), "n": np.zeros(K), "cand": 0}
    e = {"SIC": 0, "MF-SIC": 0, "ML": 0}; nb = 0
    for it in range(25):
        B = 4000
        H = (rng.standard_normal((B, N, K)) + 1j * rng.standard_normal((B, N, K))) / np.sqrt(2)
        idx = rng.integers(0, 4, (B, K)); x = A[idx]
        r = np.einsum("bnk,bk->bn", H, x) + np.sqrt(s2 / 2) * (rng.standard_normal((B, N)) + 1j * rng.standard_normal((B, N)))
        for name, xh in (("SIC", D.sic(r, H, s2, A)),
                         ("MF-SIC", D.mf_sic(r, H, s2, A, M=4, dth=0.5, stats=st)),
                         ("ML", D.ml(r, H, A))):
            e[name] += int(np.sum(bits[idx] != bits[D.slice_idx(xh, A)]))
        nb += B * K * 2
    return dict(hyp=hyp, ebn0=ebn0, **{k: v / nb for k, v in e.items()},
                sac=[round(100 * t / n, 2) for t, n in zip(st["trig"], st["n"])])

if __name__ == "__main__":
    jobs = [(h, e, i) for i, (h, e) in enumerate([(h, e) for h in HYP for e in (12.0, 16.0)])]
    with Pool(10) as p:
        for r in p.map(run, jobs):
            print(f"{r['hyp']:30s} {r['ebn0']:4.0f}dB  SIC={r['SIC']:.1e} MF={r['MF-SIC']:.1e} ML={r['ML']:.1e}  SAC%={r['sac']}")
