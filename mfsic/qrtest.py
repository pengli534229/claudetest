"""Compare the paper's MF-SIC with the QR-domain reformulation (4x4 QPSK/16QAM)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import detectors as D
rng = np.random.default_rng(7)
for mod, ebs, dth_qr in (("qpsk", (8, 12, 16), 0.5), ("16qam", (9, 11, 13), 0.15)):
    A, bits = D.constellation(mod); C = len(A); bps = int(np.log2(C)); N = K = 4
    M = 4 if mod == "qpsk" else 8
    for eb in ebs:
        s2 = K / (bps * 10 ** (eb / 10)); e = {}; nb = 0
        for it in range(60):
            B = 2000
            H = (rng.standard_normal((B, N, K)) + 1j * rng.standard_normal((B, N, K))) / np.sqrt(2)
            idx = rng.integers(0, C, (B, K)); x = A[idx]
            r = np.einsum("bnk,bk->bn", H, x) + np.sqrt(s2/2) * (rng.standard_normal((B, N)) + 1j*rng.standard_normal((B, N)))
            outs = {"SIC": D.sic(r, H, s2, A, unbias=True),
                    "MF-SIC paper": D.mf_sic(r, H, s2, A, M=M, dth=0.5 if mod == "qpsk" else 0.15),
                    "MF-SIC QR": D.mf_sic_qr(r, H, s2, A, M=M, dth=dth_qr)}
            for n, xh in outs.items():
                e[n] = e.get(n, 0) + int(np.sum(bits[idx] != bits[D.slice_idx(xh, A)]))
            nb += B * K * bps
        print(mod, eb, "dB  " + "  ".join(f"{n}={v/nb:.2e}" for n, v in e.items()), flush=True)
