"""Re-implementation of the detectors in
P. Li, R. C. de Lamare, R. Fa, "Multiple Feedback Successive Interference
Cancellation Detection for Multiuser MIMO Systems", IEEE TWC 2011.

All detectors are vectorised over a batch of B independent channel uses:
    r : (B, N)      received vectors
    H : (B, N, K)   channel matrices
Returned symbol estimates are (B, K) complex arrays in the ORIGINAL user order.

Ambiguities in the paper are exposed as switches:
    unbias  -- divide the MMSE output u_k by g_k = w_k^H h_k before slicing / SAC.
               The paper applies Q() and the SAC directly to u_k (biased).
    order   -- 'norm'   : decreasing column norm ("decreasing SNR", as in paper)
               'vblast' : MMSE V-BLAST ordering (max post-detection SINR per stage)
"""
import itertools
import numpy as np


# ----------------------------------------------------------------------------
# constellations (unit average energy, Gray mapped)
# ----------------------------------------------------------------------------
def constellation(mod):
    if mod == "qpsk":
        bits = np.array(list(itertools.product([0, 1], repeat=2)))
        pts = ((1 - 2 * bits[:, 0]) + 1j * (1 - 2 * bits[:, 1])) / np.sqrt(2)
    elif mod == "16qam":
        lvl = {(0, 0): -3, (0, 1): -1, (1, 1): 1, (1, 0): 3}
        bits = np.array(list(itertools.product([0, 1], repeat=4)))
        pts = np.array([lvl[(b[0], b[1])] + 1j * lvl[(b[2], b[3])] for b in bits]) / np.sqrt(10)
    else:
        raise ValueError(mod)
    return pts.astype(complex), bits.astype(np.int8)


def slice_idx(u, A):
    """index of nearest constellation point, works for any shape of u"""
    return np.argmin(np.abs(u[..., None] - A), axis=-1)


# ----------------------------------------------------------------------------
# ordering and MMSE nulling vectors
# ----------------------------------------------------------------------------
def mmse_sic_filters(H, sigma2):
    """W[:, :, k] = (Hbar_k Hbar_k^H + sigma2 I)^-1 h_k with Hbar_k = H[:, :, k:]
    (H already in detection order).  Also returns g_k = w_k^H h_k (real, in (0,1))."""
    B, N, K = H.shape
    W = np.empty((B, N, K), complex)
    I = np.eye(N)
    for k in range(K):
        Hb = H[:, :, k:]
        R = Hb @ Hb.conj().transpose(0, 2, 1) + sigma2 * I
        W[:, :, k] = np.linalg.solve(R, H[:, :, k:k + 1])[:, :, 0]
    g = np.real(np.einsum("bnk,bnk->bk", W.conj(), H))
    return W, g


def detection_order(H, sigma2, order="norm"):
    B, N, K = H.shape
    if order == "norm":
        return np.argsort(-np.sum(np.abs(H) ** 2, axis=1), axis=1)
    if order == "vblast":
        perm = np.zeros((B, K), int)
        remaining = np.tile(np.arange(K), (B, 1))
        I = np.eye(N)
        for k in range(K):
            Hr = np.take_along_axis(H, remaining[:, None, :], axis=2)
            R = Hr @ Hr.conj().transpose(0, 2, 1) + sigma2 * I
            Rinv_H = np.linalg.solve(R, Hr)
            g = np.real(np.einsum("bnk,bnk->bk", Hr.conj(), Rinv_H))  # SINR/(1+SINR)
            j = np.argmax(g, axis=1)
            perm[:, k] = remaining[np.arange(B), j]
            mask = np.ones_like(remaining, bool)
            mask[np.arange(B), j] = False
            remaining = remaining[mask].reshape(B, K - k - 1)
        return perm
    raise ValueError(order)


def permute(H, perm):
    return np.take_along_axis(H, perm[:, None, :], axis=2)


def unpermute(s, perm):
    out = np.empty_like(s)
    np.put_along_axis(out, perm, s, axis=1)
    return out


# ----------------------------------------------------------------------------
# reference detectors
# ----------------------------------------------------------------------------
def lmmse(r, H, sigma2, A):
    B, N, K = H.shape
    G = H.conj().transpose(0, 2, 1) @ H + sigma2 * np.eye(K)
    x = np.linalg.solve(G, (H.conj().transpose(0, 2, 1) @ r[:, :, None]))[:, :, 0]
    # unbias: diag of (G^-1 H^H H)
    Gi = np.linalg.inv(G)
    bias = np.real(np.einsum("bkj,bjk->bk", Gi, H.conj().transpose(0, 2, 1) @ H))
    return A[slice_idx(x / bias, A)]


def ml(r, H, A, chunk=4096):
    B, N, K = H.shape
    C = len(A)
    idx = np.array(list(itertools.product(range(C), repeat=K)))  # (C^K, K)
    best = np.full(B, np.inf)
    best_i = np.zeros(B, int)
    for s0 in range(0, len(idx), chunk):
        S = A[idx[s0:s0 + chunk]]                          # (c, K)
        e = r[:, None, :] - np.einsum("bnk,ck->bcn", H, S)  # (B, c, N)
        m = np.sum(np.abs(e) ** 2, axis=2)
        j = np.argmin(m, axis=1)
        mj = m[np.arange(B), j]
        upd = mj < best
        best[upd] = mj[upd]
        best_i[upd] = s0 + j[upd]
    return A[idx[best_i]]


# ----------------------------------------------------------------------------
# SIC and MF-SIC  (operate on ordered channel Ho, return ordered estimates)
# ----------------------------------------------------------------------------
def _sic_complete(rc, Ho, W, g, A, k0, s, unbias):
    """greedy SIC for layers k0..K-1 starting from residual rc; writes into s."""
    K = Ho.shape[2]
    rc = rc.copy()
    for q in range(k0, K):
        u = np.einsum("bn,bn->b", W[:, :, q].conj(), rc)
        if unbias:
            u = u / g[:, q]
        s[:, q] = A[slice_idx(u, A)]
        rc -= Ho[:, :, q] * s[:, q][:, None]
    return s


def mf_sic_ordered(r, Ho, W, g, A, M=4, dth=0.5, unbias=False, stats=None,
                   sac_unbias=None):
    """MF-SIC of Table I on an already ordered channel.
    sac_unbias: if not None, overrides `unbias` for the SAC distance only."""
    B, N, K = Ho.shape
    if sac_unbias is None:
        sac_unbias = unbias
    s = np.zeros((B, K), complex)
    rc = r.copy()
    best_metric = None
    for k in range(K):
        u_raw = np.einsum("bn,bn->b", W[:, :, k].conj(), rc)
        u_sl = u_raw / g[:, k] if unbias else u_raw
        s[:, k] = A[slice_idx(u_sl, A)]
        if sac_unbias == "post":
            # NEW: posterior-probability SAC. z = u/g = s + e, var(e) = (1-g)/g
            # (unit-energy symbols, Gaussian approx.).  d = 1 - max_a P(a|z),
            # i.e. the estimated probability that the hard decision is wrong.
            z = u_raw / g[:, k]
            ve = np.maximum((1 - g[:, k]) / g[:, k], 1e-12)
            ll = -np.abs(z[:, None] - A) ** 2 / ve[:, None]
            ll -= ll.max(axis=1, keepdims=True)
            p = np.exp(ll)
            d = 1 - p.max(axis=1) / p.sum(axis=1)
        else:
            u_sac = u_raw / g[:, k] if sac_unbias else u_raw
            d = np.min(np.abs(u_sac[:, None] - A), axis=1)
        unrel = np.where(d > dth)[0]
        if stats is not None:
            stats["trig"][k] += len(unrel)
            stats["n"][k] += B
        if len(unrel) and M > 1:
            sub = unrel
            cand = np.argsort(np.abs(u_sl[sub, None] - A), axis=1)[:, :M]  # (b, M)
            metrics = np.empty((len(sub), M))
            for m in range(M):
                b = s[sub].copy()
                b[:, k] = A[cand[:, m]]
                rr = rc[sub] - Ho[sub, :, k] * b[:, k][:, None]
                b = _sic_complete(rr, Ho[sub], W[sub], g[sub], A, k + 1, b, unbias)
                e = r[sub] - np.einsum("bnk,bk->bn", Ho[sub], b)
                metrics[:, m] = np.sum(np.abs(e) ** 2, axis=1)
            mopt = np.argmin(metrics, axis=1)
            s[sub, k] = A[cand[np.arange(len(sub)), mopt]]
            if stats is not None:
                stats["cand"] += len(sub) * M
        rc = rc - Ho[:, :, k] * s[:, k][:, None]
    return s


def sic(r, H, sigma2, A, order="norm", unbias=False):
    perm = detection_order(H, sigma2, order)
    Ho = permute(H, perm)
    W, g = mmse_sic_filters(Ho, sigma2)
    s = _sic_complete(r, Ho, W, g, A, 0, np.zeros((len(r), H.shape[2]), complex), unbias)
    return unpermute(s, perm)


def mf_sic(r, H, sigma2, A, M=4, dth=0.5, order="norm", unbias=False, stats=None,
           sac_unbias=None):
    perm = detection_order(H, sigma2, order)
    Ho = permute(H, perm)
    W, g = mmse_sic_filters(Ho, sigma2)
    s = mf_sic_ordered(r, Ho, W, g, A, M, dth, unbias, stats, sac_unbias)
    return unpermute(s, perm)


# ----------------------------------------------------------------------------
# multi-branch
# ----------------------------------------------------------------------------
def matlab_perms(K):
    """rows of MATLAB perms(1:K) (reverse lexicographic), 0-based."""
    return sorted(itertools.permutations(range(K)), reverse=True)


def fsb_patterns(K, codebook):
    """Ordering patterns for MB processing.
    ASSUMPTION: pattern p (1-based index into MATLAB perms(1:K)) is read in
    reverse so that p=1 is the identity (the plain SIC order), p=2 swaps the
    first two layers, ...  Patterns are applied on top of the base order."""
    P = matlab_perms(K)
    return [np.array(P[p - 1][::-1]) for p in codebook if p <= len(P)]


def mb_mf_sic(r, H, sigma2, A, patterns, M=4, dth=0.5, order="norm", unbias=False,
              use_mf=True):
    B, N, K = H.shape
    base = detection_order(H, sigma2, order)
    best = np.full(B, np.inf)
    out = np.zeros((B, K), complex)
    for T in patterns:
        perm = base[:, T]
        Ho = permute(H, perm)
        W, g = mmse_sic_filters(Ho, sigma2)
        if use_mf:
            s = mf_sic_ordered(r, Ho, W, g, A, M, dth, unbias)
        else:
            s = _sic_complete(r, Ho, W, g, A, 0, np.zeros((B, K), complex), unbias)
        J = np.sum(np.abs(r - np.einsum("bnk,bk->bn", Ho, s)) ** 2, axis=1)
        upd = J < best
        best[upd] = J[upd]
        out[upd] = unpermute(s, perm)[upd]
    return out


# ----------------------------------------------------------------------------
# NEW: QR-domain MF-SIC (hardware-oriented reformulation)
# ----------------------------------------------------------------------------
def mmse_qr(H, sigma2, perm):
    """MMSE-extended QR:  [H; sigma I] P = Q R.  Columns are reversed so that the
    first layer in `perm` sits in the LAST row of R (detected first by back-subst.)."""
    B, N, K = H.shape
    Ho = permute(H, perm[:, ::-1])
    Hx = np.concatenate([Ho, np.sqrt(sigma2) * np.broadcast_to(np.eye(K), (B, K, K))], axis=1)
    Q, R = np.linalg.qr(Hx)                     # Q:(B,N+K,K) R:(B,K,K)
    # make diag(R) real positive
    ph = np.exp(-1j * np.angle(np.diagonal(R, axis1=1, axis2=2)))
    R = R * ph[:, :, None]
    Q = Q * ph.conj()[:, None, :]
    return Q, R


def mf_sic_qr(r, H, sigma2, A, M=4, dth=0.5, order="norm", stats=None):
    """MF-SIC where nulling = back substitution on R and candidate selection uses
    the extended-domain metric ||y - R b||^2 - sigma2||b||^2 (== ||r - Hb||^2 + c).
    Candidate cost: O(K^2) per candidate instead of O(NK) filters + O(NK) metric."""
    B, N, K = H.shape
    perm = detection_order(H, sigma2, order)
    Q, R = mmse_qr(H, sigma2, perm)
    y = np.einsum("bmk,bm->bk", Q[:, :N, :].conj(), r)     # Q1^H r
    s = np.zeros((B, K), complex)                           # in R-row order
    for k in range(K - 1, -1, -1):
        z = (y[:, k] - np.einsum("bj,bj->b", R[:, k, k + 1:], s[:, k + 1:])) / R[:, k, k].real
        s[:, k] = A[slice_idx(z, A)]
        d = np.min(np.abs(z[:, None] - A), axis=1)
        unrel = np.where(d > dth)[0]
        if stats is not None:
            stats["trig"][K - 1 - k] += len(unrel)
            stats["n"][K - 1 - k] += B
        if len(unrel) and M > 1:
            sub = unrel
            cand = np.argsort(np.abs(z[sub, None] - A), axis=1)[:, :M]
            Rs, ys = R[sub], y[sub]
            met = np.empty((len(sub), M))
            for m in range(M):
                b = s[sub].copy()
                b[:, k] = A[cand[:, m]]
                for q in range(k - 1, -1, -1):
                    zq = (ys[:, q] - np.einsum("bj,bj->b", Rs[:, q, q + 1:], b[:, q + 1:])) / Rs[:, q, q].real
                    b[:, q] = A[slice_idx(zq, A)]
                # ||r-Hb||^2 = ||y-Rb||^2 - sigma2||b||^2 + const  (exact equivalence)
                met[:, m] = (np.sum(np.abs(ys - np.einsum("bij,bj->bi", Rs, b)) ** 2, axis=1)
                             - sigma2 * np.sum(np.abs(b) ** 2, axis=1))
            s[sub, k] = A[cand[np.arange(len(sub)), met.argmin(1)]]
        # (no explicit cancellation: handled by the R[k, k+1:] terms)
    return unpermute(s[:, ::-1], perm)
