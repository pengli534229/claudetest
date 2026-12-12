function out = ldpc_frame(rs, cfg, dets)
% One coded frame of scenario S1 (single-pass receiver, no IDD):
%  K users x N_R antennas, each user one NR LDPC codeword (base graph 2, lifting Zc,
%  Kinfo = 10 Zc info bits), rate Kinfo/E by taking the first E bits of the encoded
%  block (NR rv0 rate matching without filler bits or the NR bit interleaver), then a
%  random per-user interleaver.  Gray QAM from mf_const.  H constant for cfg.coh
%  consecutive symbol vectors (one resource block), independent across blocks;
%  Kronecker exponential correlation rho at both ends.  All detectors see the same
%  frame.  LLRs L = log P(0)/P(1) into nrLDPCDecode (belief propagation, cfg.maxit).
% cfg: K, N, mod, Zc, E, s2, rho, coh, maxit, clip
% dets: struct array (name, type, par) - types lmmse | sic | ep | kbest | glsic
%       (glsic par: M, th, optional cap = max MF layers per vector)
% out: err, fe (per detector), nmul histogram (bin 50), nmul sum/max, mf triggers
K = cfg.K; N = cfg.N; [A, bits] = mf_const(cfg.mod); Ca = numel(A); B = log2(Ca);
Kinfo = 10 * cfg.Zc; E = cfg.E; T = E / B; s2 = cfg.s2;
msg = int8(randi(rs, [0 1], Kinfo, K));
cw = zeros(E, K); pm = zeros(E, K);
for k = 1:K
    c = nrLDPCEncode(msg(:, k), 2);
    pm(:, k) = randperm(rs, E); cb = double(c(1:E)); cw(:, k) = cb(pm(:, k));
end
idx = zeros(K, T);
for k = 1:K, idx(k, :) = (2.^(B-1:-1:0)) * reshape(cw(:, k), B, T) + 1; end
X = A(idx); if isrow(X), X = X.'; end
Rr = cfg.rho.^abs((1:N)' - (1:N)); Rt = cfg.rho.^abs((1:K)' - (1:K));
Sr = sqrtm(Rr); St = sqrtm(Rt);
nb = ceil(T / cfg.coh); Hs = cell(nb, 1);
for b = 1:nb, Hs{b} = Sr * ((randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2)) * St; end
Y = zeros(N, T);
for t = 1:T, Y(:, t) = Hs{ceil(t / cfg.coh)} * X(:, t); end
Y = Y + sqrt(s2 / 2) * (randn(rs, N, T) + 1j * randn(rs, N, T));
nd = numel(dets); err = zeros(nd, 1); fe = zeros(nd, 1);
hb = 50; hist = zeros(nd, 4000); msum = zeros(nd, 1); mmax = zeros(nd, 1); trig = zeros(nd, 1);
for d = 1:nd
    D = dets(d); LL = zeros(K, B, T);
    for b = 1:nb
        H = Hs{b}; [~, ord] = sort(sum(abs(H).^2, 1), 'descend'); Ho = H(:, ord);
        P = glsic_prep(Ho, s2);
        if strcmp(D.type, 'lmmse')
            W = (H' * H + s2 * eye(K)) \ H'; g = real(sum(W.' .* H, 1)).';
        end
        for t = (b - 1) * cfg.coh + 1 : min(b * cfg.coh, T)
            r = Y(:, t);
            switch D.type
                case 'lmmse'
                    z = W * r; Le = demap_gen(z ./ g, (1 - g) ./ g, [], A, bits);
                    nm = 4 * N * K + 4 * K * Ca;
                case 'sic'
                    [Lo, nm] = sic_soft(r, P, A, bits); Le = zeros(K, B); Le(ord, :) = Lo;
                case 'ep'
                    eo = struct(); if isfield(D.par, 'opts'), eo = D.par.opts; end
                    [Le, ~, nm] = det_ep(r, H, s2, A, bits, [], D.par.T, D.par.beta, 'real', eo);
                case 'kbest'
                    [Lo, ~, nm] = det_kbest(r, P, A, bits, [], D.par.Kb, cfg.clip);
                    Le = zeros(K, B); Le(ord, :) = Lo;
                case 'glsic'
                    cp = inf; if isfield(D.par, 'cap'), cp = D.par.cap; end
                    [~, Xc, met, tr, nm] = glsic(r, P, A, D.par.M, D.par.th, 'post', [], cp);
                    [Lo, nm2] = glsic_llr(P.Qh * r, P, A, bits, Xc, met, [], cfg.clip);
                    Le = zeros(K, B); Le(ord, :) = Lo; nm = nm + nm2; trig(d) = trig(d) + sum(tr);
            end
            LL(:, :, t) = Le;
            msum(d) = msum(d) + nm; mmax(d) = max(mmax(d), nm);
            ib = min(floor(nm / hb) + 1, 4000); hist(d, ib) = hist(d, ib) + 1;
        end
    end
    for k = 1:K
        l = reshape(squeeze(LL(k, :, :)), [], 1);       % bit order = symbol MSB first
        li = zeros(E, 1); li(pm(:, k)) = l;               % de-interleave
        full = zeros(50 * cfg.Zc, 1); full(1:E) = li;     % punctured bits: LLR 0
        dec = nrLDPCDecode(full, 2, cfg.maxit);
        ne = sum(dec ~= msg(:, k)); err(d) = err(d) + ne; fe(d) = fe(d) + (ne > 0);
    end
end
out = struct('err', err, 'fe', fe, 'hist', hist, 'msum', msum, 'mmax', mmax, 'trig', trig, 'nvec', T);
end

function [Le, nm] = sic_soft(r, P, A, bits)
% MMSE-SIC (hard cancellation) with per-layer soft output from the unbiased
% filter output z/g, error variance (1-g)/g; layer order.
K = P.K; Ca = numel(A); y = P.Qh * r; s = zeros(K, 1); z = zeros(K, 1);
for k = 1:K
    zb = (y(k) - P.L(k, 1:k-1) * s(1:k-1)) / P.d(k);
    [~, i] = min(abs(zb - A)); s(k) = A(i); z(k) = zb / P.g(k);
end
Le = demap_gen(z, (1 - P.g) ./ P.g, [], A, bits);
nm = 4 * P.N * K + 2 * K * (K - 1) + 2 * K * Ca + 4 * K * Ca;
end
