% EP error-floor diagnosis in correlated channels (S1 set-up, uncoded symbol level).
% For each (rho, Eb/N0): symbol-vector error rate of EP variants vs its own MMSE start
% (T = 0) and K-best 32, plus numerical indicators (min 1 - Sigma_kk Lambda_k, invalid
% cavities, max Lambda).  Same channel model as ldpc_frame (Kronecker rho, 8x8 16-QAM,
% coded-axis noise s2 = 1/(Rc*4*Eb/N0), Rc = 1/2).  env EPD_NV vectors per point (2e4).
nv = str2double(getenv('EPD_NV')); if isnan(nv), nv = 2e4; end
[A, bits] = mf_const('16qam'); K = 8; N = 8; Ca = 16; B = 4;
V = {'EP T=0 (MMSE)', struct(), 0, 0.9;
     'EP T=5 original', struct(), 5, 0.9;
     'EP T=5 vrel 0.1', struct('vrel', 0.1), 5, 0.9;
     'EP T=5 vrel 0.3', struct('vrel', 0.3), 5, 0.9;
     'EP T=2', struct(), 2, 0.9;
     'EP T=10 beta 0.5', struct(), 10, 0.5;
     'EP T=5 epsv 1e-3', struct('epsv', 1e-3), 5, 0.9};
nvar = size(V, 1);
pts = [0 2; 0 6; 0.5 6; 0.5 9; 0.7 9; 0.7 12; 0.7 14];
for ip = 1:size(pts, 1)
    rho = pts(ip, 1); eb = pts(ip, 2); s2 = 1 / (0.5 * 4 * 10^(eb / 10));
    Sr = sqrtm(rho.^abs((1:N)' - (1:N))); St = sqrtm(rho.^abs((1:K)' - (1:K)));
    rs = RandStream('mt19937ar', 'Seed', 4242 + ip);
    ve = zeros(nvar + 1, 1); se = zeros(nvar + 1, 1); bitw = zeros(nvar, 1); bitw8 = zeros(nvar, 1);
    md = inf(nvar, 1); nb = zeros(nvar, 1); ml = zeros(nvar, 1); nr = zeros(nvar, 1);
    for t = 1:nv
        H = Sr * ((randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2)) * St;
        idx = randi(rs, Ca, K, 1); x = A(idx);
        r = H * x + sqrt(s2 / 2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
        for v = 1:nvar
            [Le, xh, ~, in] = det_ep(r, H, s2, A, bits, [], V{v, 3}, V{v, 4}, 'real', V{v, 2});
            e = sum(xh ~= x); ve(v) = ve(v) + (e > 0); se(v) = se(v) + e;
            % confidently wrong LLRs: |L| >= 20 with the wrong sign
            bw = bits(idx, :); bitw(v) = bitw(v) + sum(sum((abs(Le) >= 20) & ((Le < 0) ~= bw)));
            bitw8(v) = bitw8(v) + sum(sum((abs(Le) >= 8) & ((Le < 0) ~= bw)));
            md(v) = min(md(v), in.min_den); nb(v) = nb(v) + in.nbad; ml(v) = max(ml(v), in.max_lam); nr(v) = nr(v) + in.rolled;
        end
        [~, ord] = sort(sum(abs(H).^2, 1), 'descend'); P = glsic_prep(H(:, ord), s2);
        [~, so] = det_kbest(r, P, A, bits, [], 32); xk = zeros(K, 1); xk(ord) = so;
        e = sum(xk ~= x); ve(end) = ve(end) + (e > 0); se(end) = se(end) + e;
    end
    fprintf('\nrho %.1f  Eb/N0 %d dB  (%d vectors)\n', rho, eb, nv);
    fprintf('  %-26s %9s %9s %10s %9s %9s %9s\n', 'detector', 'VER', 'SER', 'wrong|L|>20', 'wrong|L|>8', 'min den', 'max Lam');
    for v = 1:nvar
        fprintf('  %-26s %9.2e %9.2e %10d %10d %9.1e %9.1e\n', V{v, 1}, ve(v) / nv, se(v) / (nv * K), bitw(v), bitw8(v), md(v), ml(v));
    end
    fprintf('  %-26s %9.2e %9.2e\n', 'K-best 32', ve(end) / nv, se(end) / (nv * K));
end
