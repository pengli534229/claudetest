% Equivalence tests for the QR-domain GL-SIC (glsic_prep / glsic / glsic_llr).
%  T1  z_1 and g_k of the QR form equal the MMSE-SIC filter quantities (mmse_filters)
%  T2  decisions + gate flags equal mfsic_core(...,'post',false), QPSK/16-QAM, 4x4/8x8
%  T3  met(x) - ||r - Ho x||^2 is the same constant for every candidate
%  T4  glsic_llr (QPSK, paper 'dist' gate) equals idd_iter1 'list' LLRs
% env GLSIC_NV: vectors per configuration (default 2e4)
nv = str2double(getenv('GLSIC_NV')); if isnan(nv), nv = 2e4; end
rs = RandStream('mt19937ar', 'Seed', 2026); fail = 0;
fprintf('GL-SIC checks, %d vectors per configuration\n', nv);

% ---- T1 ------------------------------------------------------------------------
e1 = 0; e2 = 0;
for t = 1:200
    N = 8; K = 8; s2 = 0.3;
    H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2); r = randn(rs, N, 1) + 1j * randn(rs, N, 1);
    [W, g] = mmse_filters(H, s2); P = glsic_prep(H, s2);
    y = P.Qh * r;
    e1 = max(e1, abs(W(:, 1)' * r - y(1) / P.d(1)));
    e2 = max(e2, max(abs(g - P.g)));
end
fprintf('T1  max|u_1 - z_1| = %.1e   max|g - g_QR| = %.1e\n', e1, e2);
if e1 > 1e-10 || e2 > 1e-10, fail = fail + 1; fprintf('    FAIL\n'); end

% ---- T2 / T3 -------------------------------------------------------------------
cfgs = {'qpsk', 4, 4, 4, [8 12 16], [0.05 0.2]; ...
        'qpsk', 8, 8, 4, [8 12], [0.05 0.2]; ...
        '16qam', 4, 4, 8, [12 16 20], [0.05 0.2]; ...
        '16qam', 8, 8, 8, [14 18], [0.1]};
for c = 1:size(cfgs, 1)
    [mod, N, K, M, ebs, ths] = cfgs{c, :};
    A = mf_const(mod); bps = log2(numel(A));
    for eb = ebs
        s2 = K / (bps * 10^(eb / 10));
        for th = ths
            nd = 0; nt = 0; ntr = 0; nm = 0; dmax = 0;
            for t = 1:nv
                H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
                x = A(randi(rs, numel(A), K, 1));
                r = H * x + sqrt(s2 / 2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
                [~, ord] = sort(sum(abs(H).^2, 1), 'descend'); Ho = H(:, ord);
                [W, g] = mmse_filters(Ho, s2);
                [s1, tr1] = mfsic_core(r, Ho, W, g, A, M, th, 'post', false);
                P = glsic_prep(Ho, s2);
                [s2v, X, met, tr2] = glsic(r, P, A, M, th, 'post');
                nd = nd + any(abs(s1 - s2v) > 1e-9); nt = nt + any(tr1 ~= tr2);
                ntr = ntr + sum(tr2); nm = nm + numel(met);
                cst = met - sum(abs(r - Ho * X).^2, 1);
                dmax = max(dmax, (max(cst) - min(cst)) / max(1, abs(cst(1))));
            end
            fprintf('T2/T3 %-5s %dx%d M=%d %2d dB th=%.2f: decision mismatch %d/%d, gate mismatch %d, MF rate %.2f%%, metric const spread %.1e\n', ...
                mod, N, K, M, eb, th, nd, nv, nt, 100 * ntr / (nv * K), dmax);
            if nd > 0 || nt > 0 || dmax > 1e-9, fail = fail + 1; fprintf('    FAIL\n'); end
        end
    end
end

% ---- T4 ------------------------------------------------------------------------
A = exp(1j * pi/2 * (0:3)).'; Bm = [0 0; 0 1; 1 1; 1 0];
K = 8; N = 8; T = 500; emax = 0;
for f = 1:20
    s2 = 1 / (0.996 * 10^((f - 8) / 10));
    H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
    S = A(randi(rs, 4, K, T)); R = H * S + sqrt(s2 / 2) * (randn(rs, N, T) + 1j * randn(rs, N, T));
    [L1, L2] = idd_iter1(R, H, s2, A, Bm, 'list', false);
    [~, ord] = sort(sum(abs(H).^2, 1), 'descend'); Ho = H(:, ord); P = glsic_prep(Ho, s2);
    for t = 1:T
        [~, X, met] = glsic(R(:, t), P, A, 4, 0.5, 'dist');
        Le = glsic_llr(P.Qh * R(:, t), P, A, Bm, X, met);
        Lr = zeros(K, 2); Lr(ord, :) = Le;
        emax = max(emax, max(abs(Lr - [L1(:, t), L2(:, t)]), [], 'all'));
    end
end
fprintf('T4  max |LLR_glsic - LLR_idd_iter1(list)| = %.1e\n', emax);
if emax > 1e-6, fail = fail + 1; fprintf('    FAIL\n'); end
% ---- T5: trigger cap -----------------------------------------------------------
%  cap respected; nmul <= glsic_wc; bound attained with MF forced on (th = 0, low SNR);
%  cap = inf identical to no cap (with and without priors)
for c = 1:2
    if c == 1, md = 'qpsk'; N = 4; K = 4; M = 4; else, md = '16qam'; N = 8; K = 8; M = 8; end
    [A, bits] = mf_const(md); Ca = numel(A); B = log2(Ca);
    for cap = [0 1 2 3 inf]
        viol = 0; over = 0; mx = 0; neq = 0;
        for t = 1:min(nv, 5000)
            s2 = K / (B * 10^(randi(rs, [-5 25]) / 10));
            H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
            r = H * A(randi(rs, Ca, K, 1)) + sqrt(s2 / 2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
            P = glsic_prep(H, s2);
            lp = []; if rem(t, 2) == 0, lp = (randn(rs, K, B) * (1 - 2 * bits).') / 2; end
            [s1, X1, m1, tr, nm] = glsic(r, P, A, M, 0.05, 'post', lp, cap);
            viol = viol + (sum(tr) > cap);
            over = over + (nm > glsic_wc(N, K, Ca, M, cap, ~isempty(lp), 'post'));
            if isinf(cap)
                [s0, X0, m0] = glsic(r, P, A, M, 0.05, 'post', lp);
                neq = neq + ~(isequal(s0, s1) && isequal(X0, X1) && isequal(m0, m1));
            end
            [~, ~, ~, ~, nm0] = glsic(r, P, A, M, 0, 'post', [], cap);   % forced MF
            mx = max(mx, nm0);
        end
        wc = glsic_wc(N, K, Ca, M, cap, false, 'post');
        fprintf('T5  %-5s %dx%d M=%d cap=%g: cap violations %d, above bound %d, forced-MF max %d / bound %d, cap=inf vs none differ %d\n', ...
            md, N, K, M, cap, viol, over, mx, wc, neq);
        if viol || over || neq || mx ~= wc, fail = fail + 1; fprintf('    FAIL\n'); end
    end
end
fprintf('%d test(s) failed\n', fail);
