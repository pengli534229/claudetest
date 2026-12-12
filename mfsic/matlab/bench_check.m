% Correctness checks for the Phase 2 benchmark detectors.
%  C1  EP with T = 0 equals MMSE-PIC (idd_sc) extrinsic LLRs, QPSK, random priors
%  C2  K-best with Kb = Ca^K equals brute-force max-log APP (with priors):
%      4x4 QPSK and 3x3 16-QAM
%  C3  uncoded BER sanity, 4x4 QPSK: LMMSE >= EP(T=5) ~ ML, K-best(16) ~ ML
rs = RandStream('mt19937ar', 'Seed', 99); fail = 0;

% ---- C1 ------------------------------------------------------------------------
A = exp(1j * pi/2 * (0:3)).'; Bm = [0 0; 0 1; 1 1; 1 0];
N = 8; K = 8; T = 200; s2 = 0.4; emax = 0;
for f = 1:10
    H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
    R = H * A(randi(rs, 4, K, T)) + sqrt(s2/2) * (randn(rs, N, T) + 1j * randn(rs, N, T));
    La1 = 2 * randn(rs, K, T); La2 = 2 * randn(rs, K, T);
    [L1, L2] = idd_sc(R, H, s2, La1, La2, A, Bm, 0);
    for t = 1:T
        Le = det_ep(R(:, t), H, s2, A, Bm, [La1(:, t), La2(:, t)], 0, [], 'complex');
        emax = max(emax, max(abs(Le - [L1(:, t), L2(:, t)]), [], 'all'));
    end
end
fprintf('C1  max |LLR_EP(T=0) - LLR_MMSE-PIC| = %.1e\n', emax);
if emax > 1e-6, fail = fail + 1; fprintf('    FAIL\n'); end
% C1b: real-valued EP with T = 0 and no priors equals the complex form (same MMSE)
emax = 0;
for t = 1:500
    H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
    r = H * A(randi(rs, 4, K, 1)) + sqrt(s2/2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
    emax = max(emax, max(abs(det_ep(r, H, s2, A, Bm, [], 0, [], 'real') - det_ep(r, H, s2, A, Bm, [], 0, [], 'complex')), [], 'all'));
end
fprintf('C1b max |LLR_EP_real(T=0) - LLR_EP_complex(T=0)|, no priors = %.1e\n', emax);
if emax > 1e-6, fail = fail + 1; fprintf('    FAIL\n'); end

% ---- C2 ------------------------------------------------------------------------
for c = 1:2
    if c == 1, [A, bits] = mf_const('qpsk'); K = 4; N = 4; else, [A, bits] = mf_const('16qam'); K = 3; N = 3; end
    Ca = numel(A); B = log2(Ca);
    Iall = dec2base(0:Ca^K-1, Ca, K) - '0' + 1;            % Ca^K x K symbol indices
    Iall(Iall > 10) = Iall(Iall > 10) - 7;                  % dec2base letters (A..F)
    Iall = Iall.'; Sall = A(Iall);
    emax = 0;
    for t = 1:300
        s2 = 10^(-randi(rs, [5 20]) / 10);
        H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
        r = H * A(randi(rs, Ca, K, 1)) + sqrt(s2/2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
        La = 1.5 * randn(rs, K, B);
        P = glsic_prep(H, s2);
        Le = det_kbest(r, P, A, bits, La, Ca^K, 1e9);
        d = sum(abs(r - H * Sall).^2, 1) / s2;
        for k = 1:K, d = d - ((1 - 2 * bits(Iall(k, :), :)) * La(k, :).').' / 2; end
        Lb = zeros(K, B);
        for k = 1:K
            bk = bits(Iall(k, :), :);
            for i = 1:B
                dd = d + (1 - 2 * bk(:, i).') * La(k, i) / 2;
                Lb(k, i) = min(dd(bk(:, i) == 1)) - min(dd(bk(:, i) == 0));
            end
        end
        emax = max(emax, max(abs(Le - Lb), [], 'all'));
    end
    fprintf('C2  case %d: max |LLR_Kbest(full) - LLR_maxlog(brute force)| = %.1e\n', c, emax);
    if emax > 1e-6, fail = fail + 1; fprintf('    FAIL\n'); end
end

% ---- C3 ------------------------------------------------------------------------
[A, bits] = mf_const('qpsk'); K = 4; N = 4; Ca = 4;
Sall = A(dec2base(0:Ca^K-1, Ca, K) - '0' + 1).';
for eb = [8 12 16]
    s2 = K / (2 * 10^(eb / 10)); ne = zeros(1, 6); nv = 2e4; mep = 0; mkb = 0;
    for t = 1:nv
        H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
        idx = randi(rs, Ca, K, 1);
        r = H * A(idx) + sqrt(s2/2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
        [~, ord] = sort(sum(abs(H).^2, 1), 'descend'); P = glsic_prep(H(:, ord), s2);
        xs = cell(1, 6);
        [~, xs{6}] = det_ep(r, H, s2, A, bits, [], 5, [], 'complex');
        xs{1} = det_lmmse(r, H, s2, A);
        [~, xs{2}, nm] = det_ep(r, H, s2, A, bits, [], 5); mep = mep + nm;
        [~, so, nm] = det_kbest(r, P, A, bits, [], 16); mkb = mkb + nm;
        xs{3} = zeros(K, 1); xs{3}(ord) = so;
        so = glsic(r, P, A, 4, 0.05, 'post'); xs{4} = zeros(K, 1); xs{4}(ord) = so;
        xs{5} = det_ml(r, H, Sall);
        for d = 1:6
            [~, ih] = min(abs(xs{d} - A.'), [], 2);
            ne(d) = ne(d) + sum(sum(bits(idx, :) ~= bits(ih, :)));
        end
    end
    fprintf('C3  %2d dB  BER  LMMSE %.2e  EP-real(5) %.2e  K-best(16) %.2e  GL-SIC(0.05) %.2e  ML %.2e  EP-cplx(5) %.2e   mults EP %.0f  Kbest %.0f\n', ...
        eb, ne / (nv * K * 2), mep / nv, mkb / nv);
end
fprintf('%d check(s) failed\n', fail);
