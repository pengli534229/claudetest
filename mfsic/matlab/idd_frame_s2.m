function out = idd_frame_s2(rs, s2, NI, V)
% Scenario S2: IDD frame of the paper's Sec. V set-up (same generator as idd_frame.m):
% K = 8, N_R = 8, (7,5)_8 code, 498 info + 2 tail bits, random interleaver per user,
% 500 QPSK symbols {1, j, -1, -j} (Gray), one Rayleigh channel per frame, perfect CSI.
% Variants V(v): .det1 = front end of iteration 1, .detn = detector of iterations >= 2
%   'sc'     MMSE-PIC soft cancellation (idd_sc)        'list'   paper-gate MF-SIC list LLRs
%   'glsic'  GL-SIC list LLRs (posterior gate .th, M=4; priors only enter the LLRs)
%   'glsicp' GL-SIC with prior-aware candidate generation (glsic.m lp) when priors exist
%   optional .cap: max MF layers per vector for the GL-SIC front ends (NaN/absent = none)
%   'ep'     EP (real form, .T iterations, a-priori input)
%   'kbest'  soft K-best (.Kb survivors, a-priori input)     'su' single-user bound
K = 8; N = 8; Tinfo = 498; tr = poly2trellis(3, [7 5]);
A = exp(1j * pi/2 * (0:3)).'; Bm = [0 0; 0 1; 1 1; 1 0]; map2 = [1 2 4 3];
msg = randi(rs, [0 1], K, Tinfo); n = 2 * (Tinfo + 2); T = n / 2;
perm = zeros(K, n); ci = zeros(K, n);
for k = 1:K
    c = convenc([msg(k, :) 0 0], tr); perm(k, :) = randperm(rs, n); ci(k, :) = c(perm(k, :));
end
S = A(map2(2 * ci(:, 1:2:end) + ci(:, 2:2:end) + 1)); S = reshape(S, K, T);
H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
R = H * S + sqrt(s2/2) * (randn(rs, N, T) + 1j * randn(rs, N, T));
[~, ord] = sort(sum(abs(H).^2, 1), 'descend'); Pq = glsic_prep(H(:, ord), s2);
nv = numel(V); err = zeros(nv, NI); fe = zeros(nv, NI); trig = zeros(nv, 1); mul = zeros(nv, NI);
for v = 1:nv
    if strcmp(V(v).det1, 'su')
        n2 = sum(abs(H).^2, 1).';
        Z = S + (H' * (R - H * S)) ./ n2;
        [l1, l2] = idd_demap(Z, repmat(s2 ./ n2, 1, T), zeros(K, T), zeros(K, T), A, Bm);
        [~, ~, e, f] = dec(l1, l2); err(v, :) = e; fe(v, :) = f; continue
    end
    La1 = zeros(K, T); La2 = zeros(K, T);
    for it = 1:NI
        if it == 1, d = V(v).det1; else, d = V(v).detn; end
        [l1, l2, nt, nm] = front(d, V(v), La1, La2);
        trig(v) = trig(v) + nt; mul(v, it) = nm;
        [La1, La2, err(v, it), fe(v, it)] = dec(l1, l2);
    end
end
out = struct('err', err, 'fe', fe, 'trig', trig, 'mul', mul);

    function [l1, l2, nt, nm] = front(d, Vv, La1, La2)
        nt = 0; nm = 0;
        switch d
            case 'sc'
                [l1, l2] = idd_sc(R, H, s2, La1, La2, A, Bm, 0);
                % per vector: H Lam H' (2N^2K), N x N Cholesky (2N^3/3), K solves (4N^2K),
                % filter/outputs (8NK)
                nm = 2 * N^2 * K + 2 * N^3 / 3 + 4 * N^2 * K + 8 * N * K;
            case 'list'
                [l1, l2, nt] = idd_iter1(R, H, s2, A, Bm, 'list', false); nm = nan;
            otherwise
                l1 = zeros(K, T); l2 = zeros(K, T);
                for t = 1:T
                    La = [La1(:, t), La2(:, t)];
                    switch d
                        case 'ep'
                            [Le, ~, m] = det_ep(R(:, t), H, s2, A, Bm, La, Vv.T, 0.9);
                        case 'kbest'
                            [Lo, ~, m] = det_kbest(R(:, t), Pq, A, Bm, La(ord, :), Vv.Kb, 8);
                            Le = zeros(K, 2); Le(ord, :) = Lo;
                        case {'glsic', 'glsicp'}
                            lpr = [];                    % prior-aware list once priors exist
                            if strcmp(d, 'glsicp') && any(La(:))
                                lpr = (La(ord, :) * (1 - 2 * Bm).') / 2;
                            end
                            cp = inf; if isfield(Vv, 'cap') && ~isnan(Vv.cap), cp = Vv.cap; end
                            [~, Xc, met, tg, m] = glsic(R(:, t), Pq, A, 4, Vv.th, 'post', lpr, cp);
                            [Lo, m2] = glsic_llr(Pq.Qh * R(:, t), Pq, A, Bm, Xc, met, La(ord, :), 20);
                            Le = zeros(K, 2); Le(ord, :) = Lo; m = m + m2; nt = nt + sum(tg);
                    end
                    l1(:, t) = Le(:, 1); l2(:, t) = Le(:, 2); nm = nm + m;
                end
                nm = nm / T;
        end
    end

    function [La1, La2, e, f] = dec(l1, l2)
        Li = zeros(K, n); Li(:, 1:2:end) = l1; Li(:, 2:2:end) = l2;
        Lc = zeros(K, n); for kk = 1:K, Lc(kk, perm(kk, :)) = Li(kk, :); end
        [Lx, Lu] = idd_bcjr(Lc, tr, Tinfo);
        bad = (Lu < 0) ~= msg; e = sum(bad(:)); f = sum(any(bad, 2));
        Lai = zeros(K, n); for kk = 1:K, Lai(kk, :) = Lx(kk, perm(kk, :)); end
        La1 = Lai(:, 1:2:end); La2 = Lai(:, 2:2:end);
    end
end
