function [Le1, Le2, ntrig] = idd_iter1(R, H, s2, A, Bm, mode, bug)
% First IDD iteration with a SIC-type front end (ordering by decreasing column norm).
%  mode 'sic'   : MMSE-SIC; LLR of layer k from its filter output u_k
%  mode 'mfsic' : MF-SIC (M = 4, d_th = 0.5) decisions; LLR from the pre-MF u_k (paper)
%  mode 'list'  : NEW - max-log LLRs over the MF-SIC candidate list plus all single-bit
%                 flips of the best candidate
%  bug          : 2010 code (filters with s2/2, biased u demapped with scale 1/sigma)
[N, K] = size(H); T = size(R, 2);
[~, ord] = sort(sum(abs(H).^2, 1), 'descend'); Ho = H(:, ord);
s2f = s2; if bug, s2f = s2 / 2; end
[W, g] = mmse_filters(Ho, s2f);
ntrig = 0; Z = zeros(K, T);
switch mode
    case 'sic'
        Rc = R;
        for k = 1:K
            u = W(:, k)' * Rc; Z(k, :) = u;
            [~, i] = min(abs(u - A), [], 1); Rc = Rc - Ho(:, k) * A(i).';
        end
    case 'mfsic'
        S = zeros(K, T);
        for t = 1:T, [S(:, t), tr] = mfsic_core(R(:, t), Ho, W, g, A, 4, 0.5, 'dist', false); ntrig = ntrig + sum(tr); end
        Rc = R;
        for k = 1:K, Z(k, :) = W(:, k)' * Rc; Rc = Rc - Ho(:, k) * S(k, :); end
    case 'list'
        L1o = zeros(K, T); L2o = zeros(K, T);
        aidx = @(x) mod(round(angle(x) / (pi/2)), 4) + 1;   % A = exp(j*pi/2*(0:3))
        fl = zeros(4, 2);
        for a = 1:4, for i = 1:2, bb = Bm(a, :); bb(i) = 1 - bb(i); fl(a, i) = find(ismember(Bm, bb, 'rows')); end, end
        for t = 1:T
            [~, X, tr] = mfsic_list(R(:, t), Ho, W, g, A, 4, 0.5); ntrig = ntrig + tr;
            dm = sum(abs(R(:, t) - Ho * X).^2, 1) / s2;
            [~, ib] = min(dm); xb = X(:, ib); ix = aidx(xb);
            Xf = repmat(xb, 1, 2*K);
            for k = 1:K, for i = 1:2, Xf(k, 2*(k-1)+i) = A(fl(ix(k), i)); end, end
            X = [X, Xf]; dm = [dm, sum(abs(R(:, t) - Ho * Xf).^2, 1) / s2]; %#ok<AGROW>
            IX = aidx(X);
            for k = 1:K
                b1 = Bm(IX(k, :), 1).'; b2 = Bm(IX(k, :), 2).';
                L1o(k, t) = min(dm(b1 == 1)) - min(dm(b1 == 0));
                L2o(k, t) = min(dm(b2 == 1)) - min(dm(b2 == 0));
            end
        end
        Le1 = zeros(K, T); Le2 = zeros(K, T);
        Le1(ord, :) = max(min(L1o, 20), -20); Le2(ord, :) = max(min(L2o, 20), -20);
        return
end
if bug
    [l1, l2] = idd_demap(Z, sqrt(s2f) * ones(K, T), zeros(K, T), zeros(K, T), A, Bm);
else
    [l1, l2] = idd_demap(Z ./ g, repmat((1 - g) ./ g, 1, T), zeros(K, T), zeros(K, T), A, Bm);
end
Le1 = zeros(K, T); Le2 = zeros(K, T); Le1(ord, :) = l1; Le2(ord, :) = l2;
end
