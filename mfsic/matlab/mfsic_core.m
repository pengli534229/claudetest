function [s, trig] = mfsic_core(r, Ho, W, g, A, M, dth, sac, unbias)
% MF-SIC (Table I of the paper, with the index typos corrected) on an ordered channel.
%   sac    : 'dist'     - |u - a_f| on the biased MMSE output (paper)
%            'dist_unb' - same on u/g
%            'post'     - NEW: 1 - max_a P(a | u/g), Gaussian error var (1-g)/g
%   unbias : slice u/g instead of u.   M = 1 gives plain SIC.
K = size(Ho, 2);
s = zeros(K, 1); trig = false(K, 1); rc = r;
for k = 1:K
    u = W(:, k)' * rc;
    usl = u; if unbias, usl = u / g(k); end
    [~, i0] = min(abs(usl - A)); s(k) = A(i0);
    switch sac
        case 'post'
            z = u / g(k); ve = max((1 - g(k)) / g(k), 1e-12);
            ll = -abs(z - A).^2 / ve; p = exp(ll - max(ll)); d = 1 - max(p) / sum(p);
        case 'dist_unb'
            d = min(abs(u / g(k) - A));
        otherwise
            d = min(abs(u - A));
    end
    if M > 1 && d > dth
        trig(k) = true;
        [~, ci] = sort(abs(usl - A)); ci = ci(1:M);   % list includes Q(u) itself
        best = inf; bk = s(k);
        for m = 1:M
            b = s; b(k) = A(ci(m));
            rr = rc - Ho(:, k) * b(k);
            for q = k+1:K                            % greedy SIC completion
                uq = W(:, q)' * rr; if unbias, uq = uq / g(q); end
                [~, iq] = min(abs(uq - A)); b(q) = A(iq);
                rr = rr - Ho(:, q) * b(q);
            end
            met = sum(abs(r - Ho * b).^2);
            if met < best, best = met; bk = b(k); end
        end
        s(k) = bk;
    end
    rc = rc - Ho(:, k) * s(k);
end
end
