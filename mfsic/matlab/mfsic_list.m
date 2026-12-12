function [s, X, trig] = mfsic_list(r, Ho, W, g, A, M, dth)
% MF-SIC (paper SAC, biased-distance test) that also returns every completed candidate.
K = size(Ho, 2);
s = zeros(K, 1); trig = 0; rc = r; X = zeros(K, 0);
for k = 1:K
    u = W(:, k)' * rc;
    [d, i0] = min(abs(u - A)); s(k) = A(i0);
    if M > 1 && d > dth
        trig = trig + 1;
        [~, ci] = sort(abs(u - A)); ci = ci(1:M);
        best = inf; bk = s(k);
        for m = 1:M
            b = s; b(k) = A(ci(m)); rr = rc - Ho(:, k) * b(k);
            for q = k+1:K
                [~, iq] = min(abs(W(:, q)' * rr - A)); b(q) = A(iq); rr = rr - Ho(:, q) * b(q);
            end
            X(:, end+1) = b; %#ok<AGROW>
            met = sum(abs(r - Ho * b).^2);
            if met < best, best = met; bk = b(k); end
        end
        s(k) = bk;
    end
    rc = rc - Ho(:, k) * s(k);
end
X(:, end+1) = s;
end
