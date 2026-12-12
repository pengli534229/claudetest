function [Le1, Le2] = idd_sc(R, H, s2, La1, La2, A, Bm, bug)
% MMSE soft interference cancellation (SC/MMSE, Wang & Poor) for one block.
% bug: 0 = correct; 1 = 2010 PIC_detector.m (residual variance 1 - s.^2 instead of 1 - |s|^2,
% filter regularised with sigma^2 = s2/2, biased output demapped with scale 1/sigma, no priors);
% 2 = variance bug only; 3 = scaling bugs only (s2/2 filter + 1/sigma demap of biased output).
[N, K] = size(H); T = size(R, 2);
lp = zeros(K, T, 4);
for a = 1:4, lp(:, :, a) = (1 - 2*Bm(a,1)) * La1/2 + (1 - 2*Bm(a,2)) * La2/2; end
P = exp(lp - max(lp, [], 3)); P = P ./ sum(P, 3);
sb = sum(P .* reshape(A, 1, 1, 4), 3);
vb = any(bug == [1 2]); sbug = any(bug == [1 3]);
if vb, lam = 1 - sb.^2; else, lam = 1 - abs(sb).^2; end
s2f = s2; if sbug, s2f = s2 / 2; end
Z = zeros(K, T); V = zeros(K, T); I = eye(N);
for t = 1:T
    Rt = H * (lam(:, t) .* H') + s2f * I;
    Q = Rt \ H;  a = sum(conj(H) .* Q, 1).';  c = 1 - lam(:, t);
    W = Q ./ (1 + c .* a).';
    mu = sum(conj(W) .* H, 1).';
    u = W' * (R(:, t) - H * sb(:, t)) + mu .* sb(:, t);
    if sbug, Z(:, t) = u; else, Z(:, t) = u ./ mu; V(:, t) = (1 - abs(mu)) ./ abs(mu); end
end
if sbug
    [Le1, Le2] = idd_demap(Z, sqrt(s2f) * ones(K, T), zeros(K, T), zeros(K, T), A, Bm);
else
    [Le1, Le2] = idd_demap(Z, max(V, 1e-9), La1, La2, A, Bm);
end
end
