function s = det_mbmfsic(r, H, s2, A, M, dth, codebook)
% Multi-branch MF-SIC. ASSUMPTION: pattern p = fliplr(perms(1:K)(p,:)), applied on top
% of the column-norm order, so p = 1 is the plain SIC order.
K = size(H, 2);
[~, base] = sort(sum(abs(H).^2, 1), 'descend');
P = perms(1:K);
best = inf; s = zeros(K, 1);
for p = codebook(codebook <= size(P, 1))
    perm = base(fliplr(P(p, :)));
    Ho = H(:, perm);
    [W, g] = mmse_filters(Ho, s2);
    so = mfsic_core(r, Ho, W, g, A, M, dth, 'dist', false);
    J = sum(abs(r - Ho * so).^2);
    if J < best, best = J; s(perm) = so; end
end
end
