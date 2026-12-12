function [s, nmul] = det_fsd(r, P, A, nf)
% Fixed-complexity sphere decoder (Barbero & Thompson 2008), MMSE-extended QR form.
% P = glsic_prep(Ho, s2) with Ho in FSD order (order_mmse(...,'fsd',nf)).
% Layers 1..nf: full expansion (all Ca^nf partial paths); layers nf+1..K: one SIC branch
% per path (back-substitution + slicing); best path by ||y - Lx||^2 - s2||x||^2.
% nf = K gives exhaustive ML.  nmul: real multiplications (same rules as glsic.m),
% data-independent.  Output s in layer order.
K = P.K; L = P.L; Ca = numel(A);
y = P.Qh * r; nmul = 4 * P.N * K;
I = zeros(0, 1);                                     % full-expansion prefixes (index)
for l = 1:nf
    S = size(I, 2);
    I = [repelem(I, 1, Ca); repmat(1:Ca, 1, S)];
    nmul = nmul + S * (4 * (l - 1)) + S * Ca * 4;
end
np = max(size(I, 2), 1); X = zeros(K, np);
for p = 1:np
    b = zeros(K, 1);
    if nf > 0, b(1:nf) = A(I(:, p)); end
    for q = nf+1:K
        zq = (y(q) - L(q, 1:q-1) * b(1:q-1)) / P.d(q);
        [~, iq] = min(abs(zq - A).^2); b(q) = A(iq);
        nmul = nmul + 4 * (q - 1) + 2 + 2 * Ca;
    end
    X(:, p) = b;
end
met = sum(abs(y - L * X).^2, 1) - P.s2 * sum(abs(X).^2, 1);
nmul = nmul + np * (2 * K * (K + 1) + 4 * K + 1);
[~, ib] = min(met); s = X(:, ib);
end
