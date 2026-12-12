function [Le, s, nmul] = det_kbest(r, P, A, bits, La, Kb, clip)
% Soft-output K-best (breadth-first) on the MMSE-extended QR of glsic_prep, exact
% ML metric ||r - Ho x||^2 = ||y - L x||^2 - s2||x||^2 + const, layer order.
%   P : glsic_prep(Ho, s2);  La : K x B a-priori LLRs (layer order, [] = 0)
%   Kb : survivors per layer (Ca^K -> exhaustive max-log APP);  clip : LLR clip (8)
% Outputs (layer order): Le K x B extrinsic max-log LLRs, s best candidate,
%   nmul real multiplications per vector (QR preprocessing excluded).
% Metric scaled by 1/s2 with a-priori term -sum (1 - 2b) La / 2 (as glsic_llr).
if nargin < 7, clip = 8; end
K = P.K; L = P.L; [Ca, B] = size(bits);
if isempty(La), La = zeros(K, B); end
y = P.Qh * r; nmul = 4 * P.N * K;
pa = -(La * (1 - 2 * bits).') / 2;                    % K x Ca prior cost per symbol
I = zeros(0, 1); ped = 0;                             % survivors: symbol indices (k-1) x S
for k = 1:K
    S = size(I, 2);
    if k > 1, intf = L(k, 1:k-1) * reshape(A(I), size(I)); else, intf = zeros(1, S); end
    e = (y(k) - intf).' - L(k, k) * A.';               % S x Ca
    inc = (abs(e).^2 - P.s2 * abs(A.').^2) / P.s2 + pa(k, :);
    nmul = nmul + S * (4 * (k - 1) + 4 * Ca);
    cm = ped.' + inc;                                 % S x Ca
    [ps, o] = sort(cm(:)); n = min(Kb, numel(ps));
    o = o(1:n); [is, ia] = ind2sub([S, Ca], o);
    I = [I(:, is); ia.']; ped = ps(1:n).';
end
Le = zeros(K, B);
for k = 1:K
    bk = bits(I(k, :), :);
    for i = 1:B
        d = ped + (1 - 2 * bk(:, i).') * La(k, i) / 2;  % remove own prior (extrinsic)
        m1 = min(d(bk(:, i) == 1)); m0 = min(d(bk(:, i) == 0));
        if isempty(m1), m1 = inf; end
        if isempty(m0), m0 = inf; end
        Le(k, i) = m1 - m0;
    end
end
Le = max(min(Le, clip), -clip);
s = A(I(:, 1));
end
