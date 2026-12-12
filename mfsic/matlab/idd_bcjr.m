function [Lext, Lu] = idd_bcjr(Lc, tr, Tinfo)
% Log-MAP BCJR for a terminated feed-forward rate-1/2 convolutional code (vectorised).
%   Lc    : K x 2T channel LLRs of the coded bits, L = log P(0)/P(1), code order
%   tr    : poly2trellis structure;  Tinfo : number of info bits (rest = zero tail)
%   Lext  : K x 2T extrinsic coded-bit LLRs;   Lu : K x Tinfo APP info-bit LLRs
[K, n2] = size(Lc); T = n2 / 2; S = tr.numStates;
ns = tr.nextStates + 1; out = tr.outputs;                 % S x 2 (input 0/1)
c1 = floor(out(:) / 2).'; c2 = mod(out(:), 2).';           % 1 x 2S, branch b = s + S*u
L1 = reshape(Lc(:, 1:2:end), K, 1, T); L2 = reshape(Lc(:, 2:2:end), K, 1, T);
G = 0.5 * ((1 - 2*c1) .* L1 + (1 - 2*c2) .* L2);          % K x 2S x T
G(:, S+1:2*S, Tinfo+1:end) = -inf;                        % tail: input forced to 0
from = repmat(1:S, 1, 2); to = ns(:).';                   % branch endpoints
pred = zeros(S, 2); for sp = 1:S, pred(sp, :) = find(to == sp); end   % 2 branches each
al = -inf(K, S, T+1); al(:, 1, 1) = 0;
for t = 1:T
    m = al(:, from, t) + G(:, :, t);                      % K x 2S
    a = m(:, pred(:, 1)); b = m(:, pred(:, 2)); mx = max(a, b); mx(isinf(mx)) = 0;
    nx = mx + log(exp(a - mx) + exp(b - mx));
    al(:, :, t+1) = nx - max(nx, [], 2);
end
be = -inf(K, S, T+1); be(:, 1, T+1) = 0;
for t = T:-1:1
    m = G(:, :, t) + be(:, to, t+1);                      % K x 2S
    a = m(:, 1:S); b = m(:, S+1:2*S); mx = max(a, b); mx(isinf(mx)) = 0;
    nx = mx + log(exp(a - mx) + exp(b - mx));
    be(:, :, t) = nx - max(nx, [], 2);
end
M = al(:, from, 1:T) + G + be(:, to, 2:T+1);              % K x 2S x T
d = @(mask) reshape(idd_lse(M(:, mask, :), 2), K, T);
a1 = d(c1 == 0) - d(c1 == 1); a2 = d(c2 == 0) - d(c2 == 1);
u0 = [true(1, S) false(1, S)];
Lu = d(u0) - d(~u0); Lu = Lu(:, 1:Tinfo);
Lext = zeros(K, n2);
Lext(:, 1:2:end) = a1 - reshape(L1, K, T); Lext(:, 2:2:end) = a2 - reshape(L2, K, T);
Lext = max(min(Lext, 50), -50);
end
