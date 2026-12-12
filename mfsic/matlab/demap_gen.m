function Le = demap_gen(z, v, La, A, bits, clip)
% Exact log-MAP extrinsic demapper, any constellation.  z = x + e, e ~ CN(0, v).
%   z, v : K x 1;  La : K x B a-priori LLRs;  A : Ca x 1;  bits : Ca x B labels
%   Le   : K x B extrinsic LLRs, L = log P(b=0)/P(b=1), clipped to +-clip (default 50)
% Bit i's LLR uses the a-priori LLRs of the other bits of the same symbol only
% (same convention as idd_demap.m).
if nargin < 6, clip = 50; end
[Ca, B] = size(bits); K = numel(z);
if isempty(La), La = zeros(K, B); end
D = -abs(z - A.').^2 ./ v + (La * (1 - 2 * bits).') / 2;      % K x Ca
Le = zeros(K, B);
for i = 1:B
    Le(:, i) = idd_lse(D(:, bits(:, i) == 0), 2) - idd_lse(D(:, bits(:, i) == 1), 2) - La(:, i);
end
Le = max(min(Le, clip), -clip);
end
