function [Le, nmul] = glsic_llr(y, P, A, bits, X, met, La, clip)
% Max-log list LLRs for GL-SIC, any constellation with bit labels `bits` (Ca x B).
% Candidate set = GL-SIC list X (metrics met) + all single-bit flips of the best
% candidate (one counter-hypothesis per bit).  L = log P(b=0)/P(b=1).
%   y   : P.Qh * r;  P : glsic_prep;  X, met : from glsic.m (layer order)
%   La  : K x B a-priori LLRs (zeros in iteration 1);  clip : |Le| limit (default 20)
%   Le  : K x B extrinsic LLRs (layer order)
% Metric of a candidate x:  met(x)/s2 - sum_{k,i} (1 - 2 b_{k,i}(x)) La_{k,i} / 2.
if nargin < 8, clip = 20; end
[K, C] = size(X); [Ca, B] = size(bits);
if nargin < 7 || isempty(La), La = zeros(K, B); end
idx = sym_index(X, A);
dm = met / P.s2 + prior(idx);
[~, ib] = min(dm); ix = idx(:, ib);
% single-bit flips of the best candidate
pw = 2.^(B-1:-1:0);
lab = bits * pw.';                                   % label value of each symbol
inv = zeros(2^B, 1); inv(lab + 1) = 1:Ca;
Xf = repmat(X(:, ib), 1, K * B); If = repmat(ix, 1, K * B);
for k = 1:K
    for i = 1:B
        c = (k - 1) * B + i;
        If(k, c) = inv(bitxor(lab(ix(k)), pw(i)) + 1);
        Xf(k, c) = A(If(k, c));
    end
end
E = y - P.L * Xf;
mf = (sum(abs(E).^2, 1) - P.s2 * sum(abs(Xf).^2, 1)) / P.s2 + prior(If);
nmul = K * B * (2 * K * (K + 1) + 4 * K + 2);
idx = [idx, If]; dm = [dm, mf];
Le = zeros(K, B);
for k = 1:K
    bk = bits(idx(k, :), :);                         % C' x B
    for i = 1:B
        % extrinsic: remove the candidate's own a-priori term of bit (k,i)
        d = dm + (1 - 2 * bk(:, i).') * La(k, i) / 2;
        m1 = min(d(bk(:, i) == 1)); m0 = min(d(bk(:, i) == 0));
        Le(k, i) = m1 - m0;                          % inf when one side is empty -> clipped
    end
end
Le = max(min(Le, clip), -clip);

    function p = prior(I)
        p = zeros(1, size(I, 2));
        for kk = 1:K
            p = p - ((1 - 2 * bits(I(kk, :), :)) * La(kk, :).').' / 2;
        end
    end
end

function idx = sym_index(X, A)
[~, idx] = min(abs(reshape(X, [], 1) - A.'), [], 2);
idx = reshape(idx, size(X));
end
