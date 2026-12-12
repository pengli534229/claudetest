function w = glsic_wc(N, K, Ca, M, cap, usep, sac)
% Worst-case real multiplications per vector of glsic.m (same counting rules), for
% at most `cap` triggered layers.  The cost of a trigger falls with the layer index,
% so the worst case triggers layers 1..min(cap, K).  usep: prior given; sac: 'post'|'dist'.
% glsic_llr adds a fixed K*B*(2K(K+1)+4K+2), B = log2(Ca).
if nargin < 6, usep = false; end
if nargin < 7, sac = 'post'; end
met = 2 * K * (K + 1) + 4 * K + 1;
if usep, sg = 5 * Ca + 2; sq = 5 * Ca + 2;           % gate / completion scoring
else, sg = 2 * Ca + strcmp(sac, 'post') * (3 * Ca + 2); sq = 2 * Ca; end
w = 4 * N * K + met + usep * met;                    % y, final metric, prior vector
for k = 1:K, w = w + 4 * (k - 1) + 2 + sg; end        % SIC pass with gate
for k = 1:min(cap, K)
    comp = 0; for q = k+1:K, comp = comp + 4 * (q - 1) + 2 + sq; end
    w = w + M * (comp + met);
end
end
