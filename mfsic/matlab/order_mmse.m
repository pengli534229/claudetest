function perm = order_mmse(H, s2, mode, nf)
% Detection ordering on the MMSE-extended channel [H; sqrt(s2) I] (perm(1) detected
% first, i.e. layer 1 of glsic_prep).
%   mode 'blast': MMSE V-BLAST - at every step the remaining column with the smallest
%                 MMSE error variance (strongest) is detected first.
%   mode 'fsd'  : FSD ordering (Barbero & Thompson, IEEE TVT 2008) - the first nf
%                 levels (fully expanded) take the weakest remaining column (largest error
%                 variance), the remaining levels the strongest.
%   mode 'norm' : decreasing column norm (paper MF-SIC).
% Cost (not counted per vector): K inversions of shrinking Gram matrices per channel.
if nargin < 4, nf = 0; end
[~, K] = size(H);
if strcmp(mode, 'norm')
    [~, perm] = sort(sum(abs(H).^2, 1), 'descend'); return
end
rem = 1:K; perm = zeros(1, K);
for l = 1:K
    Hr = H(:, rem);
    ev = real(diag(inv(Hr' * Hr + s2 * eye(numel(rem)))));
    if strcmp(mode, 'fsd') && l <= nf, [~, i] = max(ev); else, [~, i] = min(ev); end
    perm(l) = rem(i); rem(i) = [];
end
end
