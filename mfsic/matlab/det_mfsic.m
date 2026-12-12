function [s, trig] = det_mfsic(r, H, s2, A, M, dth, sac, unbias)
% MF-SIC with decreasing-column-norm ordering. M = 1 -> conventional MMSE-SIC.
[~, perm] = sort(sum(abs(H).^2, 1), 'descend');
Ho = H(:, perm);
[W, g] = mmse_filters(Ho, s2);
[so, t] = mfsic_core(r, Ho, W, g, A, M, dth, sac, unbias);
s = zeros(size(so)); s(perm) = so;
trig = t;   % per detection layer
end
