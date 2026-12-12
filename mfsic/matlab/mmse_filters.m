function [W, g] = mmse_filters(Ho, s2)
% w_k = (Hbar_k Hbar_k^H + s2 I)^-1 h_k, Hbar_k = Ho(:,k:K); g_k = w_k^H h_k
[N, K] = size(Ho);
W = zeros(N, K); g = zeros(K, 1);
for k = 1:K
    Hb = Ho(:, k:K);
    W(:, k) = (Hb*Hb' + s2*eye(N)) \ Ho(:, k);
    g(k) = real(W(:, k)' * Ho(:, k));
end
end
