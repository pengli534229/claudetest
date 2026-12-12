function P = glsic_prep(Ho, s2)
% Per-channel preprocessing for the QR-domain gated list SIC (GL-SIC).
% Ho : N x K channel, columns already in detection order (layer 1 first).
% MMSE-extended QR of [Ho J; sqrt(s2) I] (J = column reversal), re-indexed so that
% the triangular factor is LOWER triangular in layer order:
%   y = P.Qh * r,   z_k = (y_k - L(k,1:k-1) b(1:k-1)) / L(k,k)
% z_k equals the (biased) MMSE-SIC filter output w_k^H r_k of mmse_filters.m, and
%   ||r - Ho b||^2 = ||y - L b||^2 - s2 ||b||^2 + const(r)            (exact)
% g_k = w_k^H h_k = 1 - s2 / L(k,k)^2  (MMSE error variance of layer k = s2/L(k,k)^2).
% Cost: one QR of an (N+K) x K matrix per channel (amortised over the frame).
[N, K] = size(Ho);
[Q, R] = qr([Ho(:, K:-1:1); sqrt(s2) * eye(K)], 0);
ph = exp(-1j * angle(diag(R)));               % make diag(R) real positive
R = ph .* R; Q = Q .* ph.';
P.L = R(K:-1:1, K:-1:1);                      % lower triangular, layer order
P.Qh = Q(1:N, K:-1:1)';                       % K x N
P.d = real(diag(P.L));
P.g = 1 - s2 ./ P.d.^2;
P.s2 = s2; P.N = N; P.K = K;
end
