function s = det_lmmse(r, H, s2, A)
K = size(H, 2);
G = H'*H + s2*eye(K);
x = G \ (H'*r);
bias = real(diag(G \ (H'*H)));
z = x ./ bias;
[~, i] = min(abs(z - A.'), [], 2); s = A(i);
end
