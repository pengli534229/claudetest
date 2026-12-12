function s = det_ml(r, H, Sall)
% exhaustive ML; Sall = K x C^K matrix of all candidate vectors
[~, i] = min(sum(abs(r - H*Sall).^2, 1));
s = Sall(:, i);
end
