function out = idd_frame(rs, s2, NI, V)
% One coded frame (paper Sec. V setup): K = 8 users, N_R = 8, (7,5)_8 code, 498 info bits
% + 2 tail -> 1000 coded bits, random interleaver per user, 500 QPSK symbols per user,
% one Rayleigh channel per frame (block fading), perfect CSI.  All variants V see the
% same frame.  Constellation {1, j, -1, -j} (as in the 2010 code), Gray labelled.
K = 8; N = 8; Tinfo = 498; tr = poly2trellis(3, [7 5]);
A = exp(1j * pi/2 * (0:3)).'; Bm = [0 0; 0 1; 1 1; 1 0]; map2 = [1 2 4 3];
msg = randi(rs, [0 1], K, Tinfo); n = 2 * (Tinfo + 2); T = n / 2;
perm = zeros(K, n); ci = zeros(K, n);
for k = 1:K
    c = convenc([msg(k, :) 0 0], tr); perm(k, :) = randperm(rs, n); ci(k, :) = c(perm(k, :));
end
S = A(map2(2 * ci(:, 1:2:end) + ci(:, 2:2:end) + 1)); S = reshape(S, K, T);
H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
R = H * S + sqrt(s2/2) * (randn(rs, N, T) + 1j * randn(rs, N, T));
nv = numel(V); err = zeros(nv, NI); fe = zeros(nv, NI); trig = zeros(nv, 1);
for v = 1:nv
    if strcmp(V(v).iter1, 'su')
        n2 = sum(abs(H).^2, 1).';
        Z = S + (H' * (R - H * S)) ./ n2;
        [l1, l2] = idd_demap(Z, repmat(s2 ./ n2, 1, T), zeros(K, T), zeros(K, T), A, Bm);
        [~, ~, e, f] = dec(l1, l2); err(v, :) = e; fe(v, :) = f; continue
    end
    for it = 1:NI
        if it == 1
            if strcmp(V(v).iter1, 'sc')
                [l1, l2] = idd_sc(R, H, s2, zeros(K, T), zeros(K, T), A, Bm, V(v).bug);
            else
                [l1, l2, trig(v)] = idd_iter1(R, H, s2, A, Bm, V(v).iter1, V(v).bug);
            end
        else
            [l1, l2] = idd_sc(R, H, s2, La1, La2, A, Bm, V(v).bug);
        end
        [La1, La2, err(v, it), fe(v, it)] = dec(l1, l2);
    end
end
out = struct('err', err, 'fe', fe, 'trig', trig);

    function [La1, La2, e, f] = dec(l1, l2)
        Li = zeros(K, n); Li(:, 1:2:end) = l1; Li(:, 2:2:end) = l2;
        Lc = zeros(K, n); for kk = 1:K, Lc(kk, perm(kk, :)) = Li(kk, :); end
        [Lx, Lu] = idd_bcjr(Lc, tr, Tinfo);
        bad = (Lu < 0) ~= msg; e = sum(bad(:)); f = sum(any(bad, 2));
        Lai = zeros(K, n); for kk = 1:K, Lai(kk, :) = Lx(kk, perm(kk, :)); end
        La1 = Lai(:, 1:2:end); La2 = Lai(:, 2:2:end);
    end
end
