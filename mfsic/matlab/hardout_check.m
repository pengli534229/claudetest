% Checks for the hard-output benchmark: FSD with nf = K equals exhaustive ML, and the
% FSD / MMSE-BLAST orderings return permutations.
rs = RandStream('mt19937ar', 'Seed', 3); fail = 0;
for c = 1:2
    if c == 1, [A, ~] = mf_const('qpsk'); K = 4; N = 4; else, [A, ~] = mf_const('16qam'); K = 3; N = 3; end
    Ca = numel(A); Iall = dec2base(0:Ca^K-1, Ca, K) - '0' + 1; Iall(Iall > 10) = Iall(Iall > 10) - 7;
    Sall = A(Iall.'); nd = 0;
    for t = 1:500
        s2 = 10^(-randi(rs, [0 20]) / 10);
        H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
        r = H * A(randi(rs, Ca, K, 1)) + sqrt(s2/2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
        pm = order_mmse(H, s2, 'fsd', 1);
        if ~isequal(sort(pm), 1:K), fail = fail + 1; end
        P = glsic_prep(H(:, pm), s2); so = det_fsd(r, P, A, K);
        xh = zeros(K, 1); xh(pm) = so; xm = det_ml(r, H, Sall);
        nd = nd + any(abs(xh - xm) > 1e-9);
    end
    fprintf('FSD(nf=K) vs ML, case %d: %d / 500 differ\n', c, nd); fail = fail + (nd > 0);
end
fprintf('%d check(s) failed\n', fail);
