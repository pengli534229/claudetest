% Trigger cap sweep: BER, mean / max real multiplications and the analytic worst case
% (glsic_wc) for GL-SIC with at most `cap` MF layers per vector.  Uncoded, total-power
% SNR, column-norm ordering (as run_glsic_uncoded.m).
% env: MF_WORKERS (4), GU_VMAX (2e5), GU_MINERR (300)
nw = str2double(getenv('MF_WORKERS')); if isnan(nw), nw = 4; end
VMAX = str2double(getenv('GU_VMAX')); if isnan(VMAX), VMAX = 2e5; end
MINERR = str2double(getenv('GU_MINERR')); if isnan(MINERR), MINERR = 300; end
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
%        mod     N  K  M  Eb/N0     thresholds
cfgs = {'qpsk',  4, 4, 4, [12 16], [0.05 0.01];
        'qpsk',  8, 8, 4, [8 12],  [0.05 0.01];
        '16qam', 8, 8, 8, [16 20], [0.05 0.01]};
caps = [0 1 2 3 inf];
jobs = struct('mod', {}, 'N', {}, 'K', {}, 'M', {}, 'ebn0', {}, 'th', {}, 'cap', {});
for c = 1:size(cfgs, 1)
    [mod, N, K, M, ebs, ths] = cfgs{c, :};
    for eb = ebs, for th = ths, for cap = caps
        jobs(end+1) = struct('mod', mod, 'N', N, 'K', K, 'M', M, 'ebn0', eb, 'th', th, 'cap', cap); %#ok<SAGROW>
    end, end, end
end
nj = numel(jobs); res = cell(nj, 1); t0 = tic;
parfor j = 1:nj
    J = jobs(j); [A, bits] = mf_const(J.mod); C = numel(A); bps = log2(C);
    N = J.N; K = J.K; s2 = K / (bps * 10^(J.ebn0 / 10));
    rs = RandStream('mt19937ar', 'Seed', 91000 + 100 * J.ebn0 + 10 * J.K + round(100 * J.th));  % same vectors for every cap
    ne = 0; nv = 0; nt = 0; nsk = 0; msum = 0; mmax = 0; vskip = 0;
    while ne < MINERR && nv < VMAX
        for it = 1:1000
            H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
            idx = randi(rs, C, K, 1);
            r = H * A(idx) + sqrt(s2 / 2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
            [~, ord] = sort(sum(abs(H).^2, 1), 'descend'); P = glsic_prep(H(:, ord), s2);
            [so, ~, ~, tr, nm, sk] = glsic(r, P, A, J.M, J.th, 'post', [], J.cap);
            xh = zeros(K, 1); xh(ord) = so;
            [~, ih] = min(abs(xh - A.'), [], 2);
            ne = ne + sum(sum(bits(idx, :) ~= bits(ih, :))); nv = nv + 1;
            nt = nt + sum(tr); nsk = nsk + sk; vskip = vskip + (sk > 0);
            msum = msum + nm; mmax = max(mmax, nm);
        end
    end
    o = J; o.ber = ne / (nv * K * bps); o.nerr = ne; o.nvec = nv;
    o.mf_frac = nt / (nv * K); o.skip_frac = nsk / (nv * K); o.vec_skipped = vskip / nv;
    o.mul_mean = msum / nv; o.mul_max = mmax;
    o.mul_wc = glsic_wc(N, K, C, J.M, J.cap, false, 'post');
    o.mul_sic = glsic_wc(N, K, C, 1, 0, false, 'post');
    res{j} = o;
end
R = [res{:}]; fprintf('total %.0f s\n', toc(t0));
T = struct2table(R);
disp(T(:, {'mod','N','K','ebn0','th','cap','ber','nerr','mf_frac','vec_skipped','mul_mean','mul_max','mul_wc','mul_sic'}));
fid = fopen('results_glsic_cap.json', 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
