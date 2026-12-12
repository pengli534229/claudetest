% Phase 1 uncoded sweep: GL-SIC (QR-domain, posterior gate) BER vs gate threshold,
% with MF trigger rate and per-vector complexity statistics (mean / p99 / max real
% multiplications, preprocessing excluded and reported separately).
% SNR: total-power definition, s2 = K / (log2 C * Eb/N0)  (as in run_users.m).
% Ordering: decreasing column norm.  i.i.d. Rayleigh, one channel per vector.
% env: MF_WORKERS (default 8), GU_VMAX max vectors per point (1e6), GU_MINERR (500)
nw = str2double(getenv('MF_WORKERS')); if isnan(nw), nw = 8; end
VMAX = str2double(getenv('GU_VMAX')); if isnan(VMAX), VMAX = 1e6; end
MINERR = str2double(getenv('GU_MINERR')); if isnan(MINERR), MINERR = 500; end
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
%        mod      N  K  M  Eb/N0 grid    paper dist-gate threshold
cfgs = {'qpsk',   4, 4, 4, 4:4:20,  0.5;
        'qpsk',   8, 8, 4, 4:4:20,  0.5;
        '16qam',  4, 4, 8, 8:4:28,  0.15;
        '16qam',  8, 8, 8, 8:4:28,  0.15};
ths = [inf 0.5 0.2 0.05 0.01 0];             % posterior gate; inf = plain SIC, 0 = MF always
jobs = struct('mod', {}, 'N', {}, 'K', {}, 'M', {}, 'ebn0', {}, 'det', {}, 'sac', {}, 'th', {});
for c = 1:size(cfgs, 1)
    [mod, N, K, M, ebs, dth] = cfgs{c, :};
    for eb = ebs
        add = @(det, sac, th) struct('mod', mod, 'N', N, 'K', K, 'M', M, 'ebn0', eb, 'det', det, 'sac', sac, 'th', th);
        jobs(end+1) = add('LMMSE', '', nan); %#ok<SAGROW>
        for th = ths, jobs(end+1) = add('GL-SIC', 'post', th); end %#ok<SAGROW>
        jobs(end+1) = add('GL-SIC', 'dist', dth); %#ok<SAGROW>
        if strcmp(mod, 'qpsk') && K == 4, jobs(end+1) = add('ML', '', nan); end %#ok<SAGROW>
    end
end
nj = numel(jobs); fprintf('%d jobs on %d workers\n', nj, nw);
res = cell(nj, 1); t0 = tic;
parfor j = 1:nj
    J = jobs(j); [A, bits] = mf_const(J.mod); C = numel(A); bps = log2(C);
    N = J.N; K = J.K; s2 = K / (bps * 10^(J.ebn0 / 10));
    rs = RandStream('mt19937ar', 'Seed', 77000 + j);
    Sall = [];
    if strcmp(J.det, 'ML'), Sall = A(dec2base(0:C^K-1, C, K) - '0' + 1).'; end
    hb = 20; hist = zeros(1, 1e4);              % nmul histogram, bin width 20
    ne = 0; nv = 0; nt = 0; mmax = 0; msum = 0; tic0 = tic;
    while ne < MINERR && nv < VMAX
        for it = 1:1000
            H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
            idx = randi(rs, C, K, 1); x = A(idx);
            r = H * x + sqrt(s2 / 2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
            switch J.det
                case 'LMMSE', xh = det_lmmse(r, H, s2, A);
                case 'ML',    xh = det_ml(r, H, Sall);
                otherwise
                    [~, ord] = sort(sum(abs(H).^2, 1), 'descend');
                    P = glsic_prep(H(:, ord), s2);
                    Mj = J.M; if isinf(J.th), Mj = 1; end
                    [so, ~, ~, tr, nm] = glsic(r, P, A, Mj, J.th, J.sac);
                    xh = zeros(K, 1); xh(ord) = so;
                    nt = nt + sum(tr); msum = msum + nm; mmax = max(mmax, nm);
                    b = min(floor(nm / hb) + 1, numel(hist)); hist(b) = hist(b) + 1;
            end
            [~, ih] = min(abs(xh - A.'), [], 2);
            ne = ne + sum(sum(bits(idx, :) ~= bits(ih, :)));
            nv = nv + 1;
        end
    end
    o = J;
    if strcmp(J.det, 'GL-SIC')
        if isinf(J.th), o.label = 'SIC';
        elseif strcmp(J.sac, 'dist'), o.label = sprintf('MF-SIC dist %.2g (paper)', J.th);
        else, o.label = sprintf('GL-SIC post %.2g', J.th); end
    else, o.label = J.det; end
    o.ber = ne / (nv * K * bps); o.nerr = ne; o.nvec = nv;
    o.mf_frac = nt / (nv * K); o.mul_mean = msum / nv; o.mul_max = mmax;
    cs = cumsum(hist) / max(1, sum(hist)); i99 = find(cs >= 0.99, 1);
    o.mul_p99 = nan; if ~isempty(i99) && sum(hist) > 0, o.mul_p99 = min(i99 * hb, mmax); end
    % preprocessing: QR of (N+K) x K by Householder ~ 4 * 2K^2 (N+K - K/3) real mults
    o.mul_prep = round(8 * K^2 * (N + K - K / 3));
    o.sec = toc(tic0);
    res{j} = o;
end
R = [res{:}];
fprintf('total %.0f s\n', toc(t0));
T = struct2table(R); disp(T(:, {'mod','N','K','ebn0','det','sac','th','ber','nerr','mf_frac','mul_mean','mul_p99','mul_max'}));
save('results_glsic_uncoded.mat', 'T');
fid = fopen('results_glsic_uncoded.json', 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
