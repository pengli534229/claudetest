% Decisive hard-output benchmark: GL-SIC vs K-best and FSD (uncoded, total-power SNR
% s2 = K/(log2 C * Eb/N0), i.i.d. Rayleigh, new channel per vector).  Common random
% numbers: every detector sees the same vectors at an operating point.
% Complexity: real multiplications per vector (glsic.m counting rules), preprocessing
% (QR / ordering) excluded and reported separately as mul_prep.
% env: MF_WORKERS (6), HO_VMAX (2e5), HO_MINERR (300), HO_TAG
nw = str2double(getenv('MF_WORKERS')); if isnan(nw), nw = 6; end
VMAX = str2double(getenv('HO_VMAX')); if isnan(VMAX), VMAX = 2e5; end
MINERR = str2double(getenv('HO_MINERR')); if isnan(MINERR), MINERR = 300; end
tag = getenv('HO_TAG'); if isempty(tag), tag = 'hardout'; end
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
%        mod      N  K  M  Eb/N0       full-diversity FSD nf
cfgs = {'16qam',  8, 8, 8, [16 20 24], 2;
        'qpsk',   8, 8, 4, [8 12 16],  2;
        'qpsk',   4, 4, 4, [12 16 20], 1};
mk = @(name, type, ord, par) struct('name', name, 'type', type, 'ord', ord, 'par', par);
jobs = struct('mod', {}, 'N', {}, 'K', {}, 'M', {}, 'ebn0', {}, 'det', {});
for c = 1:size(cfgs, 1)
    [mod, N, K, M, ebs, nfd] = cfgs{c, :};
    D = [mk('SIC (MMSE-BLAST)', 'sic', 'blast', struct()), ...
         mk('GL-SIC 0.05 cap2 (norm)', 'glsic', 'norm', struct('th', 0.05, 'cap', 2)), ...
         mk('GL-SIC 0.01 cap2 (norm)', 'glsic', 'norm', struct('th', 0.01, 'cap', 2)), ...
         mk('GL-SIC 0.01 (norm)', 'glsic', 'norm', struct('th', 0.01, 'cap', inf)), ...
         mk('GL-SIC 0.05 cap2 (BLAST)', 'glsic', 'blast', struct('th', 0.05, 'cap', 2)), ...
         mk('GL-SIC 0.01 cap2 (BLAST)', 'glsic', 'blast', struct('th', 0.01, 'cap', 2)), ...
         mk('GL-SIC 0.01 (BLAST)', 'glsic', 'blast', struct('th', 0.01, 'cap', inf)), ...
         mk('K-best 4', 'kbest', 'blast', struct('Kb', 4)), ...
         mk('K-best 8', 'kbest', 'blast', struct('Kb', 8)), ...
         mk('K-best 16', 'kbest', 'blast', struct('Kb', 16)), ...
         mk('K-best 32', 'kbest', 'blast', struct('Kb', 32)), ...
         mk('K-best 64', 'kbest', 'blast', struct('Kb', 64)), ...
         mk('FSD nf=1', 'fsd', 'fsd', struct('nf', 1))];
    if nfd > 1, D = [D, mk(sprintf('FSD nf=%d', nfd), 'fsd', 'fsd', struct('nf', nfd))]; end %#ok<AGROW>
    if K == 4, D = [D, mk('ML', 'ml', 'none', struct())]; %#ok<AGROW>
    else, D = [D, mk('K-best 256 (near-ML ref.)', 'kbest', 'blast', struct('Kb', 256))]; end %#ok<AGROW>
    for eb = ebs
        for d = 1:numel(D)
            jobs(end+1) = struct('mod', mod, 'N', N, 'K', K, 'M', M, 'ebn0', eb, 'det', D(d)); %#ok<SAGROW>
        end
    end
end
nj = numel(jobs); fprintf('%d jobs on %d workers\n', nj, nw); res = cell(nj, 1); t0 = tic;
parfor j = 1:nj
    J = jobs(j); Dj = J.det; [A, bits] = mf_const(J.mod); C = numel(A); bps = log2(C);
    N = J.N; K = J.K; s2 = K / (bps * 10^(J.ebn0 / 10));
    rs = RandStream('mt19937ar', 'Seed', 52000 + 100 * J.ebn0 + 10 * K + C);   % common per point
    Sall = []; if strcmp(Dj.type, 'ml'), Sall = A(dec2base(0:C^K-1, C, K) - '0' + 1).'; end
    ne = 0; nv = 0; msum = 0; mmax = 0; nt = 0; tic0 = tic;
    while ne < MINERR && nv < VMAX
        for it = 1:500
            H = (randn(rs, N, K) + 1j * randn(rs, N, K)) / sqrt(2);
            idx = randi(rs, C, K, 1);
            r = H * A(idx) + sqrt(s2 / 2) * (randn(rs, N, 1) + 1j * randn(rs, N, 1));
            nm = 0;
            if strcmp(Dj.type, 'ml')
                xh = det_ml(r, H, Sall);
            else
                nf = 0; if strcmp(Dj.type, 'fsd'), nf = Dj.par.nf; end
                pm = order_mmse(H, s2, Dj.ord, nf); P = glsic_prep(H(:, pm), s2);
                switch Dj.type
                    case 'sic',   [so, ~, ~, ~, nm] = glsic(r, P, A, 1, inf, 'post');
                    case 'glsic', [so, ~, ~, tr, nm] = glsic(r, P, A, J.M, Dj.par.th, 'post', [], Dj.par.cap); nt = nt + sum(tr);
                    case 'kbest', [~, so, nm] = det_kbest(r, P, A, bits, [], Dj.par.Kb);
                    case 'fsd',   [so, nm] = det_fsd(r, P, A, nf);
                end
                xh = zeros(K, 1); xh(pm) = so;
            end
            [~, ih] = min(abs(xh - A.'), [], 2);
            ne = ne + sum(sum(bits(idx, :) ~= bits(ih, :))); nv = nv + 1;
            msum = msum + nm; mmax = max(mmax, nm);
        end
    end
    o = struct('mod', J.mod, 'N', N, 'K', K, 'ebn0', J.ebn0, 'det', Dj.name, 'ber', ne / (nv * K * bps), ...
        'nerr', ne, 'nvec', nv, 'mf_frac', nt / (nv * K), 'mul_mean', msum / nv, 'mul_max', mmax, ...
        'mul_prep', round(8 * K^2 * (N + K - K / 3)), 'sec', toc(tic0));
    res{j} = o;
end
R = [res{:}]; fprintf('total %.0f s\n', toc(t0));
fid = fopen(['results_' tag '.json'], 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
