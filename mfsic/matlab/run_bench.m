% Scenario S1: single-pass coded benchmark, NR LDPC (BG2, rate 1/2), 8x8 16-QAM.
% Eb/N0 per user per receive antenna (no array gain), unit-energy symbols:
%   s2 = 1 / (Rc * log2(C) * Eb/N0),  Rc = Kinfo / E.
% env: MF_WORKERS (16), BN_EBN0 (MATLAB expr), BN_RHO (0), BN_FMIN (100), BN_FMAX (4000), BN_DETS,
%      BN_MINFE (100, frame errors of the reference detector, GL-SIC 0.05), BN_COH (12),
%      BN_TAG (output name suffix)
ge = @(n) str2double(getenv(n));
nw = ge('MF_WORKERS'); if isnan(nw), nw = 16; end
E = eval(getenv('BN_EBN0')); if isempty(E), E = 4:1:12; end
rho = ge('BN_RHO'); if isnan(rho), rho = 0; end
FMIN = ge('BN_FMIN'); if isnan(FMIN), FMIN = 100; end
FMAX = ge('BN_FMAX'); if isnan(FMAX), FMAX = 4000; end
MINFE = ge('BN_MINFE'); if isnan(MINFE), MINFE = 100; end
coh = ge('BN_COH'); if isnan(coh), coh = 12; end
tag = getenv('BN_TAG'); if isempty(tag), tag = sprintf('s1_rho%g', rho); end
cfg = struct('K', 8, 'N', 8, 'mod', '16qam', 'Zc', 104, 'E', 2080, 's2', nan, ...
    'rho', rho, 'coh', coh, 'maxit', 25, 'clip', 8);
mk = @(name, type, par) struct('name', name, 'type', type, 'par', par);
dets = [mk('LMMSE', 'lmmse', struct()), ...
        mk('MMSE-SIC', 'sic', struct()), ...
        mk('EP T=5', 'ep', struct('T', 5, 'beta', 0.9)), ...
        mk('EP T=5 clip8', 'ep', struct('T', 5, 'beta', 0.9, 'opts', struct('clip', 8))), ...
        mk('EP T=5 vrel0.1', 'ep', struct('T', 5, 'beta', 0.9, 'opts', struct('vrel', 0.1))), ...
        mk('EP T=5 vrel0.1 clip8', 'ep', struct('T', 5, 'beta', 0.9, 'opts', struct('vrel', 0.1, 'clip', 8))), ...
        mk('EP T=5 vrel0.3', 'ep', struct('T', 5, 'beta', 0.9, 'opts', struct('vrel', 0.3))), ...
        mk('EP T=5 vrel0.3 clip8', 'ep', struct('T', 5, 'beta', 0.9, 'opts', struct('vrel', 0.3, 'clip', 8))), ...
        mk('EP T=2', 'ep', struct('T', 2, 'beta', 0.9)), ...
        mk('K-best 16', 'kbest', struct('Kb', 16)), ...
        mk('K-best 32', 'kbest', struct('Kb', 32)), ...
        mk('K-best 64', 'kbest', struct('Kb', 64)), ...
        mk('GL-SIC 0.2', 'glsic', struct('M', 8, 'th', 0.2)), ...
        mk('GL-SIC 0.05', 'glsic', struct('M', 8, 'th', 0.05)), ...
        mk('GL-SIC 0.01', 'glsic', struct('M', 8, 'th', 0.01)), ...
        mk('GL-SIC 0.05 cap2', 'glsic', struct('M', 8, 'th', 0.05, 'cap', 2)), ...
        mk('GL-SIC 0.01 cap2', 'glsic', struct('M', 8, 'th', 0.01, 'cap', 2))];
% BN_DETS: optional ';'-separated subset of detector names.  Frames depend only on the
% seeds and the worker layout (MF_WORKERS, FPB), not on the detector set, so a subset run
% with the same workers reproduces the frames of the full run; keep 'GL-SIC 0.05' in the
% subset so the stopping rule is the same as well.
sel = getenv('BN_DETS');
if ~isempty(sel), dets = dets(ismember({dets.name}, strtrim(strsplit(sel, ';')))); end
iref = find(strcmp({dets.name}, 'GL-SIC 0.05'));
if isempty(iref), iref = 1; end
nd = numel(dets); Rc = 10 * cfg.Zc / cfg.E; bps = 4;
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
rows = struct('ebn0', {}, 'rho', {}, 'det', {}, 'ber', {}, 'nerr', {}, 'fer', {}, 'nfe', {}, 'frames', {}, ...
    'mf_frac', {}, 'mul_mean', {}, 'mul_p99', {}, 'mul_max', {});
t0 = tic; FPB = 2;
for ie = 1:numel(E)
    c = cfg; c.s2 = 1 / (Rc * bps * 10^(E(ie) / 10));
    err = zeros(nd, 1); fe = zeros(nd, 1); hist = zeros(nd, 4000); msum = zeros(nd, 1);
    mmax = zeros(nd, 1); trig = zeros(nd, 1); nvec = 0; nf = 0; rnd = 0;
    while nf < FMAX && (nf < FMIN || fe(iref) < MINFE)
        rnd = rnd + 1; outs = cell(nw, 1);
        parfor w = 1:nw
            rs = RandStream('mt19937ar', 'Seed', 1e7 * ie + 1e3 * rnd + w + round(100 * rho));
            o = [];
            for f = 1:FPB
                q = ldpc_frame(rs, c, dets);
                if isempty(o), o = q; else
                    o.err = o.err + q.err; o.fe = o.fe + q.fe; o.hist = o.hist + q.hist;
                    o.msum = o.msum + q.msum; o.mmax = max(o.mmax, q.mmax); o.trig = o.trig + q.trig;
                    o.nvec = o.nvec + q.nvec;
                end
            end
            outs{w} = o;
        end
        for w = 1:nw
            o = outs{w}; err = err + o.err; fe = fe + o.fe; hist = hist + o.hist;
            msum = msum + o.msum; mmax = max(mmax, o.mmax); trig = trig + o.trig; nvec = nvec + o.nvec;
        end
        nf = nf + nw * FPB;
        fprintf('Eb/N0 %g dB rho %g frames %d %.0fs FER: %s\n', E(ie), rho, nf, toc(t0), ...
            sprintf('%.1e ', fe / (nf * cfg.K)));
    end
    for d = 1:nd
        cs = cumsum(hist(d, :)) / sum(hist(d, :)); i99 = find(cs >= 0.99, 1);
        rows(end+1) = struct('ebn0', E(ie), 'rho', rho, 'det', dets(d).name, ...
            'ber', err(d) / (nf * cfg.K * 10 * cfg.Zc), 'nerr', err(d), ...
            'fer', fe(d) / (nf * cfg.K), 'nfe', fe(d), 'frames', nf, ...
            'mf_frac', trig(d) / (nvec * cfg.K), 'mul_mean', msum(d) / nvec, ...
            'mul_p99', min(i99 * 50, mmax(d)), 'mul_max', mmax(d)); %#ok<SAGROW>
    end
    fid = fopen(['results_bench_' tag '.json'], 'w'); fprintf(fid, '%s', jsonencode(rows)); fclose(fid);
end
fprintf('total %.0fs\n', toc(t0));
