% Run the ORIGINAL 2011 detector code (folder ../orig, unmodified) side by side with the
% corrected implementation on identical channel/noise samples (common random numbers).
%  orig MFSIC        : MFSIC.m as found (candidate pool rows of earlier MF layers are not
%                      updated with the selected symbol)
%  fixed MFSIC       : mfsic_core.m (same filters, same SAC, pool row = selected symbol)
%  orig MBMFSIC      : MBMFSIC.m + filter_mmse.m as found (filter_mmse returns ZF vectors;
%                      pool(i,:) = s_hat(i) reads branch 1 for every branch)
%  orig MBMFSIC+MMSE : MBMFSIC.m as found but fed MMSE nulling vectors
%  fixed MB-MF-SIC   : det_mbmfsic.m (MMSE, per-branch decisions)
addpath(fullfile(pwd, '..', 'orig'));
nw = str2double(getenv('MF_WORKERS')); if isnan(nw), nw = 4; end
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
[A, bits] = mf_const('qpsk'); C = numel(A); bps = 2; N = 4;
cfg = [4 8; 4 12; 4 16; 5 12; 6 12];          % [K, Eb/N0]
names = {'orig MFSIC', 'fixed MFSIC', 'orig MBMFSIC (ZF filters)', 'orig MBMFSIC + MMSE filters', 'fixed MB-MF-SIC'};
nv = str2double(getenv('MF_NVEC')); if isnan(nv), nv = 1e5; end
E = zeros(size(cfg, 1), numel(names)); DIFF = zeros(size(cfg, 1), 2); NB = zeros(size(cfg, 1), 1);
parfor c = 1:size(cfg, 1)
    warning('off', 'all');
    K = cfg(c, 1); eb = cfg(c, 2);
    s2 = K / (bps * 10^(eb/10)); snr_db = 10*log10(K / s2);   % filter_mmse: s2 = nTx/10^(snr/10)
    rs = RandStream('mt19937ar', 'Seed', 777 + c);
    [ind, L, V] = init_MB(K);
    e = zeros(1, numel(names)); dmf = 0; dmb = 0;
    for v = 1:nv
        H = (randn(rs, N, K) + 1j*randn(rs, N, K)) / sqrt(2);
        idx = randi(rs, C, K, 1); x = A(idx);
        r = H*x + sqrt(s2/2) * (randn(rs, N, 1) + 1j*randn(rs, N, 1));
        [~, perm] = sort(sum(abs(H).^2, 1), 'descend'); Ho = H(:, perm); xo = x(perm); io = idx(perm);
        out = cell(1, numel(names));
        out{1} = MFSIC(r, Ho, sqrt(s2), 1, 4, 0.5, A);
        [W, g] = mmse_filters(Ho, s2);
        out{2} = mfsic_core(r, Ho, W, g, A, 4, 0.5, 'dist', false);
        [Hm, Ws] = filter_mmse(Ho, snr_db, V, L, ind);
        out{3} = MBMFSIC(Hm, Ws, r, Ho, 4, 0.5, V, L, ind, A);
        for l = 1:L, Ws(:, :, l) = mmse_filters(Hm(:, :, l), s2); end
        out{4} = MBMFSIC(Hm, Ws, r, Ho, 4, 0.5, V, L, ind, A);
        out{5} = det_mbmfsic(r, Ho, s2, A, 4, 0.5, ind);
        for d = 1:numel(names)
            [~, ih] = min(abs(out{d}(:) - A.'), [], 2);
            e(d) = e(d) + sum(sum(bits(io, :) ~= bits(ih, :)));
        end
        dmf = dmf + any(abs(out{1}(:) - out{2}(:)) > 1e-9);
        dmb = dmb + any(abs(out{4}(:) - out{5}(:)) > 1e-9);
    end
    E(c, :) = e; DIFF(c, :) = [dmf dmb] / nv; NB(c) = nv * K * bps;
end
for c = 1:size(cfg, 1)
    fprintf('\nK=%d, Eb/N0=%g dB (%g bits)\n', cfg(c, 1), cfg(c, 2), NB(c));
    for d = 1:numel(names), fprintf('  %-30s BER=%.3e  (%d errors)\n', names{d}, E(c, d) / NB(c), E(c, d)); end
    fprintf('  vectors where orig MFSIC ~= fixed MFSIC        : %.3f %%\n', 100 * DIFF(c, 1));
    fprintf('  vectors where orig MBMFSIC+MMSE ~= fixed MB     : %.3f %%\n', 100 * DIFF(c, 2));
end
save('results_orig.mat', 'cfg', 'names', 'E', 'DIFF', 'NB');
