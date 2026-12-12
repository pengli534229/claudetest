% Reproduce paper Fig. 2: uncoded QPSK, N_R = 4, Eb/N0 = 12 dB, BER vs number of users.
% Noise: total transmit power normalised (s2 = K/(log2 C * Eb/N0)), which reproduces the
% published levels; 'peruser' rows show the per-user Eb/N0 definition for comparison.
% Output: results_users.mat/.json/.csv and fig_users.png
nw = str2double(getenv('MF_WORKERS')); if isnan(nw), nw = 8; end
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
[A, bits] = mf_const('qpsk'); C = numel(A); bps = log2(C);
N = 4; EbN0 = 12; Ks = 3:8;
dets = {'LMMSE','SIC','MF-SIC M=2','MF-SIC M=4','MF-SIC M=4 posterior','MB-MF-SIC L=2','MB-MF-SIC L=4','ML'};
jobs = struct('K', {}, 'det', {}, 'snrdef', {});
for K = Ks
    for d = 1:numel(dets), jobs(end+1) = struct('K', K, 'det', dets{d}, 'snrdef', 'total'); end %#ok<SAGROW>
    for d = [2 4 8],       jobs(end+1) = struct('K', K, 'det', dets{d}, 'snrdef', 'peruser'); end %#ok<SAGROW>
end
nj = numel(jobs); ber = zeros(nj, 1); nerr = zeros(nj, 1); nbit = zeros(nj, 1); trig = zeros(nj, 1); sec = zeros(nj, 1);
tic
parfor j = 1:nj
    t0 = tic;
    K = jobs(j).K; dn = jobs(j).det;
    rs = RandStream('mt19937ar', 'Seed', 5000 + j);
    sc = 1; if strcmp(jobs(j).snrdef, 'total'), sc = K; end
    s2 = sc / (bps * 10^(EbN0/10));
    Sall = [];
    if strcmp(dn, 'ML'), Sall = A(dec2base(0:C^K-1, C, K) - '0' + 1).'; if isrow(Sall), Sall = Sall.'; end, end
    ne = 0; nb = 0; nt = 0; nl = 0;
    maxb = 2e7; if strcmp(dn, 'ML') && K >= 7, maxb = 3e6; end
    q = str2double(getenv('MF_MAXB')); if ~isnan(q), maxb = min(maxb, q); end
    while ne < 1000 && nb < maxb
        for it = 1:500
            H = (randn(rs, N, K) + 1j*randn(rs, N, K)) / sqrt(2);
            idx = randi(rs, C, K, 1); x = A(idx);
            r = H*x + sqrt(s2/2) * (randn(rs, N, 1) + 1j*randn(rs, N, 1));
            switch dn
                case 'LMMSE',                xh = det_lmmse(r, H, s2, A);
                case 'SIC',                  xh = det_mfsic(r, H, s2, A, 1, inf, 'dist', false);
                case 'MF-SIC M=2',           [xh, t] = det_mfsic(r, H, s2, A, 2, 0.5, 'dist', false); nt = nt + sum(t); nl = nl + K;
                case 'MF-SIC M=4',           [xh, t] = det_mfsic(r, H, s2, A, 4, 0.5, 'dist', false); nt = nt + sum(t); nl = nl + K;
                case 'MF-SIC M=4 posterior', [xh, t] = det_mfsic(r, H, s2, A, 4, 0.03, 'post', false); nt = nt + sum(t); nl = nl + K;
                case 'MB-MF-SIC L=2',        xh = det_mbmfsic(r, H, s2, A, 4, 0.5, [1 2]);
                case 'MB-MF-SIC L=4',        xh = det_mbmfsic(r, H, s2, A, 4, 0.5, [1 2 3 5]);
                case 'ML',                   xh = det_ml(r, H, Sall);
            end
            [~, ih] = min(abs(xh - A.'), [], 2);
            ne = ne + sum(sum(bits(idx, :) ~= bits(ih, :)));
            nb = nb + K * bps;
        end
    end
    ber(j) = ne / nb; nerr(j) = ne; nbit(j) = nb; sec(j) = toc(t0);
    if nl > 0, trig(j) = nt / nl; end
end
fprintf('total %.0f s\n', toc);
T = struct2table(jobs); T.ber = ber; T.nerr = nerr; T.nbits = nbit; T.mf_frac = trig; T.sec = sec;
disp(T);
save('results_users.mat', 'T');
writetable(T, 'results_users.csv');
fid = fopen('results_users.json', 'w'); fprintf(fid, '%s', jsonencode(T)); fclose(fid);
% figure in the paper's style
f = figure('Visible', 'off', 'Position', [100 100 640 480]);
mk = {'-+','-^','-o','-d','-s','--v','-v','-ko'};
for d = 1:numel(dets)
    sel = strcmp(T.det, dets{d}) & strcmp(T.snrdef, 'total');
    semilogy(T.K(sel), max(T.ber(sel), 1e-7), mk{d}, 'LineWidth', 1.2); hold on;
end
grid on; xlabel('Number of users'); ylabel('Average BER');
title('N_R = 4, E_b/N_0 = 12 dB (total-power definition)'); legend(dets, 'Location', 'southeast');
exportgraphics(f, 'fig_users.png', 'Resolution', 130);
