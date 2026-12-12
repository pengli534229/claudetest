% Reproduce paper Fig. 3: 16-QAM, 4 users, N_R = 4, BER vs Eb/N0 (total-power definition),
% plus fixes: unbiased slicer and posterior SAC.
nw = str2double(getenv('MF_WORKERS')); if isnan(nw), nw = 8; end
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
[A, bits] = mf_const('16qam'); C = numel(A); bps = log2(C);
N = 4; K = 4; snrs = 5:2:13;
% name, M, dth, sac, unbias, codebook (empty = single branch, 'ML')
D = {'SIC',                            1, inf,  'dist', false, [];
     'MF-SIC M=8 dth=0.05',            8, 0.05, 'dist', false, [];
     'MF-SIC M=8 dth=0.2',             8, 0.2,  'dist', false, [];
     'MF-SIC M=2 dth=0.15',            2, 0.15, 'dist', false, [];
     'MF-SIC M=4 dth=0.15',            4, 0.15, 'dist', false, [];
     'MF-SIC M=8 dth=0.15',            8, 0.15, 'dist', false, [];
     'MB-MF-SIC M=8 dth=0.15 L=2',     8, 0.15, 'dist', false, [1 2];
     'MB-MF-SIC M=8 dth=0.15 L=6',     8, 0.15, 'dist', false, 1:6;
     'ML',                             0, 0,    '',     false, [];
     'SIC [unbiased slicer]',          1, inf,  'dist', true,  [];
     'MF-SIC M=8 dth=0.15 [unbiased slicer]', 8, 0.15, 'dist', true, [];
     'MF-SIC M=8 [unbiased + posterior SAC 0.05]', 8, 0.05, 'post', true, []};
[di, si] = ndgrid(1:size(D, 1), 1:numel(snrs)); di = di(:); si = si(:);
nj = numel(di); ber = zeros(nj, 1); nerr = ber; nbit = ber; frac = ber;
Sall = zeros(K, C^K); for i = 0:C^K-1, d = i; for k = K:-1:1, Sall(k, i+1) = A(mod(d, C) + 1); d = floor(d / C); end, end
tic
parfor j = 1:nj
    rs = RandStream('mt19937ar', 'Seed', 9000 + j);
    row = D(di(j), :); eb = snrs(si(j));
    s2 = K / (bps * 10^(eb/10));
    ne = 0; nb = 0; nt = 0; nl = 0;
    maxb = 1e7; if strcmp(row{1}, 'ML'), maxb = 3e6; end
    q = str2double(getenv('MF_MAXB')); if ~isnan(q), maxb = min(maxb, q); end
    while ne < 1000 && nb < maxb
        for it = 1:200
            H = (randn(rs, N, K) + 1j*randn(rs, N, K)) / sqrt(2);
            idx = randi(rs, C, K, 1); x = A(idx);
            r = H*x + sqrt(s2/2) * (randn(rs, N, 1) + 1j*randn(rs, N, 1));
            if strcmp(row{1}, 'ML')
                xh = det_ml(r, H, Sall);
            elseif ~isempty(row{6})
                xh = det_mbmfsic(r, H, s2, A, row{2}, row{3}, row{6});
            else
                [xh, t] = det_mfsic(r, H, s2, A, row{2}, row{3}, row{4}, row{5});
                nt = nt + sum(t); nl = nl + K;
            end
            [~, ih] = min(abs(xh - A.'), [], 2);
            ne = ne + sum(sum(bits(idx, :) ~= bits(ih, :)));
            nb = nb + K * bps;
        end
    end
    ber(j) = ne / nb; nerr(j) = ne; nbit(j) = nb; if nl, frac(j) = nt / nl; end
end
fprintf('total %.0f s\n', toc);
T = table(D(di, 1), snrs(si).', ber, nerr, nbit, frac, 'VariableNames', {'det', 'ebn0', 'ber', 'nerr', 'nbits', 'mf_frac'});
disp(T);
save('results_qam16.mat', 'T'); writetable(T, 'results_qam16.csv');
fid = fopen('results_qam16.json', 'w'); fprintf(fid, '%s', jsonencode(T)); fclose(fid);
f = figure('Visible', 'off', 'Position', [100 100 640 480]);
for d = 1:9
    sel = strcmp(T.det, D{d, 1});
    semilogy(T.ebn0(sel), max(T.ber(sel), 1e-7), '-o', 'LineWidth', 1.1); hold on;
end
grid on; xlabel('E_b/N_0 (dB)'); ylabel('Average BER'); title('16-QAM, K = N_R = 4');
legend(D(1:9, 1), 'Location', 'southwest'); exportgraphics(f, 'fig_qam16.png', 'Resolution', 130);
