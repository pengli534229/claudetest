tr = poly2trellis(3, [7 5]); m = randi([0 1], 3, 498); c = zeros(3, 1000);
for k = 1:3, c(k, :) = convenc([m(k, :) 0 0], tr); end
[Lx, Lu] = idd_bcjr(8 * (1 - 2 * c), tr, 498); fprintf('bcjr noiseless errors %d\n', sum(sum((Lu < 0) ~= m)));
Lc = 1.0 * (1 - 2 * c) + 1.5 * randn(size(c)); tic; [Lx, Lu] = idd_bcjr(Lc, tr, 498); tb = toc;
fprintf('bcjr noisy: uncoded err %d, decoded err %d, %.1f ms\n', sum(sum((Lc < 0) ~= c)), sum(sum((Lu < 0) ~= m)), 1e3*tb);
% consistency: extrinsic + channel = APP of coded bits; APP hard decision must be a codeword-consistent re-encoding
app = Lx + Lc; ce = zeros(3,1000); for k = 1:3, ce(k,:) = convenc([double(Lu(k,:) < 0) 0 0], tr); end
fprintf('coded APP vs re-encoded decisions mismatch %d\n', sum(sum((app < 0) ~= ce)));
V = idd_variants();
for E = [-2 1]
    s2 = 1 / (0.996 * 10^(E/10)); rs = RandStream('mt19937ar', 'Seed', 7);
    tic; err = 0; ntr = 0; F = 8;
    for f = 1:F, q = idd_frame(rs, s2, 4, V); err = err + q.err; ntr = ntr + q.trig; end
    fprintf('Eb/N0 %d dB: %.2f s/frame\n', E, toc / F);
    for v = 1:numel(V), fprintf('  %-28s %s  MF %.1f%%\n', V(v).name, sprintf('%.2e ', err(v, :) / (F * 8 * 498)), 100 * ntr(v) / (F * 4000)); end
end
profile on; q = idd_frame(rs, s2, 4, V); profile off; s = profile('info');
[~, o] = sort([s.FunctionTable.TotalTime], 'descend');
for i = o(1:8), fprintf('%-30s %.2f s\n', s.FunctionTable(i).FunctionName, s.FunctionTable(i).TotalTime); end
