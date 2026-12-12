tr = poly2trellis(3, [7 5]); rng(3); K = 4; m = randi([0 1], K, 498); c = zeros(K, 1000);
for k = 1:K, c(k, :) = convenc([m(k, :) 0 0], tr); end
sg = 1.0; y = (1 - 2*c) + sg * randn(size(c)); Lc = 2 * y / sg^2;     % proper LLRs, log P0/P1
[Lx, Lu] = idd_bcjr(Lc, tr, 498);
dec = comm.APPDecoder('TrellisStructure', tr, 'Algorithm', 'True APP', 'TerminationMethod', 'Terminated');
mx = 0; mxc = 0;
for k = 1:K
    [Lum, Lcm] = dec(zeros(500, 1), -Lc(k, :).');     % MATLAB APP decoder: LLR = log P1/P0
    Lum = -Lum(1:498).'; Lcm = -Lcm.';
    mx = max(mx, max(abs(Lum - Lu(k, :)))); mxc = max(mxc, max(abs(Lcm - Lx(k, :))));
    reset(dec);
end
fprintf('max |info LLR diff| %.2e   max |coded extrinsic diff| %.2e\n', mx, mxc);
fprintf('decoded BER %.2e (uncoded %.2e)\n', mean((Lu(:) < 0) ~= m(:)), mean((Lc(:) < 0) ~= c(:)));
