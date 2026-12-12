% Scenario S2: IDD benchmark on the paper's Sec. V set-up (idd_frame_s2.m), adding
% GL-SIC, EP and K-best to the corrected MMSE-PIC chain.  (GL-SIC with a channel-only
% list in every iteration, detn = 'glsic', degrades after iteration 1; detn = 'glsicp'
% uses prior-aware candidate generation.)  Same SNR convention as
% run_idd.m: Eb/N0 per user per receive antenna, s2 = 1/(R*2*Eb/N0), R = 498/1000.
% env: IDD_EBN0, IDD_NI (4), IDD_FMIN (200), IDD_FMAX (3000), IDD_MINFE (100), MF_WORKERS
ge = @(n) str2double(getenv(n));
nw = ge('MF_WORKERS'); if isnan(nw), nw = 16; end
E = eval(getenv('IDD_EBN0')); if isempty(E), E = -4:1:2; end
NI = ge('IDD_NI'); if isnan(NI), NI = 4; end
FMIN = ge('IDD_FMIN'); if isnan(FMIN), FMIN = 200; end
FMAX = ge('IDD_FMAX'); if isnan(FMAX), FMAX = 3000; end
MINFE = ge('IDD_MINFE'); if isnan(MINFE), MINFE = 100; end
mk = @(name, d1, dn, varargin) cell2struct([{name; d1; dn}; varargin(:)], ...
    [{'name'; 'det1'; 'detn'}; {'T'; 'Kb'; 'th'; 'cap'}], 1);
V = [mk('MMSE-PIC', 'sc', 'sc', nan, nan, nan, nan), ...
     mk('MF-SIC list (paper gate) + PIC', 'list', 'sc', nan, nan, nan, nan), ...
     mk('GL-SIC list 0.05 + PIC', 'glsic', 'sc', nan, nan, 0.05, nan), ...
     mk('GL-SIC list 0.05 cap2 + PIC', 'glsic', 'sc', nan, nan, 0.05, 2), ...
     mk('GL-SIC 0.05 prior-aware (all iterations)', 'glsic', 'glsicp', nan, nan, 0.05, nan), ...
     mk('GL-SIC 0.05 prior-aware cap2 (all iterations)', 'glsic', 'glsicp', nan, nan, 0.05, 2), ...
     mk('EP T=3', 'ep', 'ep', 3, nan, nan, nan), ...
     mk('K-best 16', 'kbest', 'kbest', nan, 16, nan, nan), ...
     mk('Single-user bound', 'su', 'su', nan, nan, nan, nan)];
iref = find(strcmp({V.name}, 'GL-SIC list 0.05 + PIC')); nv = numel(V); Rbits = 2 * 498 / 1000; FPB = 2;
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
rows = struct('ebn0', {}, 'det', {}, 'iter', {}, 'ber', {}, 'nerr', {}, 'fer', {}, 'nfe', {}, ...
    'frames', {}, 'mf_frac', {}, 'mul_mean', {});
t0 = tic;
for ie = 1:numel(E)
    s2 = 1 / (Rbits * 10^(E(ie)/10));
    err = zeros(nv, NI); fe = zeros(nv, NI); trig = zeros(nv, 1); mul = zeros(nv, NI); nf = 0; rnd = 0;
    while nf < FMAX && (nf < FMIN || fe(iref, 1) < MINFE)
        rnd = rnd + 1; outs = cell(nw, 1);
        parfor b = 1:nw
            rs = RandStream('mt19937ar', 'Seed', 3e6 + 1e5 * ie + 1e2 * rnd + b);
            o = struct('err', zeros(nv, NI), 'fe', zeros(nv, NI), 'trig', zeros(nv, 1), 'mul', zeros(nv, NI));
            for f = 1:FPB
                q = idd_frame_s2(rs, s2, NI, V);
                o.err = o.err + q.err; o.fe = o.fe + q.fe; o.trig = o.trig + q.trig; o.mul = o.mul + q.mul;
            end
            outs{b} = o;
        end
        for b = 1:nw
            err = err + outs{b}.err; fe = fe + outs{b}.fe; trig = trig + outs{b}.trig; mul = mul + outs{b}.mul;
        end
        nf = nf + nw * FPB;
        fprintf('Eb/N0 %g dB frames %d %.0fs BER it1: %s | it%d: %s\n', E(ie), nf, toc(t0), ...
            sprintf('%.1e ', err(:, 1) / (nf * 8 * 498)), NI, sprintf('%.1e ', err(:, NI) / (nf * 8 * 498)));
    end
    for v = 1:nv
        for it = 1:NI
            rows(end+1) = struct('ebn0', E(ie), 'det', V(v).name, 'iter', it, ...
                'ber', err(v, it) / (nf * 8 * 498), 'nerr', err(v, it), 'fer', fe(v, it) / (nf * 8), ...
                'nfe', fe(v, it), 'frames', nf, 'mf_frac', trig(v) / (nf * 8 * 500 * NI), ...
                'mul_mean', mul(v, it) / nf); %#ok<SAGROW>
        end
    end
    fid = fopen('results_idd_s2.json', 'w'); fprintf(fid, '%s', jsonencode(rows)); fclose(fid);
end
fprintf('total %.0fs\n', toc(t0));
