% Clean IDD chain for paper Figs. 5-6 (K = 8, N_R = 8, perfect CSI), with the 2010-code
% bugs as switchable variants.  Eb/N0 per user per receive antenna: s2 = 1/(R*2*Eb/N0),
% R = 498/1000 (tail included), unit-energy symbols.
% env: IDD_EBN0 (MATLAB vector expr), IDD_NI, IDD_FMIN, IDD_FMAX, IDD_MINFE, MF_WORKERS
ge = @(n, d) str2double(getenv(n)); gs = @(n, d) getenv(n);
nw = ge('MF_WORKERS'); if isnan(nw), nw = 8; end
E = eval(gs('IDD_EBN0')); if isempty(E), E = 0:2:10; end
NI = ge('IDD_NI'); if isnan(NI), NI = 4; end
FMIN = ge('IDD_FMIN'); if isnan(FMIN), FMIN = 200; end
FMAX = ge('IDD_FMAX'); if isnan(FMAX), FMAX = 4000; end
MINFE = ge('IDD_MINFE'); if isnan(MINFE), MINFE = 100; end
FPB = 4;                                            % frames per worker per round
p = gcp('nocreate'); if isempty(p), parpool('local', nw); end
V = idd_variants(); nv = numel(V); Rbits = 2 * 498 / 1000;
rows = struct('ebn0', {}, 'det', {}, 'iter', {}, 'ber', {}, 'nerr', {}, 'fer', {}, 'nfe', {}, 'frames', {}, 'mf_frac', {});
t0 = tic;
for ie = 1:numel(E)
    s2 = 1 / (Rbits * 10^(E(ie)/10));
    err = zeros(nv, NI); fe = zeros(nv, NI); trig = zeros(nv, 1); nf = 0; rnd = 0;
    while nf < FMAX && (nf < FMIN || fe(6, NI) < MINFE)
        rnd = rnd + 1; outs = cell(nw, 1);
        parfor b = 1:nw
            rs = RandStream('mt19937ar', 'Seed', 1e6 * ie + 1e3 * rnd + b);
            o = struct('err', zeros(nv, NI), 'fe', zeros(nv, NI), 'trig', zeros(nv, 1));
            for f = 1:FPB
                q = idd_frame(rs, s2, NI, V);
                o.err = o.err + q.err; o.fe = o.fe + q.fe; o.trig = o.trig + q.trig;
            end
            outs{b} = o;
        end
        for b = 1:nw, err = err + outs{b}.err; fe = fe + outs{b}.fe; trig = trig + outs{b}.trig; end
        nf = nf + nw * FPB;
        fprintf('Eb/N0 %g dB  frames %d  %.0fs  BER(it%d): %s\n', E(ie), nf, toc(t0), NI, ...
            sprintf('%.2e ', err(:, NI) / (nf * 8 * 498)));
    end
    for v = 1:nv
        for it = 1:NI
            rows(end+1) = struct('ebn0', E(ie), 'det', V(v).name, 'iter', it, ...
                'ber', err(v, it) / (nf * 8 * 498), 'nerr', err(v, it), 'fer', fe(v, it) / (nf * 8), ...
                'nfe', fe(v, it), 'frames', nf, 'mf_frac', trig(v) / (nf * 8 * 500)); %#ok<SAGROW>
        end
    end
    save('results_idd.mat', 'rows', 'E', 'NI');
    fid = fopen('results_idd.json', 'w'); fprintf(fid, '%s', jsonencode(rows)); fclose(fid);
end
fprintf('total %.0fs\n', toc(t0));
