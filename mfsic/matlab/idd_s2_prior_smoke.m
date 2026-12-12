% S2 smoke: channel-only vs prior-aware GL-SIC in every IDD iteration (env NF = frames per point).
mk = @(name, d1, dn, varargin) cell2struct([{name; d1; dn}; varargin(:)], [{'name'; 'det1'; 'detn'}; {'T'; 'Kb'; 'th'}], 1);
V = [mk('MMSE-PIC', 'sc', 'sc', nan, nan, nan), mk('GL-SIC + PIC', 'glsic', 'sc', nan, nan, 0.05), ...
     mk('GL-SIC all, channel-only list', 'glsic', 'glsic', nan, nan, 0.05), ...
     mk('GL-SIC all, prior-aware list', 'glsic', 'glsicp', nan, nan, 0.05), ...
     mk('EP T=3', 'ep', 'ep', 3, nan, nan), mk('K-best 16', 'kbest', 'kbest', nan, 16, nan), mk('SU', 'su', 'su', nan, nan, nan)];
NF = str2double(getenv('NF'));
for Eb = [-3 -2 -1]
  rs = RandStream('mt19937ar', 'Seed', 11 + Eb); s2 = 1 / (0.996 * 10^(Eb/10)); err = 0; fe = 0; mul = 0; tg = 0; tic;
  for f = 1:NF, q = idd_frame_s2(rs, s2, 4, V); err = err + q.err; fe = fe + q.fe; mul = mul + q.mul; tg = tg + q.trig; end
  fprintf('\nEb/N0 %d dB, %d frames (%.0f s)   BER it1..it4 | FER it4 | mults/vec it1..it4 | MF rate\n', Eb, NF, toc);
  for v = 1:numel(V), fprintf('%-32s %s| %.3f | %s| %.1f%%\n', V(v).name, sprintf('%.1e ', err(v, :) / (NF * 8 * 498)), fe(v,4)/(NF*8), sprintf('%6.0f ', mul(v, :) / NF), 100*tg(v)/(NF*8*500*4)); end
end
