function [Le, s, nmul, info] = det_ep(r, H, s2, A, bits, La, T, beta, form, opts)
% Expectation-propagation MIMO detector with soft input/output
% (Cespedes, Olmos, Sanchez-Fernandez, Santamaria, IEEE TCOM 2014).
%   r : N x 1;  H : N x K;  s2 : complex noise variance;  A, bits : constellation
%   La   : K x B a-priori LLRs ([] in iteration 1)
%   T    : EP iterations (T = 0: Gaussian prior only, i.e. MMSE-PIC)
%   beta : damping (default 0.9)
%   form : 'real' (default, as in the reference: real-valued model, one Gaussian per
%          I/Q dimension) or 'complex' (one circular Gaussian per symbol; with
%          T = 0 identical to idd_sc / MMSE-PIC, see bench_check).
% A constellation that is not I/Q separable (e.g. QPSK {1, j, -1, -j}) is rotated by
% pi/4 internally for the real form (A e^{j pi/4}, H e^{-j pi/4}: same model).
%   opts : optional struct (defaults reproduce the original reference implementation)
%          .epsv  floor on the tilted (moment-matched) variance, i.e. Lambda <= 1/epsv
%                 (default 1e-8)
%          .vrel  relative floor: tilted variance >= vrel * cavity variance, i.e. a site
%                 precision is at most (1/vrel - 1) x the cavity precision (default 0)
%          .clip  |LLR| limit of the output (default 50)
%          .guard true: a cavity with non-positive / non-finite variance (catastrophic
%                 cancellation in 1 - Sigma_kk Lambda_k) rolls the EP state back to the
%                 previous iteration and stops (default false)
% Outputs: Le (K x B) extrinsic LLRs from the cavity marginals, s (K x 1) hard
% decision (MAP of cavity x prior), nmul real multiplications per vector (Gram per
% channel excluded), info: .min_den = min_k,t (1 - Sigma_kk Lambda_k), .nbad = invalid
% cavities met, .max_lam = largest Lambda, .rolled = guard roll-back happened.
if nargin < 8 || isempty(beta), beta = 0.9; end
if nargin < 9 || isempty(form), form = 'real'; end
if nargin < 10, opts = struct(); end
epsv = 1e-8; if isfield(opts, 'epsv'), epsv = opts.epsv; end
guard = isfield(opts, 'guard') && opts.guard;
vrel = 0; if isfield(opts, 'vrel'), vrel = opts.vrel; end
clip = 50; if isfield(opts, 'clip'), clip = opts.clip; end
[N, K] = size(H); [Ca, B] = size(bits);
if isempty(La), La = zeros(K, B); end
lp = (La * (1 - 2 * bits).') / 2;                     % K x Ca prior log-weights
Pp = exp(lp - max(lp, [], 2)); Pp = Pp ./ sum(Pp, 2);
if strcmp(form, 'complex')
    m0 = Pp * A; v0 = max(Pp * abs(A).^2 - abs(m0).^2, epsv);
    G = (H' * H) / s2; hr = (H' * r) / s2;
    [tk, h2, nmul, info] = ep_core(G, hr, 1 ./ v0, m0 ./ v0, A.', lp, T, beta, epsv, 4, guard, vrel);
    nmul = nmul + 4 * N * K;
    D = -abs(tk - A.').^2 ./ h2;
else
    Ar = A; Hr = H;
    if numel(uniquetol(real(A))) * numel(uniquetol(imag(A))) ~= Ca
        Ar = A * exp(1j * pi/4); Hr = H * exp(-1j * pi/4);
    end
    al = uniquetol(real(Ar)).';                       % PAM alphabet (1 x Ca_r)
    [~, iI] = min(abs(real(Ar) - al), [], 2); [~, iQ] = min(abs(imag(Ar) - al), [], 2);
    nl = numel(al); PI = zeros(K, nl); PQ = zeros(K, nl);
    for j = 1:nl, PI(:, j) = sum(Pp(:, iI == j), 2); PQ(:, j) = sum(Pp(:, iQ == j), 2); end
    Pr = [PI; PQ]; lpr = log(max(Pr, 1e-300));
    m0 = Pr * al.'; v0 = max(Pr * (al.^2).' - m0.^2, epsv);
    Hx = [real(Hr), -imag(Hr); imag(Hr), real(Hr)]; rx = [real(r); imag(r)];
    G = (Hx' * Hx) / (s2 / 2); hr = (Hx' * rx) / (s2 / 2);
    [t2, v2, nmul, info] = ep_core(G, hr, 1 ./ v0, m0 ./ v0, al, lpr, T, beta, epsv, 1, guard, vrel);
    nmul = nmul + 8 * N * K;
    tI = t2(1:K); tQ = t2(K+1:end); hI = v2(1:K); hQ = v2(K+1:end);
    D = -(tI - real(Ar.')).^2 ./ (2 * hI) - (tQ - imag(Ar.')).^2 ./ (2 * hQ);
end
% extrinsic log-MAP demapping from the cavity likelihood D (K x Ca)
Dp = D + lp; Le = zeros(K, B);
for i = 1:B
    Le(:, i) = idd_lse(Dp(:, bits(:, i) == 0), 2) - idd_lse(Dp(:, bits(:, i) == 1), 2) - La(:, i);
end
Le = max(min(Le, clip), -clip);
[~, i] = max(Dp, [], 2); s = A(i);
nmul = nmul + 4 * K * Ca;
end

function [tk, h2, nmul, info] = ep_core(G, hr, Lam, gam, al, lp, T, beta, epsv, cm, guard, vrel)
% Generic EP loop on n variables with Gaussian likelihood precision G, shift hr,
% discrete alphabet al (1 x m) and prior log-weights lp (n x m).
% cm: multiplications per scalar product (4 complex, 1 real).  guard: see det_ep.
n = numel(Lam); nmul = 0;
info = struct('min_den', inf, 'nbad', 0, 'max_lam', max(Lam), 'rolled', false);
tkp = []; h2p = [];
for t = 0:T
    S = inv(G + diag(Lam)); mu = S * (hr + gam);
    sd = real(diag(S));
    den = 1 - sd .* Lam;
    h2 = sd ./ den; tk = h2 .* (mu ./ sd - gam);
    nmul = nmul + cm * (n^3 + n^2) + 6 * n;
    bad = ~(h2 > 0) | ~isfinite(h2) | ~isfinite(tk);
    info.min_den = min(info.min_den, min(den)); info.nbad = info.nbad + sum(bad);
    if guard && any(bad) && ~isempty(tkp)
        tk = tkp; h2 = h2p; info.rolled = true; break   % last valid cavity
    end
    if t == T, break; end
    tkp = tk; h2p = h2;
    q = lp - abs(tk - al).^2 ./ (h2 * (1 + (cm == 1)));  % real dims: Gaussian exp(-x^2/2v)
    q = exp(q - max(q, [], 2)); q = q ./ sum(q, 2);
    mp = q * al.'; vp = max(max(q * (abs(al).^2).' - abs(mp).^2, epsv), vrel * h2);
    nmul = nmul + 8 * n * numel(al);
    Ln = 1 ./ vp - 1 ./ h2; gn = mp ./ vp - tk ./ h2;
    ok = Ln > 0;
    Lam(ok) = beta * Ln(ok) + (1 - beta) * Lam(ok);
    gam(ok) = beta * gn(ok) + (1 - beta) * gam(ok);
    info.max_lam = max(info.max_lam, max(Lam));
end
end
