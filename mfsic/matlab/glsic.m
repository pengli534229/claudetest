function [s, X, met, trig, nmul, nskip] = glsic(r, P, A, M, th, sac, lp, cap)
% Gated list SIC (GL-SIC): QR-domain MF-SIC with a reliability gate, returning every
% completed candidate so that soft output can be formed (glsic_llr.m).
%   r   : N x 1 received vector;  P : glsic_prep(Ho, s2)  (Ho in detection order)
%   A   : constellation (column);  M : candidates per unreliable layer (1 = SIC)
%   th  : gate threshold;  sac : 'post' (1 - max_a P(a | z/g) > th, default) or
%         'dist' (paper: |z - Q(z)| > th on the biased output)
%   lp  : optional K x Ca a-priori symbol log-probabilities (layer order, up to a
%         constant per layer), e.g. from decoder LLRs in IDD iterations >= 2.
%         Prior-aware candidate generation: every slicing decision, the gate and
%         the candidate ranking use the per-layer posterior
%             -|z/g - a|^2 / ((1-g)/g) + lp(k, a),
%         candidates are selected by ||y - L x||^2 - s2||x||^2 - s2 sum_k lp(k, x_k),
%         and the prior hard-decision vector argmax lp is added to the list
%         (the gate is always the posterior one when lp is given).
%         Omitted or empty: the original channel-only algorithm, unchanged.
%   cap : optional maximum number of layers per vector that may run MF (default inf).
%         The first `cap` layers that fail the gate get MF; later unreliable layers
%         keep their SIC decision.  Bounds the worst case, see glsic_wc.m.
% Outputs (all in layer order):
%   s    : K x 1 decision (best metric over the candidates tried)
%   X    : K x C completed candidates (every MF candidate, s, and with lp the prior
%          hard-decision vector)
%   met  : 1 x C channel metrics ||y - L x||^2 - s2||x||^2  (= ||r - Ho x||^2 + const),
%          without the prior term (glsic_llr adds it from the LLRs)
%   trig : K x 1 logical, layer triggered MF
%   nmul : real multiplications for this vector (complex mult = 4, |.|^2 = 2);
%          preprocessing (glsic_prep) not included.
%   nskip: number of layers that failed the gate but were skipped by the cap.
% Without lp and with sac = 'post' the decisions equal
% mfsic_core(r,Ho,W,g,A,M,th,'post',false).
if nargin < 6 || isempty(sac), sac = 'post'; end
usep = nargin >= 7 && ~isempty(lp);
if nargin < 8 || isempty(cap), cap = inf; end
nskip = 0;
K = P.K; L = P.L; Ca = numel(A);
y = P.Qh * r; nmul = 4 * P.N * K;
s = zeros(K, 1); si = zeros(K, 1); trig = false(K, 1);
X = zeros(K, 0); met = zeros(1, 0);
for k = 1:K
    z = (y(k) - L(k, 1:k-1) * s(1:k-1)) / P.d(k);
    nmul = nmul + 4 * (k - 1) + 2;
    [sc, ll, nm] = layer_score(z, k, true); nmul = nmul + nm;
    [~, i0] = max(sc); s(k) = A(i0); si(k) = i0;
    if usep || strcmp(sac, 'post')
        p = exp(ll - max(ll)); dk = 1 - max(p) / sum(p);
    else
        dk = sqrt(-sc(i0));
    end
    if M > 1 && dk > th && sum(trig) >= cap, nskip = nskip + 1; end
    if M > 1 && dk > th && sum(trig) < cap
        trig(k) = true;
        [~, ci] = sort(sc, 'descend'); ci = ci(1:M);  % list contains the layer decision
        best = inf; bk = i0;
        for m = 1:M
            b = s; bi = si; b(k) = A(ci(m)); bi(k) = ci(m);
            for q = k+1:K                            % greedy completion (back-subst.)
                zq = (y(q) - L(q, 1:q-1) * b(1:q-1)) / P.d(q);
                [scq, ~, nm] = layer_score(zq, q, false); [~, iq] = max(scq);
                b(q) = A(iq); bi(q) = iq;
                nmul = nmul + 4 * (q - 1) + 2 + nm;
            end
            e = y - L * b;
            mt = sum(abs(e).^2) - P.s2 * sum(abs(b).^2);
            nmul = nmul + 2 * K * (K + 1) + 4 * K + 1;
            X(:, end+1) = b; met(end+1) = mt; %#ok<AGROW>
            tot = mt;
            if usep, tot = mt - P.s2 * sum(lp(sub2ind([K, Ca], (1:K)', bi))); end
            if tot < best, best = tot; bk = ci(m); end
        end
        s(k) = A(bk); si(k) = bk;
    end
end
e = y - L * s;
X(:, end+1) = s; met(end+1) = sum(abs(e).^2) - P.s2 * sum(abs(s).^2);
nmul = nmul + 2 * K * (K + 1) + 4 * K + 1;
if usep                                              % prior hard-decision vector
    [~, ip] = max(lp, [], 2); xp = A(ip);
    if any(ip ~= si)
        e = y - L * xp;
        X(:, end+1) = xp; met(end+1) = sum(abs(e).^2) - P.s2 * sum(abs(xp).^2);
        nmul = nmul + 2 * K * (K + 1) + 4 * K + 1;
    end
end

    function [sc, ll, nm] = layer_score(z, k, gate)
        % sc: slicing/ranking score (higher = better); ll: gate log-posterior
        % (computed only when gate = true, or always with a prior: then sc = ll)
        ve = max((1 - P.g(k)) / P.g(k), 1e-12);
        if usep
            ll = -abs(z / P.g(k) - A).^2 / ve + lp(k, :).';
            sc = ll; nm = 5 * Ca + 2;
        else
            sc = -abs(z - A).^2; nm = 2 * Ca;        % biased slicer (paper)
            ll = [];
            if gate && strcmp(sac, 'post')
                ll = -abs(z / P.g(k) - A).^2 / ve; nm = nm + 3 * Ca + 2;
            end
        end
    end
end
