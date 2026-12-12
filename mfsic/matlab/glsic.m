function [s, X, met, trig, nmul] = glsic(r, P, A, M, th, sac)
% Gated list SIC (GL-SIC): QR-domain MF-SIC with a reliability gate, returning every
% completed candidate so that soft output can be formed (glsic_llr.m).
%   r   : N x 1 received vector;  P : glsic_prep(Ho, s2)  (Ho in detection order)
%   A   : constellation (column);  M : candidates per unreliable layer (1 = SIC)
%   th  : gate threshold;  sac : 'post' (1 - max_a P(a | z/g) > th, default) or
%         'dist' (paper: |z - Q(z)| > th on the biased output)
% Outputs (all in layer order):
%   s    : K x 1 decision (best metric over the candidates tried)
%   X    : K x C completed candidates (every MF candidate, plus s as last column)
%   met  : 1 x C metrics ||y - L x||^2 - s2||x||^2  (= ||r - Ho x||^2 + const)
%   trig : K x 1 logical, layer triggered MF
%   nmul : real multiplications for this vector (complex mult = 4, |.|^2 = 2);
%          preprocessing (glsic_prep) not included.
% With sac = 'post' the decisions equal mfsic_core(r,Ho,W,g,A,M,th,'post',false).
if nargin < 6, sac = 'post'; end
K = P.K; L = P.L; Ca = numel(A);
y = P.Qh * r; nmul = 4 * P.N * K;
s = zeros(K, 1); trig = false(K, 1);
X = zeros(K, 0); met = zeros(1, 0);
for k = 1:K
    z = (y(k) - L(k, 1:k-1) * s(1:k-1)) / P.d(k);
    nmul = nmul + 4 * (k - 1) + 2;
    dz = abs(z - A).^2; nmul = nmul + 2 * Ca;
    [~, i0] = min(dz); s(k) = A(i0);
    if strcmp(sac, 'post')
        ve = max((1 - P.g(k)) / P.g(k), 1e-12);
        ll = -abs(z / P.g(k) - A).^2 / ve; nmul = nmul + 3 * Ca + 2;
        p = exp(ll - max(ll)); dk = 1 - max(p) / sum(p);
    else
        dk = sqrt(dz(i0));
    end
    if M > 1 && dk > th
        trig(k) = true;
        [~, ci] = sort(dz); ci = ci(1:M);            % list contains Q(z) itself
        best = inf; bk = s(k);
        for m = 1:M
            b = s; b(k) = A(ci(m));
            for q = k+1:K                            % greedy completion (back-subst.)
                zq = (y(q) - L(q, 1:q-1) * b(1:q-1)) / P.d(q);
                [~, iq] = min(abs(zq - A).^2); b(q) = A(iq);
                nmul = nmul + 4 * (q - 1) + 2 + 2 * Ca;
            end
            e = y - L * b;
            mt = sum(abs(e).^2) - P.s2 * sum(abs(b).^2);
            nmul = nmul + 2 * K * (K + 1) + 4 * K + 1;
            X(:, end+1) = b; met(end+1) = mt; %#ok<AGROW>
            if mt < best, best = mt; bk = b(k); end
        end
        s(k) = bk;
    end
end
e = y - L * s;
X(:, end+1) = s; met(end+1) = sum(abs(e).^2) - P.s2 * sum(abs(s).^2);
nmul = nmul + 2 * K * (K + 1) + 4 * K + 1;
end
