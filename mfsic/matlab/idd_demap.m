function [Le1, Le2] = idd_demap(z, v, La1, La2, A, Bm)
% Extrinsic log-MAP demapper for 2-bit symbols: z = s + e, e ~ CN(0, v).
% Bit i's LLR uses the a-priori LLR of the other bit only.  L = log P(0)/P(1).
D = zeros([size(z) 4]); P1 = D; P2 = D;
for a = 1:4
    D(:, :, a) = -abs(z - A(a)).^2 ./ v;
    P1(:, :, a) = (1 - 2*Bm(a,1)) * La1 / 2;  P2(:, :, a) = (1 - 2*Bm(a,2)) * La2 / 2;
end
b1 = Bm(:,1).'; b2 = Bm(:,2).';
Le1 = idd_lse(D(:,:,b1==0) + P2(:,:,b1==0), 3) - idd_lse(D(:,:,b1==1) + P2(:,:,b1==1), 3);
Le2 = idd_lse(D(:,:,b2==0) + P1(:,:,b2==0), 3) - idd_lse(D(:,:,b2==1) + P1(:,:,b2==1), 3);
Le1 = max(min(Le1, 50), -50); Le2 = max(min(Le2, 50), -50);
end
