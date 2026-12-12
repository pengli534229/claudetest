function [A, bits] = mf_const(mod)
% Unit-energy Gray-mapped constellation. Index i <-> bits dec2bin(i-1) (MSB first),
% identical to the NumPy implementation (detectors.py).
switch lower(mod)
    case 'qpsk'
        bits = dec2bin(0:3, 2) - '0';
        A = ((1 - 2*bits(:,1)) + 1j*(1 - 2*bits(:,2))) / sqrt(2);
    case '16qam'
        bits = dec2bin(0:15, 4) - '0';
        lv = @(b1, b2) (b1==0 & b2==0)*-3 + (b1==0 & b2==1)*-1 + (b1==1 & b2==1)*1 + (b1==1 & b2==0)*3;
        A = (lv(bits(:,1), bits(:,2)) + 1j*lv(bits(:,3), bits(:,4))) / sqrt(10);
    otherwise
        error('unknown modulation');
end
end
