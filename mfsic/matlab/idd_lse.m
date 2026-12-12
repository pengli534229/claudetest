function y = idd_lse(x, dim)
% log(sum(exp(x), dim)), safe for -inf entries
m = max(x, [], dim); m(isinf(m)) = 0;
y = m + log(sum(exp(x - m), dim));
end
