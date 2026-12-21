function [auroc, aupr] = score_links(P, Gtrue)
% AUROC and AUPR of the gene-gene links, self-links excluded.
% P(i,j) is BINGO's probability of the link j -> i (inputs in the last
% columns are ignored). Gtrue must use the same orientation.
n = size(Gtrue, 1);
mask = ~eye(n);
S = P(:, 1:n);
s = S(mask);  y = Gtrue(mask) ~= 0;
n1 = nnz(y);  n0 = nnz(~y);

% AUROC from ranks, ties sharing their average rank
[ss, i] = sort(s);  r = zeros(size(s));  a = 1;
while a <= numel(ss)
    b = a;
    while b < numel(ss) && ss(b+1) == ss(a), b = b + 1; end
    r(i(a:b)) = (a + b)/2;  a = b + 1;
end
auroc = (sum(r(y)) - n1*(n1+1)/2) / (n1*n0);

% AUPR as average precision
[~, i] = sort(s, 'descend');  yy = y(i);
prec = cumsum(yy) ./ (1:numel(yy))';
aupr = sum(prec(yy)) / n1;
end