function eff = prior_used(h, kmax, monotone)
% Out-degree distribution that BINGO actually uses after the cap and the
% monotone fix (same steps as in BINGO.m). h(k+1) is the specified
% probability of out-degree k, for k = 0..n.
n = numel(h) - 1;  k = 0:n;
eff = h/sum(h);
if ~isempty(kmax), eff(k > kmax) = 0; eff = eff/sum(eff); end
lb = gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1);
ok = eff > 0;
lw = log(eff(ok)) - lb(ok);
if monotone, lw = cummin(lw); end
eff(ok) = exp(lw + lb(ok));
eff = eff/sum(eff);
end