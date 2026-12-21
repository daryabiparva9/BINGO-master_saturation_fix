function print_diag(d, thr)
fprintf('  [check] block 1 vs block 2: mean |dP| %.3f, max |dP| %.3f, links crossing %.2f: %d\n', ...
    d.meandP, d.maxdP, thr, d.ncross);
fprintf('  [check] total cost J after burn-in / block 1 / block 2: %.1f / %.1f / %.1f\n', d.J);
if d.maxdP > 0.3 || d.ncross > 3
    fprintf('  WARNING: the two sampling blocks disagree; burn-in may be too short or mixing poor\n');
end
end