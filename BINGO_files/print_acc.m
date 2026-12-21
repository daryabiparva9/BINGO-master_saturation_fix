function print_acc(label, st, its)
% Acceptance rates per iteration. Rates near 0 mean the chain barely
% moves; rates near 1 usually mean the steps are too small.
tr = st.acctraj/its;  hy = st.acchyp/its;  tp = st.acctop/its;
fprintf('  [%s] acceptance: trajectory %.2f | gene rows mean %.2f (min %.2f, max %.2f) | topology changes per gene %.3f\n', ...
    label, tr, mean(hy), min(hy), max(hy), mean(tp));
if tr < 0.05 || tr > 0.95
    fprintf('  WARNING: trajectory acceptance %.2f is extreme; check parameters.etraj\n', tr);
end
if mean(tp) < 0.001
    fprintf('  WARNING: almost no topology changes accepted; the network is not being explored\n');
end
end