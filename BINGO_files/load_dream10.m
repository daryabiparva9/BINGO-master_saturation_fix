function [data, Gtrue] = load_dream10(net)
% Same as load_dream.m, for the DREAM4 10-gene networks (5 time series each).
d = load(sprintf('./BINGO_files/DREAM10_%02d_full.mat', net));
f = fieldnames(d);
xs = f(~cellfun(@isempty, regexp(f, '^X\d+$')));
[~, o] = sort(cellfun(@(s) str2double(s(2:end)), xs));
X = cellfun(@(nm) d.(nm), xs(o), 'UniformOutput', false);
X = X(:)';                 % row cell: BINGO counts series with size(.,2)
nser = numel(X);
data.ts = cellfun(@(x) [x(:,1), x], X, 'UniformOutput', false);
data.Tsam = {0.05};
T = size(data.ts{1}, 2);
data.input = cell(1, nser);
for j = 1:nser, u = zeros(nser, T); u(j, 2:12) = 1; data.input{j} = u; end
g = load(sprintf('./BINGO_files/DREAM10_%02d_groundtruth_oriented.mat', net));
fg = fieldnames(g); Gtrue = double(g.(fg{1}) ~= 0);
end