function [data, Gtrue] = load_dream(net)
% DREAM4 100-gene network NET (1-5) in BINGO's format, with its oriented
% ground truth. Reads every time series in the file (X1, X2, ...). Each
% series starts with a repeated first column, and series j has its own
% input j switched on for the first half (columns 2-12).
d = load(sprintf('./BINGO_files/DREAM100_%02d_full.mat', net));
f = fieldnames(d);
xs = f(~cellfun(@isempty, regexp(f, '^X\d+$')));          % X1, X2, ...
[~, o] = sort(cellfun(@(s) str2double(s(2:end)), xs));     % numeric order
X = cellfun(@(nm) d.(nm), xs(o), 'UniformOutput', false);
X = X(:)';                                                 % row cell: BINGO counts series with size(.,2)
nser = numel(X);

data.ts = cellfun(@(x) [x(:,1), x], X, 'UniformOutput', false);
data.Tsam = {0.05};
T = size(data.ts{1}, 2);
data.input = cell(1, nser);
for j = 1:nser
    u = zeros(nser, T);
    u(j, 2:12) = 1;
    data.input{j} = u;
end

% Ground truth: row = target, column = regulator (BINGO's orientation)
g = load(sprintf('./BINGO_files/DREAM100_%02d_groundtruth_oriented.mat', net));
fg = fieldnames(g);
Gtrue = double(g.(fg{1}) ~= 0);
end