%% === Reproduction check: BINGO as shipped on one DREAM4 100-gene network ===
% Same settings as the BINGO paper (Supplementary table 2): independent-edge
% prior with eta = 1/n, burn-in 1500, 30 000 sampling iterations, thinning 10.
% Everything else is BINGO_init's defaults. Compare the result with
% Supplementary table 4 (time series only, BINGO):
%   network 1: AUROC .816 / AUPR .447    network 2: .741 / .296
%   network 3: .781 / .345               network 4: .787 / .407
%   network 5: .807 / .438
%
% Needs in the path: BINGO.m, BINGO_init.m, disp_stats.m, load_dream.m,
% score_links.m, print_acc.m, print_diag.m.
addpath('./BINGO_files/')

%% Settings
net      = 1;
seed     = 1;
its_burn = 1500;
its_s1   = 15000;              % two sampling blocks of 15 000 = 30 000, as in the paper
its_s2   = 15000;
thr      = 0.5;
outdir   = 'reproduction_check';
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Data
[data, Gtrue] = load_dream(net);
n = size(data.ts{1},1);
fprintf('Network %d: %d genes, %d time series, %d inputs, %d true links\n', net, n, ...
    numel(data.ts), size(data.input{1},1), nnz(Gtrue.*~eye(n)));

%% Initialization: BINGO_init defaults, only the sparsity set as in the paper
rng(seed, 'twister');
[dat, state, parameters] = BINGO_init(data);
parameters.link_pr = 1/n;      % eta = 1/n
% Original sampler: no out-degree prior, no Hastings correction, default
% pseudo-input step (these fields are simply not set)

%% Burn-in
tic
parameters.its = its_burn;
[~, chain, ~, state, stats] = BINGO(dat, state, parameters);
disp_stats(' BURN-IN COMPLETE', stats, chain, parameters.its)
print_acc('burn-in', stats, its_burn);
J_burn = sum(state.J);
fprintf('  after burn-in: links %d | median q %.2e | median r %.2e | J %.1f\n', ...
    nnz(state.S(:,1:n)), median(state.q), median(state.r), J_burn);

%% Sampling, block 1
parameters.its = its_s1;
[Plink1, chain1, xstore1, state, stats] = BINGO(dat, state, parameters);
disp_stats(' SAMPLING BLOCK 1 COMPLETE', stats, chain1, parameters.its)
print_acc('sampling block 1', stats, its_s1);
J_s1 = sum(state.J);
[au1, ap1] = score_links(Plink1/chain1, Gtrue);
fprintf('  block 1: links %d | J %.1f | AUROC %.3f | AUPR %.3f\n', nnz(state.S(:,1:n)), J_s1, au1, ap1);

%% Sampling, block 2
parameters.its = its_s2;
[Plink2, chain2, xstore2, state, stats] = BINGO(dat, state, parameters);
disp_stats(' SAMPLING BLOCK 2 COMPLETE', stats, chain2, parameters.its)
print_acc('sampling block 2', stats, its_s2);
J_s2 = sum(state.J);
[au2, ap2] = score_links(Plink2/chain2, Gtrue);
fprintf('  block 2: links %d | J %.1f | AUROC %.3f | AUPR %.3f\n', nnz(state.S(:,1:n)), J_s2, au2, ap2);

% Agreement between the blocks
P1 = Plink1/chain1;  P2 = Plink2/chain2;  dP = abs(P1 - P2);
diagn = struct('meandP', mean(dP(:)), 'maxdP', max(dP(:)), ...
    'ncross', nnz((P1 > thr) ~= (P2 > thr)), 'J', [J_burn J_s1 J_s2]);
print_diag(diagn, thr);

%% Result over both blocks
Plink = Plink1 + Plink2;  chain = chain1 + chain2;
confidence_matrix = Plink/chain;
[au, ap]  = score_links(confidence_matrix, Gtrue);
[auT, ~]  = score_links(confidence_matrix, Gtrue');
fprintf('\n=== Network %d, seed %d, BINGO as shipped ===\n', net, seed);
fprintf('AUROC %.3f | AUPR %.3f   (orientation check, transposed truth: AUROC %.3f)\n', au, ap, auT);
fprintf('Random guessing: AUROC 0.500 | AUPR %.3f\n', nnz(Gtrue.*~eye(n))/(n*(n-1)));
fprintf('Run time: %.1f min\n', toc/60);

save(fullfile(outdir, sprintf('reproduction_net%02d_seed%d.mat', net, seed)), ...
    'confidence_matrix', 'Plink', 'chain', 'state', 'parameters', 'diagn', 'au', 'ap', 'net', 'seed');