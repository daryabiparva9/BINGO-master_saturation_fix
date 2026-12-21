%% === BINGO: compare topology priors over several seeds ===
% Priors: 'edge' (BINGO default), power law and log-normal out-degree
% priors (log-normal form as in Broido & Clauset 2019, Table 1:
% p(x) ~ (1/x) exp(-(log x - mu)^2 / (2 sigma^2)), with x = k+1).
%
% Needs in the workspace: data (BINGO data struct) and genes (gene names),
% e.g. from bingo_data.mat.
addpath('./BINGO_files/')

%% Settings
n       = size(data.ts{1},1);               % number of genes
k       = 0:n;                % possible out-degrees (self-loops allowed)
seeds   = 1:6;
its_burn = 8000;              % burn-in iterations
its_s1   = 30000;             % first sampling run
its_s2   = 20000;             % extra sampling run
thr     = 0.5;                % links shown in the network plots
outdir  = '10gene_results_longrun_2';   % runs, results and figures are saved here

% Larger fonts in all figures
set(groot, 'defaultAxesFontSize', 14, 'defaultAxesLabelFontSizeMultiplier', 1.2, ...
           'defaultLegendFontSize', 14);

% Fixes (see BINGO.m). Runs with different settings are saved under
% different file names, so earlier runs are not overwritten.
kmax         = 9;      % largest allowed out-degree for the degree priors ([] = no cap)
monotone     = true;   % extra links are never rewarded by the degree priors
hastings_fix = true;   % corrects BINGO's move proposal (applies to all priors)
fixtag = '';
if ~isempty(kmax), fixtag = [fixtag sprintf('_cap%d',kmax)]; end
if monotone,       fixtag = [fixtag '_mono']; end
if hastings_fix,   fixtag = [fixtag '_hfix']; end
if ~exist(outdir,'dir'), mkdir(outdir); end

% Power law: pi_k ~ (k+1)^-gam
gam  = 2.1;
h_pl = (k+1).^(-gam);
h_pl = h_pl/sum(h_pl);

% Log-normal: sigma fixed, mu chosen so the mean out-degree equals the
% power law's, so the two priors differ in shape, not in sparsity.
sig  = 1;
lnh  = @(mu) exp(-(log(k+1)-mu).^2/(2*sig^2))./(k+1);
lnp  = @(mu) lnh(mu)/sum(lnh(mu));
mu   = fzero(@(mu) sum(k.*lnp(mu)) - sum(k.*h_pl), 0);
h_ln = lnp(mu);
% Edge prior with the same mean out-degree as the power law
p_match = sum(k.*h_pl)/n;
link_pr = p_match/(1-p_match);          % about 0.0026 for 984 genes

priors = struct('name', {'Sparsity','Power law','Log-normal'}, ...
                'tag',  {'edge','powerlaw','lognormal'}, ...
                'type', {'edge','out_degree','out_degree'}, ...
                'hist', {[], h_pl, h_ln});
nP = numel(priors);
nS = numel(seeds);

%% Plot the priors on out-degree
% Edge prior: each link independent with p = link_pr/(1+link_pr), so the
% out-degree is Binomial(n, p).
[~,~,par0] = BINGO_init(data);
p_edge = par0.link_pr/(1+par0.link_pr);
p_edge = link_pr/(1+link_pr);
h_edge = exp(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1) + k*log(p_edge) + (n-k)*log(1-p_edge));
priors(1).hist_plot = h_edge;
priors(2).hist_plot = h_pl;
priors(3).hist_plot = h_ln;

% Distribution BINGO actually uses after the cap and monotone fix (same
% steps as in BINGO.m); the edge prior is not changed by the fixes.
lb = gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1);
for p = 1:nP
    eff = priors(p).hist_plot;
    if strcmp(priors(p).type,'out_degree')
        if ~isempty(kmax), eff(k > kmax) = 0; end
        eff = eff/sum(eff);
        ok = eff > 0;
        lw = log(eff(ok)) - lb(ok);
        if monotone, lw = cummin(lw); end
        eff(ok) = exp(lw + lb(ok));
        eff = eff/sum(eff);
    end
    priors(p).hist_eff = eff;
end
xmax_prior = 11; 
% One figure per prior: specified vs used by BINGO
for p = 1:nP
        % largest out-degree shown in the prior figures
    figure('Name', ['Prior ' priors(p).name]); hold on; grid on
    bar(k, priors(p).hist_plot, 'FaceColor', [.75 .75 .75]);
    plot(k, priors(p).hist_eff, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
    xlim([-0.5 xmax_prior + 0.5]);          % <- new line
    xlabel('Out-degree k'); ylabel('\pi_k');
    legend({'Specified','Used by BINGO'});
    title(sprintf('%s prior', priors(p).name));
    fprintf('%-10s mean out-degree: specified %.2f, used by BINGO %.2f\n', priors(p).name, ...
        sum(k.*priors(p).hist_plot), sum(k.*priors(p).hist_eff));
end
fprintf('Log-normal parameters: mu = %.3f, sigma = %.2f\n', mu, sig);
cols = lines(nP);
% All priors in one figure (distributions as used by BINGO)
figure('Name', 'Priors all'); hold on; grid on
mk = {'o-','s-','d-','^-','v-'};
for p = 1:nP
    plot(k, priors(p).hist_eff, mk{p}, 'Color', cols(p,:), 'LineWidth', 1.5, ...
        'MarkerFaceColor', cols(p,:));
end
xlim([-0.5 xmax_prior + 0.5]);
xlabel('Out-degree k'); ylabel('\pi_k');
legend({priors.name}); title('Out-degree priors');

%% Run all priors x seeds
conf = cell(nP,nS);           % confidence matrices, n x (n+1)
for p = 1:nP
    for s = 1:nS
        fname = fullfile(outdir, sprintf('run_%s%s_seed%d.mat', priors(p).tag, fixtag, seeds(s)));
        if exist(fname,'file')                 % skip runs that are already done
            tmp = load(fname); conf{p,s} = tmp.confidence_matrix;
            fprintf('Loaded %s\n', fname);
            if isfield(tmp,'diagn'), print_diag(tmp.diagn, thr); end
            continue
        end
        fprintf('\n=== %s, seed %d ===\n', priors(p).name, seeds(s));
        rng(seeds(s), 'twister');              % same seed -> same initial state

        % Initialization. The prior is set AFTER BINGO_init, because
        % BINGO_init overwrites parameters.
        [dat,state,parameters] = BINGO_init(data);
        state.S = rand(size(state.S)) > .99;       % sparse random start: about 1% of links
        state.S(:,n+1:end) = true;      
        parameters.link_pr = link_pr;
        parameters.prior_type = priors(p).type;
        if strcmp(priors(p).type,'out_degree')
            parameters.out_degree_hist = priors(p).hist;
            if ~isempty(kmax), parameters.out_degree_kmax = kmax; end
            parameters.out_degree_monotone = monotone;
        end
        parameters.hastings_fix = hastings_fix;

        % MCMC burn-in
        parameters.its = its_burn;
        [~,chain,~,state,stats] = BINGO(dat,state,parameters);
        disp_stats(' BURN-IN COMPLETE',stats,chain,parameters.its)
        J_burn = sum(state.J);
        print_acc('burn-in', stats, its_burn);

        % Sampling
        parameters.its = its_s1;
        [Plink,chain,xstore,state,stats] = BINGO(dat,state,parameters);
        disp_stats(' SAMPLING COMPLETE',stats,chain,parameters.its)
        J_s1 = sum(state.J);
        print_acc('sampling block 1', stats, its_s1);

        % Collect more samples and combine
        chain_old = chain; Plink_old = Plink; xstore_old = xstore;
        parameters.its = its_s2;
        [Plink,chain,xstore,state,stats] = BINGO(dat,state,parameters);
        J_s2 = sum(state.J);
        print_acc('sampling block 2', stats, its_s2);

        % Sanity check: the two sampling blocks should give the same link
        % probabilities, and the cost J should no longer drift after burn-in.
        P1 = Plink_old/chain_old;  P2 = Plink/chain;  dP = abs(P1 - P2);
        diagn = struct('meandP', mean(dP(:)), 'maxdP', max(dP(:)), ...
            'ncross', nnz((P1 > thr) ~= (P2 > thr)), 'J', [J_burn J_s1 J_s2]);
        print_diag(diagn, thr);

        xstore = chain_old/(chain+chain_old)*xstore_old + chain/(chain+chain_old)*xstore;
        Plink  = Plink_old + Plink;
        chain  = chain_old + chain;
        disp_stats(' SAMPLING COMPLETE',stats,chain,parameters.its)

        confidence_matrix = Plink/chain;
        conf{p,s} = confidence_matrix;
        prior_name = priors(p).name; seed = seeds(s);
        save(fname, 'confidence_matrix','Plink','chain','xstore','state','stats', ...
             'parameters','prior_name','seed','diagn');
    end
end

%% Common setup for plots
names  = strtrim(cellstr(genes));
nn     = numel(names);
offdg  = ~eye(nn);
cols   = lines(nP);

%% 1) Per seed, per prior: network graphs (rows = priors, columns = seeds)
figure('Name','Networks per seed','Position',[50 50 1400 1100]);
tiledlayout(nP, nS, 'TileSpacing','compact');
for p = 1:nP
    for s = 1:nS
        nexttile;
        P = conf{p,s};
        A = [P', zeros(nn+1,1)];          % A(source,target) = P(target,source)
        A(1:nn+2:end) = 0;                % remove self-links
        A(A < thr) = 0;
        G = digraph(A, [names; {'NAM'}]);
        hg = plot(G, 'Layout','circle', 'LineWidth', 1 + 2*G.Edges.Weight, ...
            'EdgeAlpha', 0.6, 'ArrowSize', 10, 'NodeFontSize', 12);
        highlight(hg, nn+1, 'NodeColor','r', 'MarkerSize', 6);
        highlight(hg, 'Edges', outedges(G, nn+1), 'EdgeColor','r');
        title(sprintf('%s, seed %d (%d links > %.2f)', priors(p).name, seeds(s), numedges(G), thr));
        axis off
    end
end

%% 2) Per seed, per prior: gene-gene link histograms
figure('Name','Link histograms per seed','Position',[50 50 1200 900]);
tiledlayout(nP, nS, 'TileSpacing','compact');
for p = 1:nP
    for s = 1:nS
        nexttile; grid on; hold on;
        Pg = conf{p,s}(:,1:nn);
        histogram(Pg(offdg), 0:.05:1, 'FaceColor', cols(p,:));
        set(gca,'YScale','log');
        xlabel('Posterior probability'); ylabel('Link count');
        title(sprintf('%s, seed %d', priors(p).name, seeds(s)));
    end
end

%% 3) Per seed, per prior: NAM target probabilities
figure('Name','NAM targets per seed','Position',[50 50 1400 900]);
tiledlayout(nP, nS, 'TileSpacing','compact');
for p = 1:nP
    for s = 1:nS
        nexttile;
        pNAM = conf{p,s}(:,end);
        bar(pNAM, 'FaceColor', cols(p,:)); grid on; ylim([0 1]);
        set(gca, 'XTick', 1:nn, 'XTickLabel', names, 'XTickLabelRotation', 90, 'FontSize', 12);
        yline(thr, '--r');
        title(sprintf('%s, seed %d', priors(p).name, seeds(s)));
    end
end

%% 4) Variance across seeds, per prior
Pall   = cell(nP,1);              % n x (n+1) x nS
Pmean  = cell(nP,1);
Pstd   = cell(nP,1);
fprintf('\n=== Agreement across seeds ===\n');
fprintf('%-10s  mean SD  max SD  mean pairwise r  links>%.2f per seed\n', 'Prior', thr);
for p = 1:nP
    Pall{p}  = cat(3, conf{p,:});
    Pmean{p} = mean(Pall{p}, 3);
    Pstd{p}  = std(Pall{p}, 0, 3);
    sg = Pstd{p}(:,1:nn); sg = sg(offdg);
    % pairwise correlation of off-diagonal gene-gene probabilities
    V = zeros(nnz(offdg), nS);
    for s = 1:nS, tmp = Pall{p}(:,1:nn,s); V(:,s) = tmp(offdg); end
    R = corrcoef(V); r = R(triu(true(nS),1));
    nl = squeeze(sum(sum(Pall{p}(:,1:nn,:).*offdg > thr,1),2))';
    fprintf('%-10s  %.3f    %.3f   %.3f            %s\n', priors(p).name, mean(sg), max(sg), mean(r), mat2str(nl));
end

% 4a) Heatmaps: mean and SD across seeds
labx = [names; {'NAM'}];
figure('Name','Mean and SD across seeds','Position',[50 50 1400 800]);
tiledlayout(2, nP, 'TileSpacing','compact');
for p = 1:nP
    nexttile; imagesc(Pmean{p}, [0 1]); axis image; colorbar
    title(sprintf('%s: mean P', priors(p).name));
    set(gca,'XTick',1:nn+1,'XTickLabel',labx,'XTickLabelRotation',90,'YTick',1:nn,'YTickLabel',names,'FontSize',12);
    xlabel('regulator'); ylabel('target');
end
smax = max(cellfun(@(x) max(x(:)), Pstd));
for p = 1:nP
    nexttile; imagesc(Pstd{p}, [0 max(smax,eps)]); axis image; colorbar
    title(sprintf('%s: SD across seeds', priors(p).name));
    set(gca,'XTick',1:nn+1,'XTickLabel',labx,'XTickLabelRotation',90,'YTick',1:nn,'YTickLabel',names,'FontSize',12);
    xlabel('regulator'); ylabel('target');
end

% 4b) Distribution of across-seed SD per prior
figure('Name','Across-seed SD per prior'); hold on; grid on;
for p = 1:nP
    sg = Pstd{p}(:,1:nn); sg = sg(offdg);
    histogram(sg, 0:.025:.5, 'FaceColor', cols(p,:), 'FaceAlpha', .5);
end
xlabel('SD of posterior link probability across seeds'); ylabel('Link count');
legend({priors.name}); title('Seed-to-seed variability of gene-gene links');

% 4c) NAM targets: mean +/- SD across seeds, per prior
figure('Name','NAM targets mean +/- SD','Position',[50 50 1100 450]); hold on; grid on;
M = zeros(nn,nP); E = zeros(nn,nP);
for p = 1:nP, M(:,p) = Pmean{p}(:,end); E(:,p) = Pstd{p}(:,end); end
hb = bar(M);
for p = 1:nP
    errorbar(hb(p).XEndPoints, M(:,p), E(:,p), 'k', 'LineStyle','none');
end
set(gca, 'XTick', 1:nn, 'XTickLabel', names, 'XTickLabelRotation', 90);
ylabel('Posterior probability'); ylim([0 1]); yline(thr,'--r');
legend({priors.name}); title('NAM \rightarrow gene, mean \pm SD over seeds');

% 4d) Expected out-degree per gene (column sums), mean +/- SD across seeds
figure('Name','Expected out-degree','Position',[50 50 1100 450]); hold on; grid on;
for p = 1:nP
    od = squeeze(sum(Pall{p}(:,1:nn,:).*offdg, 1));   % nn x nS, self-links excluded
    M(:,p) = mean(od,2); E(:,p) = std(od,0,2);
end
hb = bar(M);
for p = 1:nP
    errorbar(hb(p).XEndPoints, M(:,p), E(:,p), 'k', 'LineStyle','none');
end
set(gca, 'XTick', 1:nn, 'XTickLabel', names, 'XTickLabelRotation', 90);
ylabel('E[out-degree]'); legend({priors.name});
title('Expected out-degree per gene (self-links excluded), mean \pm SD over seeds');

%% 5) Out-degree histogram per prior (expected out-degree, self-links excluded)
% Each gene's expected out-degree is the sum of its column of P. Values are
% binned to the nearest integer; bars are the mean count over seeds, error
% bars the SD over seeds.
edges = -0.5:1:nn-0.5;
for p = 1:nP
    od = squeeze(sum(Pall{p}(:,1:nn,:).*offdg, 1));   % nn x nS
    cnt = zeros(nS, numel(edges)-1);
    for s = 1:nS, cnt(s,:) = histcounts(od(:,s), edges); end
    figure('Name', ['Out-degree histogram ' priors(p).name]); hold on; grid on
    bar(0:nn-1, mean(cnt,1), 'FaceColor', cols(p,:));
    errorbar(0:nn-1, mean(cnt,1), std(cnt,0,1), 'k', 'LineStyle','none', 'LineWidth', 1.2);
    xlabel('Expected out-degree'); ylabel('Number of genes');
    mo = mean(od,1);                                   % mean out-degree per seed
    title(sprintf('%s: mean out-degree %.2f \\pm %.2f', priors(p).name, mean(mo), std(mo)));
end
%% 6) Out-degree histogram per prior, links with P > thr_od (self-links excluded)
thr_od = 0.7;
for p = 1:nP
    od = squeeze(sum(Pall{p}(:,1:nn,:).*offdg > thr_od, 1));   % nn x nS, whole numbers
    cnt = zeros(nS, nn);
    for s = 1:nS, cnt(s,:) = histcounts(od(:,s), -0.5:1:nn-0.5); end
    figure('Name', sprintf('Out-degree histogram thr%.1f %s', thr_od, priors(p).name)); hold on; grid on
    bar(0:nn-1, mean(cnt,1), 'FaceColor', cols(p,:));
    errorbar(0:nn-1, mean(cnt,1), std(cnt,0,1), 'k', 'LineStyle','none', 'LineWidth', 1.2);
    xlabel(sprintf('Out-degree (links with P > %.1f)', thr_od)); ylabel('Number of genes');
    mo = mean(od,1);                                   % mean out-degree per seed
    title(sprintf('%s: mean out-degree %.2f \\pm %.2f', priors(p).name, mean(mo), std(mo)));
end
%% Save results and figures
save(fullfile(outdir, 'all_results.mat'), 'conf', 'priors', 'seeds', 'names', ...
     'thr', 'kmax', 'monotone', 'hastings_fix');
figs = findall(groot, 'Type', 'figure');
for f = figs'
    fn = regexprep(f.Name, '[^A-Za-z0-9]+', '_');
    if exist('theme', 'file'), theme(f, 'light'); end
    savefig(f, fullfile(outdir, [fn '.fig']));
end