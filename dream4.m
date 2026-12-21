%% === BINGO on the five DREAM4 100-gene networks: priors x seeds ===
% Needs in the path: BINGO.m (with the out-degree prior), BINGO_init.m,
% disp_stats.m, print_acc.m, print_diag.m, load_dream.m, prior_used.m,
% score_links.m.
addpath('./BINGO_files/')

%% Settings
nets     = 1:5;
seeds    = 1:3;
its_burn = 1500;              % burn-in iterations
its_s1   = 15000;             % first sampling run
its_s2   = 15000;             % extra sampling run
thr      = 0.5;               % threshold used in the sanity checks
outdir   = '100gene_results_longrun_etr_sparse_start';   % runs, results and figures are saved here

% Larger fonts in all figures
set(groot, 'defaultAxesFontSize', 14, 'defaultAxesLabelFontSizeMultiplier', 1.2, ...
           'defaultLegendFontSize', 14);

% Fixes (see BINGO.m). Runs with different settings are saved under
% different file names, so earlier runs are not overwritten.
kmax         = 35;     % largest allowed out-degree for the degree priors ([] = no cap)
monotone     = true;   % extra links are never rewarded by the degree priors
hastings_fix = true;   % corrects BINGO's move proposal (applies to all priors)
fixtag = '';
if ~isempty(kmax), fixtag = [fixtag sprintf('_cap%d',kmax)]; end
if monotone,       fixtag = [fixtag '_mono']; end
if hastings_fix,   fixtag = [fixtag '_hfix']; end
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Priors (the same for all five networks: all have 100 genes)
data = load_dream(nets(1));
n = size(data.ts{1},1);       % number of genes
k = 0:n;                      % possible out-degrees (self-loops allowed)

% Power law: pi_k ~ (k+1)^-gam. Either give gam, or give the mean
% out-degree you want (m_target) and gam is chosen to give it after the
% cap and the monotone fix.
gam      = 2.1;
m_target = [];                % e.g. 2.0; [] = use gam as given
plaw = @(g) (k+1).^(-g)/sum((k+1).^(-g));
if ~isempty(m_target)
    gam = fzero(@(g) sum(k.*prior_used(plaw(g), kmax, monotone)) - m_target, [1.2 4]);
end
h_pl = plaw(gam);

% Mean out-degree of the power law as BINGO uses it (after cap and fix).
% The log-normal and the edge prior are matched to this mean, so the three
% priors differ in shape, not in density.
m_target = sum(k.*prior_used(h_pl, kmax, monotone));

% Log-normal: sigma fixed, mu chosen to match m_target after the fixes
sig  = 1;
lnh  = @(mu) exp(-(log(k+1)-mu).^2/(2*sig^2))./(k+1);
lnp  = @(mu) lnh(mu)/sum(lnh(mu));
mu   = fzero(@(mu) sum(k.*prior_used(lnp(mu), kmax, monotone)) - m_target, 0);
h_ln = lnp(mu);

% Edge prior with the same mean out-degree
p_match = m_target/n;
link_pr = p_match/(1-p_match);

% 'Ground truth' is an oracle control: its histogram is the true network's
% out-degree histogram, set separately for each network below.
priors = struct('name', {'Sparsity','Power law','Log-normal','Ground truth'}, ...
                'tag',  {'edge','powerlaw','lognormal','truth'}, ...
                'type', {'edge','out_degree','out_degree','out_degree'}, ...
                'hist', {[], h_pl, h_ln, []});
pc_truth = 0.01;              % pseudocount per out-degree, so unseen degrees are not forbidden
nP = numel(priors);
nS = numel(seeds);
nN = numel(nets);

%% Plot the priors on out-degree
p_edge = link_pr/(1+link_pr);
priors(1).hist_plot = exp(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1) + k*log(p_edge) + (n-k)*log(1-p_edge));
priors(2).hist_plot = h_pl;
priors(3).hist_plot = h_ln;
for p = 1:3                    % the ground-truth prior is set per network
    if strcmp(priors(p).type,'out_degree')
        priors(p).hist_eff = prior_used(priors(p).hist_plot, kmax, monotone);
    else
        priors(p).hist_eff = priors(p).hist_plot;   % edge prior: not changed by the fixes
    end
end

xmax_prior = 18;               % largest out-degree shown in the prior figures
cols = lines(nP);
for p = 1:nP
    if isempty(priors(p).hist_plot), continue, end   % ground truth: plotted per network
    figure('Name', ['Prior ' priors(p).name]); hold on; grid on
    bar(k, priors(p).hist_plot, 'FaceColor', [.75 .75 .75]);
    plot(k, priors(p).hist_eff, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
    xlim([-0.5 xmax_prior + 0.5]);
    xlabel('Out-degree k'); ylabel('\pi_k');
    legend({'Specified','Used by BINGO'});
    title(sprintf('%s prior', priors(p).name));
    fprintf('%-10s mean out-degree: specified %.2f, used by BINGO %.2f\n', priors(p).name, ...
        sum(k.*priors(p).hist_plot), sum(k.*priors(p).hist_eff));
end
fprintf('Log-normal parameters: mu = %.3f, sigma = %.2f; edge link_pr = %.4f\n', mu, sig, link_pr);

figure('Name', 'Priors all'); hold on; grid on
mk = {'o-','s-','d-','^-','v-'};
for p = 1:3
    plot(k, priors(p).hist_eff, mk{p}, 'Color', cols(p,:), 'LineWidth', 1.5, ...
        'MarkerFaceColor', cols(p,:));
end
xlim([-0.5 xmax_prior + 0.5]);
xlabel('Out-degree k'); ylabel('\pi_k');
legend({priors(1:3).name}); title('Out-degree priors');

%% Run all networks x seeds x priors
conf = cell(nN, nP, nS);          % confidence matrices, n x (n + inputs)
res  = nan(nN, nP, nS, 2);        % AUROC, AUPR
for in = 1:nN
    net = nets(in);
    [data, Gtrue] = load_dream(net);
    fprintf('\n################ Network %d: %d true links ################\n', net, nnz(Gtrue.*~eye(n)));

    % Oracle prior from this network's true out-degrees. Gtrue is in BINGO's
    % orientation (Gtrue(i,j) = 1 for j -> i), so out-degrees are column sums.
    od_true = sum(Gtrue, 1);
    h_tr = histcounts(od_true, -0.5:1:n+0.5) + pc_truth;
    h_tr = h_tr/sum(h_tr);
    priors(4).hist = h_tr;  priors(4).hist_plot = h_tr;
    priors(4).hist_eff = prior_used(h_tr, kmax, false);   % no monotone fix: see below
    fprintf('Ground-truth prior: mean out-degree specified %.2f, used by BINGO %.2f; largest true out-degree %d\n', ...
        sum(k.*h_tr), sum(k.*priors(4).hist_eff), max(od_true));
    if ~isempty(kmax) && max(od_true) > kmax
        fprintf('WARNING: a true out-degree exceeds kmax = %d; the cap removes it from the prior\n', kmax);
    end
    figure('Name', sprintf('Prior Ground truth net%02d', net)); hold on; grid on
    bar(k, h_tr, 'FaceColor', [.75 .75 .75]);
    plot(k, priors(4).hist_eff, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
    xlim([-0.5 max(xmax_prior, max(od_true)) + 0.5]);
    xlabel('Out-degree k'); ylabel('\pi_k'); legend({'Specified','Used by BINGO'});
    title(sprintf('Ground-truth prior, network %d', net));

    for s = 1:nS
        for p = 1:nP
            fname = fullfile(outdir, sprintf('run_net%02d_%s%s_seed%d.mat', ...
                    net, priors(p).tag, fixtag, seeds(s)));
            if exist(fname,'file')                 % skip runs that are already done
                tmp = load(fname); conf{in,p,s} = tmp.confidence_matrix;
                fprintf('Loaded %s\n', fname);
                if isfield(tmp,'diagn'), print_diag(tmp.diagn, thr); end
            else
                fprintf('\n=== Network %d, %s, seed %d ===\n', net, priors(p).name, seeds(s));
                rng(seeds(s), 'twister');          % same seed -> same initial state

                % Initialization. The prior is set AFTER BINGO_init, because
                % BINGO_init overwrites parameters.
                state.q = 10*state.q;
                state.S = rand(size(state.S)) > .99;      % ~1% start instead of 10%     % sparse random start: about 1% of links
                state.S(:,n+1:end) = true;
                %parameters.ebeta = 0.1;
                parameters.etraj = 0.05;
                parameters.link_pr = link_pr;
                parameters.prior_type = priors(p).type;
                if strcmp(priors(p).type,'out_degree')
                    parameters.out_degree_hist = priors(p).hist;
                    if ~isempty(kmax), parameters.out_degree_kmax = kmax; end
                    % The ground-truth histogram has gaps (out-degrees no gene has); the
            % monotone fix would cut off every larger out-degree after a gap, so
            % that prior uses the cap only.
            parameters.out_degree_monotone = monotone && ~strcmp(priors(p).tag,'truth');
                end
                parameters.hastings_fix = hastings_fix;

                % MCMC burn-in
                % MCMC burn-in, in pieces. Between pieces the noise step is set to ~20% of
                % the current noise variance, so it fits wherever r is. The steps are
                % fixed before sampling starts.
                % MCMC burn-in in pieces. After each piece: adjust etraj toward 10-40%
% trajectory acceptance, and set er to 20% of the current noise variance.
% All steps are fixed before sampling starts.
                piece   = 300;                         % iterations per piece (multiple of 10)
                npieces = its_burn/piece;
                Jtrace  = zeros(1, npieces);
                for c = 1:npieces
                    parameters.its = piece;
                    [~,chain,~,state,stats] = BINGO(dat,state,parameters);
                    acc_tr = stats.acctraj/piece;
                    if acc_tr < 0.10, parameters.etraj = max(parameters.etraj*0.7, 1e-3); end
                    if acc_tr > 0.40, parameters.etraj = min(parameters.etraj*1.3, 0.5);  end
                    parameters.er = 0.2*median(state.r);
                    Jtrace(c) = sum(state.J);
                    fprintf('  burn-in %2d/%d: J %.1f | trajectory acc %.2f -> etraj %.4f | median r %.2e\n', ...
                        c, npieces, Jtrace(c), acc_tr, parameters.etraj, median(state.r));
                end
                disp_stats(' BURN-IN COMPLETE',stats,chain,parameters.its)
                J_burn = sum(state.J);
                print_acc('burn-in (last piece)', stats, piece);
                fprintf('  after burn-in: median r %.2e, er %.2e\n', median(state.r), parameters.er);



                % parameters.its = its_burn;
                % [~,chain,~,state,stats] = BINGO(dat,state,parameters);
                % disp_stats(' BURN-IN COMPLETE',stats,chain,parameters.its)
                % J_burn = sum(state.J);
                % print_acc('burn-in', stats, its_burn);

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

                % Sanity check: the two sampling blocks should agree
                P1 = Plink_old/chain_old;  P2 = Plink/chain;  dP = abs(P1 - P2);
                diagn = struct('meandP', mean(dP(:)), 'maxdP', max(dP(:)), ...
                    'ncross', nnz((P1 > thr) ~= (P2 > thr)), 'J', [J_burn J_s1 J_s2]);
                print_diag(diagn, thr);

                xstore = chain_old/(chain+chain_old)*xstore_old + chain/(chain+chain_old)*xstore;
                Plink  = Plink_old + Plink;
                chain  = chain_old + chain;
                disp_stats(' SAMPLING COMPLETE',stats,chain,parameters.its)

                confidence_matrix = Plink/chain;
                conf{in,p,s} = confidence_matrix;
                prior_name = priors(p).name; seed = seeds(s);
                save(fname, 'confidence_matrix','Plink','chain','xstore','state','stats', ...
                     'parameters','prior_name','seed','net','diagn');
            end

            % Score against the ground truth (self-links excluded)
            [au, ap]   = score_links(conf{in,p,s}, Gtrue);
            [auT, ~]   = score_links(conf{in,p,s}, Gtrue');
            res(in,p,s,:) = [au ap];
            fprintf('>> Net %d | seed %d | %-10s | AUROC %.3f | AUPR %.3f | (orientation check: AUROC vs transposed truth %.3f)\n', ...
                net, seeds(s), priors(p).name, au, ap, auT);
        end
    end

    % Summary for this network
    fprintf('\n--- Network %d: mean (SD) over %d seeds ---\n', net, nS);
    for p = 1:nP
        a = squeeze(res(in,p,:,1));  b = squeeze(res(in,p,:,2));
        fprintf('%-10s AUROC %.3f (%.3f) | AUPR %.3f (%.3f)\n', priors(p).name, ...
            mean(a,'omitnan'), std(a,'omitnan'), mean(b,'omitnan'), std(b,'omitnan'));
    end
    save(fullfile(outdir, 'all_results.mat'), 'conf', 'res', 'priors', 'seeds', 'nets', ...
         'thr', 'kmax', 'monotone', 'hastings_fix', 'link_pr', 'mu', 'gam', 'pc_truth');
end

%% Summary over all networks
fprintf('\n=== All networks: mean (SD) over seeds ===\n');
fprintf('%-6s', 'Net');
for p = 1:nP, fprintf(' | %-21s', priors(p).name); end
fprintf('\n');
for in = 1:nN
    fprintf('%-6d', nets(in));
    for p = 1:nP
        fprintf(' | AUROC %.3f AUPR %.3f', mean(res(in,p,:,1),'omitnan'), mean(res(in,p,:,2),'omitnan'));
    end
    fprintf('\n');
end

%% Save figures
figs = findall(groot, 'Type', 'figure');
for f = figs'
    fn = regexprep(f.Name, '[^A-Za-z0-9]+', '_');
    if exist('theme', 'file'), theme(f, 'light'); end
    savefig(f, fullfile(outdir, [fn '.fig']));
end