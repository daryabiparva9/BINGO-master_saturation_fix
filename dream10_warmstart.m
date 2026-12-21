%% === BINGO on DREAM4 10-gene networks, warm-started from a Sparsity chain ===
% Same procedure and settings as the 100-gene script; only the data, the
% output names and the out-degree cap differ (marked "10 genes" below).
% Step 1 (once per network): a Sparsity chain is run until its trajectory,
%   noise levels (q, r), GP hyperparameters and pseudo-inputs have settled,
%   and its state is saved as the warm start. An existing Sparsity run can
%   be reused instead (warm_from_file below).
% Step 2: every prior x seed starts from that warm state. The network itself
%   is NOT taken over (unless keep_topology = true): each run starts from a
%   fresh sparse random network, so no prior begins at another prior's
%   answer. Each run still has its own burn-in before sampling.
%
% Needs in the path: BINGO.m, BINGO_init.m, disp_stats.m, print_acc.m,
% print_diag.m, load_dream10.m, prior_used.m, score_links.m,
% and BINGO_files/DREAM10_0N_full.mat, DREAM10_0N_groundtruth_oriented.mat (N = 1..5).
addpath('./BINGO_files/')

%% Settings
nets     = 1:5;
seeds    = 1:3;
outdir   = '10gene_results_warm';     % 10 genes
thr      = 0.5;

% Warm-up chain (Sparsity prior), once per network
warm_seed     = 10;
its_warm_burn = 2000;          % burn-in with step tuning
its_warm      = 3000;          % further iterations before the state is saved
% Reuse an existing Sparsity run as the warm start, if its file exists
% (set to @(net) '' to always run the warm-up):
warm_from_file = @(net) '';    % 10 genes: no earlier run to reuse, so the warm-up chain is run

% Runs from the warm start
its_burn = 3000;               % burn-in for each run (with step tuning)
its_s1   = 15000;              % sampling block 1
its_s2   = 15000;              % sampling block 2
piece    = 300;                % burn-in piece length (multiple of 15)

% Initialization
q_factor      = 10;            % README: larger initial process noise
start_density = 0.1;          % sparse random starting network
etraj0        = 0.1;
keep_topology = false;         % true: also start from the warm chain's network (favours Sparsity)

% Priors and fixes
kmax         = [];             % 10 genes: no cap (out-degree is at most 10 anyway)
monotone     = true;
hastings_fix = false;
fixtag = '';
if ~isempty(kmax), fixtag = [fixtag sprintf('_cap%d',kmax)]; end
if monotone,       fixtag = [fixtag '_mono']; end
if hastings_fix,   fixtag = [fixtag '_hfix']; end
if keep_topology,  fixtag = [fixtag '_keepS']; end
if ~exist(outdir,'dir'), mkdir(outdir); end

set(groot, 'defaultAxesFontSize', 14, 'defaultAxesLabelFontSizeMultiplier', 1.2, ...
           'defaultLegendFontSize', 14);

%% Priors (the same for all five networks: all have 10 genes)
data = load_dream10(nets(1));
n = size(data.ts{1},1);
k = 0:n;

gam      = 2.1;
m_target = [];
plaw = @(g) (k+1).^(-g)/sum((k+1).^(-g));
if ~isempty(m_target)
    gam = fzero(@(g) sum(k.*prior_used(plaw(g), kmax, monotone)) - m_target, [1.2 4]);
end
h_pl = plaw(gam);
m_target = sum(k.*prior_used(h_pl, kmax, monotone));

sig  = 1;
lnh  = @(mu) exp(-(log(k+1)-mu).^2/(2*sig^2))./(k+1);
lnp  = @(mu) lnh(mu)/sum(lnh(mu));
mu   = fzero(@(mu) sum(k.*prior_used(lnp(mu), kmax, monotone)) - m_target, 0);
h_ln = lnp(mu);

p_match = m_target/n;
link_pr = p_match/(1-p_match);

priors = struct('name', {'Sparsity','Power law','Log-normal','Ground truth'}, ...
                'tag',  {'edge','powerlaw','lognormal','truth'}, ...
                'type', {'edge','out_degree','out_degree','out_degree'}, ...
                'hist', {[], h_pl, h_ln, []});
pc_truth = 0.01;
nP = numel(priors);  nS = numel(seeds);  nN = numel(nets);
fprintf('Mean out-degree used by BINGO: %.2f | log-normal mu %.3f | edge link_pr %.4f\n', ...
    m_target, mu, link_pr);
%% Plot the priors (specified vs as used by BINGO)
p_edge = link_pr/(1+link_pr);
priors(1).hist_plot = exp(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1) + k*log(p_edge) + (n-k)*log(1-p_edge));
priors(1).hist_eff  = priors(1).hist_plot;               % edge prior: not changed by the fixes
for p = 2:3
    priors(p).hist_plot = priors(p).hist;
    priors(p).hist_eff  = prior_used(priors(p).hist, kmax, monotone);
end
xmax_prior = n;                % 10 genes
cols = lines(nP);
mk = {'o-','s-','d-','^-','v-'};
for p = 1:3
    figure('Name', ['Prior ' priors(p).name]); hold on; grid on
    bar(k, priors(p).hist_plot, 'FaceColor', [.75 .75 .75]);
    plot(k, priors(p).hist_eff, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
    xlim([-0.5 xmax_prior + 0.5]);
    xlabel('Out-degree k'); ylabel('\pi_k'); legend({'Specified','Used by BINGO'});
    title(sprintf('%s prior', priors(p).name));
end
figure('Name', 'Priors all'); hold on; grid on
for p = 1:3
    plot(k, priors(p).hist_eff, mk{p}, 'Color', cols(p,:), 'LineWidth', 1.5, 'MarkerFaceColor', cols(p,:));
end
xlim([-0.5 xmax_prior + 0.5]);
xlabel('Out-degree k'); ylabel('\pi_k'); legend({priors(1:3).name}); title('Out-degree priors');
drawnow;

%% Run
conf = cell(nN, nP, nS);
res  = nan(nN, nP, nS, 2);
for in = 1:nN
    net = nets(in);
    [data, Gtrue] = load_dream10(net);
    fprintf('\n################ Network %d: %d true links ################\n', net, nnz(Gtrue.*~eye(n)));

    % Oracle prior from this network's true out-degrees
    % od_true = sum(Gtrue, 1);
    % h_tr = histcounts(od_true, -0.5:1:n+0.5) + pc_truth;
    % priors(4).hist = h_tr/sum(h_tr);
    od_true = sum(Gtrue, 1);
    h_tr = histcounts(od_true, -0.5:1:n+0.5);
    w = exp(-(-3:3).^2/2);                       % small Gaussian kernel, width ~1 out-degree
    h_tr = conv(h_tr, w/sum(w), 'same') + pc_truth;
    priors(4).hist = h_tr/sum(h_tr);

    % Plotting
    h_eff = prior_used(priors(4).hist, kmax, monotone);
    figure('Name', sprintf('Prior Ground truth net%02d', net)); hold on; grid on
    bar(k, priors(4).hist, 'FaceColor', [.75 .75 .75]);
    plot(k, h_eff, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor', 'k');
    xlim([-0.5 max(xmax_prior, max(od_true)) + 0.5]);
    xlabel('Out-degree k'); ylabel('\pi_k'); legend({'Specified','Used by BINGO'});
    title(sprintf('Ground-truth prior, network %d', net));
    drawnow;

    %% Step 1: warm start for this network
    warmfile = fullfile(outdir, sprintf('warm_net%02d.mat', net));
    if exist(warmfile, 'file')
        W = load(warmfile);
        fprintf('Loaded warm start %s (%s)\n', warmfile, W.source);
    elseif exist(warm_from_file(net), 'file')
        tmp = load(warm_from_file(net));
        W.state  = tmp.state;
        W.etraj  = min(tmp.parameters.etraj, etraj0);   % never start above etraj0
        W.er     = tmp.parameters.er;
        W.conf   = tmp.confidence_matrix;
        W.source = warm_from_file(net);
        save(warmfile, '-struct', 'W');
        fprintf('Warm start taken from the existing run %s\n', W.source);
    else
        fprintf('\n=== Network %d: warm-up chain (Sparsity) ===\n', net);
        rng(warm_seed, 'twister');
        [dat, state, parameters] = BINGO_init(data);
        state.q = q_factor*state.q;
        state.S = rand(size(state.S)) > 1 - start_density;
        state.S(:,n+1:end) = true;
        parameters.etraj = etraj0;
        parameters.link_pr = link_pr;
        parameters.prior_type = 'edge';
        parameters.hastings_fix = hastings_fix;
        npw = its_warm_burn/piece;
        for c = 1:npw
            parameters.its = piece;
            [~,~,~,state,stats] = BINGO(dat,state,parameters);
            acc_tr = stats.acctraj/piece;
            % Tune only in the second half of burn-in, and only downwards:
            % early acceptance is high because the chain is still approaching.
            if c > npb/2          % (npw/2 in the warm-up loop)
                if acc_tr < 0.10, parameters.etraj = max(parameters.etraj*0.7, 1e-3);
                 elseif acc_tr > 0.40, parameters.etraj = min(parameters.etraj*1.4, 0.5); end
            end
            %if c > npw/2 && acc_tr < 0.10, parameters.etraj = max(parameters.etraj*0.7, 1e-3); end
            parameters.er = 0.2*median(state.r);
            fprintf('  warm-up burn-in %2d: J %.1f | trajectory acc %.2f -> etraj %.4f\n', ...
                c, sum(state.J), acc_tr, parameters.etraj);
        end
        parameters.its = its_warm;
        [Pw,chw,~,state,stats] = BINGO(dat,state,parameters);
        print_acc('warm-up', stats, its_warm);
        [au, ap] = score_links(Pw/chw, Gtrue);
        fprintf('  warm-up chain: J %.1f | links %d | AUROC %.3f | AUPR %.3f\n', ...
            sum(state.J), nnz(state.S(:,1:n)), au, ap);
        W.state = state;  W.etraj = parameters.etraj;  W.er = parameters.er;  W.conf = Pw/chw;
        W.source = sprintf('warm-up chain, seed %d, %d + %d iterations', warm_seed, its_warm_burn, its_warm);
        save(warmfile, '-struct', 'W');
    end

    if isfield(W, 'conf')
        [au, ap] = score_links(W.conf, Gtrue);
        fprintf('>> Net %d | warm start (Sparsity)       | AUROC %.3f | AUPR %.3f\n', net, au, ap);
    end

    %% Step 2: all priors x seeds from the warm start
    for s = 1:nS
        for p = 1:nP
            fname = fullfile(outdir, sprintf('run_size10_net%02d_%s%s_seed%d.mat', ...   % 10 genes
                    net, priors(p).tag, fixtag, seeds(s)));
            if exist(fname,'file')
                tmp = load(fname); conf{in,p,s} = tmp.confidence_matrix;
                fprintf('Loaded %s\n', fname);
                if isfield(tmp,'diagn'), print_diag(tmp.diagn, thr); end
            else
                fprintf('\n=== Network %d, %s, seed %d (warm start) ===\n', net, priors(p).name, seeds(s));
                for attempt = 0:3
                    rng(seeds(s) + 1000*attempt, 'twister');
                    [dat, ~, parameters] = BINGO_init(data);   % scaled data and default parameters
                    state = W.state;                           % warm trajectory, q, r, hyperparameters
                    if ~keep_topology
                        state.S = rand(size(state.S)) > 1 - start_density;
                        state.S(:,n+1:end) = true;
                    end
                    state.P = -1e8*ones(n,1);                  % costs are recomputed for this prior
                    state.J =  1e8*ones(n,1);
                    parameters.etraj = W.etraj;
                    parameters.er    = W.er;
                    parameters.link_pr = link_pr;
                    parameters.prior_type = priors(p).type;
                    if strcmp(priors(p).type,'out_degree')
                        parameters.out_degree_hist = priors(p).hist;
                        if ~isempty(kmax), parameters.out_degree_kmax = kmax; end
                        parameters.out_degree_monotone = monotone && ~strcmp(priors(p).tag,'truth');
                    end
                    parameters.hastings_fix = hastings_fix;

                    npb = its_burn/piece;
                    Pburn = 0;  chburn = 0;
                    for c = 1:npb
                        parameters.its = piece;
                        [Pb,chain,~,state,stats] = BINGO(dat,state,parameters);
                        Pburn = Pburn + Pb;  chburn = chburn + chain;
                        acc_tr = stats.acctraj/piece;
                        if c > npb/2          % (npw/2 in the warm-up loop)
                            if acc_tr < 0.10, parameters.etraj = max(parameters.etraj*0.7, 1e-3);
                            elseif acc_tr > 0.40, parameters.etraj = min(parameters.etraj*1.4, 0.5); end
                        end
                        parameters.er = 0.2*median(state.r);
                        fprintf('  burn-in %2d/%d: J %.1f | trajectory acc %.2f -> etraj %.4f | links %d\n', ...
                            c, its_burn/piece, sum(state.J), acc_tr, parameters.etraj, nnz(state.S(:,1:n)));
                    end
                    acc_rows = mean(stats.acchyp)/piece;
                    if acc_rows >= 0.01, break, end
                    fprintf('  WARNING: chain froze in burn-in (gene-row acceptance %.3f); restarting (attempt %d)\n', ...
                        acc_rows, attempt + 1);
                end
                J_burn = sum(state.J);
                print_acc('burn-in (last piece)', stats, piece);
                disp_stats(' BURN-IN COMPLETE (last piece)',stats,chain,piece)
                [au, ap] = score_links(Pburn/chburn, Gtrue);
                fprintf('>> Net %d | seed %d | %-12s | after burn-in      | AUROC %.3f | AUPR %.3f\n', ...
                    net, seeds(s), priors(p).name, au, ap);

                parameters.its = its_s1;
                [Plink1,chain1,xstore1,state,stats] = BINGO(dat,state,parameters);
                J_s1 = sum(state.J);
                disp_stats(' SAMPLING BLOCK 1 COMPLETE',stats,chain1,its_s1)
                print_acc('sampling block 1', stats, its_s1);
                [au, ap] = score_links(Plink1/chain1, Gtrue);
                fprintf('>> Net %d | seed %d | %-12s | sampling block 1   | AUROC %.3f | AUPR %.3f\n', ...
                    net, seeds(s), priors(p).name, au, ap);

                parameters.its = its_s2;
                [Plink2,chain2,xstore2,state,stats] = BINGO(dat,state,parameters);
                J_s2 = sum(state.J);
                disp_stats(' SAMPLING BLOCK 2 COMPLETE',stats,chain2,its_s2)
                print_acc('sampling block 2', stats, its_s2);
                [au, ap] = score_links(Plink2/chain2, Gtrue);
                fprintf('>> Net %d | seed %d | %-12s | sampling block 2   | AUROC %.3f | AUPR %.3f\n', ...
                    net, seeds(s), priors(p).name, au, ap);

                P1 = Plink1/chain1;  P2 = Plink2/chain2;  dP = abs(P1 - P2);
                diagn = struct('meandP', mean(dP(:)), 'maxdP', max(dP(:)), ...
                    'ncross', nnz((P1 > thr) ~= (P2 > thr)), 'J', [J_burn J_s1 J_s2]);
                print_diag(diagn, thr);

                Plink = Plink1 + Plink2;  chain = chain1 + chain2;
                xstore = (chain1*xstore1 + chain2*xstore2)/chain;
                confidence_matrix = Plink/chain;
                conf{in,p,s} = confidence_matrix;
                prior_name = priors(p).name;  seed = seeds(s);  warm_source = W.source;
                save(fname, 'confidence_matrix','Plink','chain','xstore','state','stats', ...
                     'parameters','prior_name','seed','net','diagn','attempt','warm_source');
            end

            [au, ap] = score_links(conf{in,p,s}, Gtrue);
            res(in,p,s,:) = [au ap];
            fprintf('>> Net %d | seed %d | %-12s | blocks 1+2 combined | AUROC %.3f | AUPR %.3f\n', ...
                net, seeds(s), priors(p).name, au, ap);
        end
    end

    fprintf('\n--- Network %d: mean (SD) over %d seeds ---\n', net, nS);
    for p = 1:nP
        a = squeeze(res(in,p,:,1));  b = squeeze(res(in,p,:,2));
        fprintf('%-12s AUROC %.3f (%.3f) | AUPR %.3f (%.3f)\n', priors(p).name, ...
            mean(a,'omitnan'), std(a,'omitnan'), mean(b,'omitnan'), std(b,'omitnan'));
    end
    save(fullfile(outdir, 'all_results.mat'), 'conf', 'res', 'priors', 'seeds', 'nets', 'thr', ...
         'kmax', 'monotone', 'hastings_fix', 'link_pr', 'mu', 'gam', 'pc_truth', 'q_factor', ...
         'start_density', 'keep_topology');
end

%% Summary over all networks
fprintf('\n=== All networks: mean over seeds (AUROC / AUPR) ===\n');
for in = 1:nN
    fprintf('Net %d', nets(in));
    for p = 1:nP
        fprintf(' | %s %.3f / %.3f', priors(p).name, mean(res(in,p,:,1),'omitnan'), mean(res(in,p,:,2),'omitnan'));
    end
    fprintf('\n');
end