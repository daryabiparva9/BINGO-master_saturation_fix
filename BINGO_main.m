%% === BINGO ===
addpath('./BINGO_files/')

%initialization
[data,state,parameters]=BINGO_init(data);

% MCMC Burn-in
[~,chain,~,state,stats]=BINGO(data,state,parameters);
disp_stats(' BURN-IN COMPLETE',stats,chain,parameters.its)

% Actual sampling
parameters.its=30000;
[Plink,chain,xstore,state,stats]=BINGO(data,state,parameters);
disp_stats(' SAMPLING COMPLETE',stats,chain,parameters.its)

%The end result:
confidence_matrix=Plink/chain;


%% Collect more samples

%Store old information
chain_old=chain;
Plink_old=Plink;
xstore_old=xstore;

%Run new iterations
parameters.its=20000;
[Plink,chain,xstore,state,stats]=BINGO(data,state,parameters);

%Combine old and new results
xstore=chain_old/(chain+chain_old)*xstore_old+chain/(chain+chain_old)*xstore;
Plink=Plink_old+Plink;
chain=chain_old+chain;
disp_stats(' SAMPLING COMPLETE',stats,chain,parameters.its)

%The end result:
confidence_matrix=Plink/chain;
%%
%Exclude diagonal values
conf_to_plot=confidence_matrix(1:16,1:16)-2*eye(16);

figure; hold on; grid on;
histogram(conf_to_plot,0:.1:1,'FaceColor',[.7 .7 .7])
%histogram(conf_to_plot(find(GroundTruth)),0:.1:1,'FaceColor',[.4 .4 .4])


%%
%% Setup
P     = confidence_matrix;            % n x (n+1): P(i,j) = prob. of link j -> i, last column = NAM
names = strtrim(cellstr(genes));      % gene names from bingo_data.mat
n     = numel(names);
thr   = 0.5;                          % show links above this probability

%% 1) Network graph (genes + NAM), edge width = posterior probability
A = [P', zeros(n+1,1)];               % digraph wants A(source,target) = P(target,source)
A(1:n+2:end) = 0;                     % remove self-links
A(A < thr) = 0;

G = digraph(A, [names; {'NAM'}]);
figure;
h = plot(G, 'Layout','circle', ...
    'LineWidth', 1 + 2*G.Edges.Weight, ...
    'EdgeLabel', compose('%.2f', G.Edges.Weight), ...
    'EdgeAlpha', 0.6, 'ArrowSize', 20, 'NodeFontSize', 10);
highlight(h, n+1, 'NodeColor','r', 'MarkerSize', 8);                    % NAM node in red
highlight(h, 'Edges', outedges(G, n+1), 'EdgeColor','r');               % NAM links in red
title(sprintf('Inferred network (posterior > %.2f, %d links)', thr, numnodes(G)*0 + numedges(G)));

%% 2) Gene-gene link histogram (diagonal excluded)
Pg = P(:,1:n);
figure; hold on; grid on;
histogram(Pg(~eye(n)), 0:.05:1, 'FaceColor',[.7 .7 .7]);
xlabel('Posterior probability'); ylabel('Link count');
title('All gene-to-gene links');

%% 3) NAM targets: histogram + per-gene bars
pNAM = P(:,end);
figure;
subplot(1,2,1); grid on; hold on;
histogram(pNAM, 0:.05:1, 'FaceColor',[.7 .7 .7]);
xlabel('Posterior probability'); ylabel('Gene count');
title('NAM -> gene links');

subplot(1,2,2);
[ps, idx] = sort(pNAM, 'descend');
bar(ps); grid on;
set(gca, 'XTick', 1:n, 'XTickLabel', names(idx), 'XTickLabelRotation', 90);
ylabel('Posterior probability'); title('NAM target probability per gene');
yline(thr, '--r');