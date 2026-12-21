%% Score each prior x seed against the F2014 clock network
% Reference: Fogelmark & Troein (2014) PLoS Comput Biol 10:e1003705, Fig. 1
% and text. Each edge is {regulator, target, kind}:
%   'tx'   transcriptional, stated in the text
%   'fig'  transcriptional, read from the module arrows in Fig. 1 (check!)
%   'prot' protein-level (dashed lines): degradation, sequestration
%   'hyp'  hypothetical in the paper
% 'EC' (evening complex) is expanded to its members that are in your data.
%
% Needs in the workspace: conf, priors, names, nn, nS, seeds, thr
% (from run_BINGO_priors.m).

EC = {'LUX','NOX','ELF3','ELF4'};
ref = {
  % PRRs and TOC1 repress CCA1/LHY
  'PRR9','CCA1','tx'; 'PRR9','LHY','tx'; 'PRR7','CCA1','tx'; 'PRR7','LHY','tx';
  'PRR5','CCA1','tx'; 'PRR5','LHY','tx'; 'TOC1','CCA1','tx'; 'TOC1','LHY','tx';
  % repression within the PRR wave (later PRRs repress earlier ones)
  'TOC1','PRR9','tx'; 'TOC1','PRR7','tx'; 'TOC1','PRR5','tx';
  'PRR5','PRR9','tx'; 'PRR5','PRR7','tx';
  % TOC1 binding targets (also the RVE8 targets)
  'TOC1','GI','tx'; 'TOC1','LUX','tx'; 'TOC1','ELF4','tx';
  % CCA1/LHY repress PRR5, TOC1, PRR7 (not PRR9 directly)
  'CCA1','PRR5','tx'; 'CCA1','TOC1','tx'; 'CCA1','PRR7','tx';
  'LHY','PRR5','tx';  'LHY','TOC1','tx';  'LHY','PRR7','tx';
  % RVE8 activates; PRR9/7/5 repress RVE8
  'RVE8','PRR9','tx'; 'RVE8','PRR5','tx'; 'RVE8','TOC1','tx';
  'RVE8','GI','tx';   'RVE8','LUX','tx';  'RVE8','ELF4','tx';
  'PRR5','RVE8','tx'; 'PRR7','RVE8','tx'; 'PRR9','RVE8','tx';
  % evening complex represses
  'EC','PRR9','tx'; 'EC','PRR7','tx'; 'EC','PRR5','tx'; 'EC','TOC1','tx';
  'EC','GI','tx';   'EC','LUX','tx';  'EC','ELF4','tx';
  % module arrows in Fig. 1: CCA1/LHY repress GI and the EC genes
  'CCA1','GI','fig'; 'LHY','GI','fig';
  'CCA1','LUX','fig'; 'CCA1','ELF4','fig'; 'CCA1','ELF3','fig';
  'LHY','LUX','fig';  'LHY','ELF4','fig';  'LHY','ELF3','fig';
  % protein level
  'ZTL','TOC1','prot'; 'ZTL','PRR5','prot'; 'GI','ZTL','prot';
  'GI','ELF3','prot'; 'ELF3','GI','prot'; 'PRR5','TOC1','prot';
  % hypothetical
  'PRR7','NOX','hyp'; 'NOX','CCA1','hyp';
};
use_kinds = {'tx','fig'};        % which kinds count as true; add 'prot' to test protein links

% Genes that the F2014 model contains (others cannot be scored)
model_genes = {'CCA1','LHY','PRR9','PRR7','PRR5','TOC1','GI','ZTL','RVE8', ...
               'LUX','NOX','ELF3','ELF4','COP1'};
U = upper(names);
inModel = ismember(U, model_genes);
fprintf('Scored genes: %s\n', strjoin(names(inModel)', ', '));
fprintf('Not in F2014 (excluded): %s\n', strjoin(names(~inModel)', ', '));

% Build the reference matrix in BINGO orientation: Gref(target, regulator)
Gref = false(nn);
for e = 1:size(ref,1)
    if ~ismember(ref{e,3}, use_kinds), continue, end
    if strcmp(ref{e,1},'EC'), regs = EC; else, regs = ref(e,1); end
    t = find(strcmp(U, ref{e,2}));
    for r = regs
        j = find(strcmp(U, r{1}));
        if ~isempty(t) && ~isempty(j) && t ~= j, Gref(t,j) = true; end
    end
end
mask = inModel(:) & inModel(:)' & ~eye(nn);    % pairs that can be scored
Gund = (Gref | Gref') & mask;                  % direction ignored
fprintf('Reference links among scored genes: %d directed, %d of %d pairs\n', ...
    nnz(Gref & mask), nnz(Gund), nnz(mask));

%% Metrics per prior and seed
fprintf('\n%-10s %-5s | %-6s %-6s %-6s %-6s | %-6s %-6s\n', 'Prior','seed', ...
    'AUROC','AUPR','prec','recall', 'AUROCu','precU');
res = zeros(3, nS, 6);
for p = 1:3
    for s = 1:nS
        P  = conf{p,s}(:,1:nn);
        sc = P(mask);  y = Gref(mask);  yu = Gund(mask);
        called = sc > thr;
        res(p,s,:) = [auroc(sc,y), aupr(sc,y), mean(y(called)), mean(called(y)), ...
                      auroc(sc,yu), mean(yu(called))];
        fprintf('%-10s %-5d | %.2f   %.2f   %.2f   %.2f   | %.2f   %.2f\n', ...
            priors(p).name, seeds(s), squeeze(res(p,s,:)));
    end
end
fprintf('\nMean (SD) over seeds\n');
lab = {'AUROC','AUPR','precision','recall','AUROC undirected','precision undirected'};
for m = 1:6
    fprintf('%-21s', lab{m});
    for p = 1:3, fprintf('  %-10s %.2f (%.2f)', priors(p).name, mean(res(p,:,m)), std(res(p,:,m))); end
    fprintf('\n');
end
fprintf('Random guessing: AUROC 0.50, AUPR %.2f\n', mean(Gref(mask)));

%% Each called link: in the reference, reversed, or not in the paper
for p = 1:3
    Pm = mean(cat(3, conf{p,:}), 3);  Pm = Pm(:,1:nn);
    [t, r] = find((Pm > thr) & mask);
    fprintf('\n=== %s (seed mean > %.2f): %d links among scored genes ===\n', priors(p).name, thr, numel(t));
    for q = 1:numel(t)
        if Gref(t(q),r(q)), tag = 'in paper';
        elseif Gref(r(q),t(q)), tag = 'reversed';
        else, tag = '-';
        end
        fprintf('  %-6s -> %-6s  P = %.2f  %s\n', names{r(q)}, names{t(q)}, Pm(t(q),r(q)), tag);
    end
end

%% Local functions (no toolboxes needed)
function a = auroc(s, y)
    y = logical(y(:)); s = s(:);
    if all(y) || ~any(y), a = NaN; return, end
    rk = tiedrank_(s);                         % ranks, ties share a value
    n1 = nnz(y); n0 = nnz(~y);
    a = (sum(rk(y)) - n1*(n1+1)/2) / (n1*n0);
end
function r = tiedrank_(s)
    [ss, i] = sort(s); r = zeros(size(s)); k = 1; n = numel(s);
    while k <= n
        m = k; while m < n && ss(m+1) == ss(k), m = m + 1; end
        r(i(k:m)) = (k+m)/2; k = m + 1;
    end
end
function a = aupr(s, y)
    y = logical(y(:)); s = s(:);
    if ~any(y), a = NaN; return, end
    [~, i] = sort(s, 'descend'); y = y(i);
    tp = cumsum(y); prec = tp ./ (1:numel(y))';
    a = sum(prec(y)) / nnz(y);                 % average precision
end