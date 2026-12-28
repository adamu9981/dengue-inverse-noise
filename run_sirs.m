function run_sirs(series, chains)
% RUN_SIRS  Second test problem: SIRS model with OU noise in the transmission rate (Table 8 of the paper).
%   run_sirs           24 series, with and without the evidence term, and two chains of sampling (a few minutes per series)
%   run_sirs(1:24,0)   without sampling
% The simulated series are stored in data/simulated_sirs.mat (series 1-12: 1/theta = 20 days, 13-24: 45 days).
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); if nargin < 1, series = 1:24; end, if nargin < 2, chains = 2; end
D = load(fullfile(fileparts(mfilename('fullpath')),'..','data','simulated_sirs.mat')); E = nan(24,7); J = E; in = E; md = E; rh = nan(24,1);
for s = series
    [q,g,H,P] = sirs_fit(D.cases(:,s),true); E(s,:) = q'; J(s,:) = sirs_fit(D.cases(:,s),false)';
    fprintf('series %2d: with evidence term 1/theta %5.1f, sqrt(v) %.3f | without %.3g, %.4f',s,exp(-q(2)),exp(q(3)),exp(-J(s,2)),exp(J(s,3)));
    if chains > 0
        X = sirs_sample(q,g,H,P,chains); r = zeros(1,7);
        for j = 1:7, x = reshape(X(:,j,:),[],chains); v = quantiles(x(:),[.025 .5 .975]); in(s,j) = D.truth(j,s) >= v(1) && D.truth(j,s) <= v(3); md(s,j) = v(2); r(j) = chain_diagnostics(x); end
        rh(s) = max(r); fprintf(' | largest R-hat %.3f',rh(s));
    end
    fprintf('\n'); drawnow;
end
fprintf('\nRoot mean square error on the logarithmic scale\n%-8s %-22s %6s %6s %8s %6s   range of sqrt(v)\n','1/theta','Loss','R0','theta','sqrt(v)','wane');
for r = [20 45]
    k = series(D.recovery(series) == r); if isempty(k), continue; end
    X = {E,J}; lab = {'with evidence term','without'};
    for m = 1:2, e = X{m}(k,1:4)-D.truth(1:4,k)'; v = exp(X{m}(k,3)); fprintf('%-8d %-22s %6.2f %6.2f %8.2f %6.2f   %.2f-%.2f\n',r,lab{m},sqrt(mean(e.^2,1)),min(v),max(v)); end
end
if chains > 0, a = in(series,[1:4 6 7]); fprintf('Coverage of the 95%% intervals without phi: %.0f%%\n',100*mean(a(:))); end
with_evidence = E; without = J; posterior_median = md; save(fullfile(results_folder(),'sirs.mat'),'with_evidence','without','posterior_median','in','rh','series');
end
