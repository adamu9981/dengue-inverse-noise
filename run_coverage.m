function run_coverage(series, nwarm, ns)
% RUN_COVERAGE  Coverage of the 95% credible intervals in the simulated series (two chains per series; about 20 minutes each).
% The samples are not weighted by det A here, as in the paper.
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); if nargin < 1, series = 1:24; end, if nargin < 2, nwarm = 800; end, if nargin < 3, ns = 3000; end
D = load(fullfile(fileparts(mfilename('fullpath')),'..','data','simulated_dengue.mat')); P0 = setup_dengue(); in = nan(24,17); rh = nan(24,1);
for s = series
    P = set_cases(P0,D.cases(:,s)); R = train_flux(P,'seed',D.seed(s),'verbose',false); S = posterior_dengue(P,R,1:2,nwarm,ns,false); r = zeros(1,17);
    for j = 1:17, x = reshape(S.q(:,j,:),[],2); v = quantiles(x(:),[.025 .975]); in(s,j) = D.truth(j,s) >= v(1) && D.truth(j,s) <= v(2); r(j) = chain_diagnostics(x); end
    rh(s) = max(r); fprintf('series %2d: %2d of 17 intervals contain the true value; largest R-hat %.3f\n',s,sum(in(s,:)),rh(s)); drawnow;
end
u = [1:8 10:17]; a = in(series,u); fprintf('Coverage without phi: %.0f%%\n',100*mean(a(:)));
for j = 1:17, fprintf('  %-14s %3.0f%%\n',P0.names{j},100*mean(in(series,j))); end
save(fullfile(results_folder(),'coverage.mat'),'in','rh','series');
end
