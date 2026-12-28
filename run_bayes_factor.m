function run_bayes_factor(stop, etas, nwarm, ns)
% RUN_BAYES_FACTOR  Bayes factor for reactive control by thermodynamic integration over ln(eta) (several hours).
%   run_bayes_factor               2016-2023 (needs run_posterior first)
%   run_bayes_factor('2025-12-31') all ten years (samples the ten-year posterior first)
% d ln Z / d ln eta is the posterior mean of -dJ/d ln eta at fixed eta. The samples are taken without the factor det A;
% the factor E[det A | control] / E[det A | almost no control] corrects for this at the end.
addpath(fullfile(fileparts(mfilename('fullpath')),'core'));
if nargin < 1, stop = '2023-12-31'; end, if nargin < 2, etas = [.003 .01 .03 .07 .12]; end, if nargin < 3, nwarm = 800; end, if nargin < 4, ns = 3000; end
full = 'main'; if ~strcmp(stop,'2023-12-31'), full = 'ten_years'; end
f = fullfile(results_folder(),['posterior_' full '.mat']); if ~exist(f,'file'), run_posterior(full); end
s = load(f); x = s.lneta; l0 = []; [~,k0] = min(etas); d = zeros(numel(etas),2);
for k = 1:numel(etas)
    P = setup_dengue('stop',stop); q0 = start_values(P); q0(7) = log(etas(k)); P.pm(7) = q0(7); P.free(7) = false;
    R = train_flux(P,'q0',q0,'verbose',false); S = posterior_dengue(P,R,1:2,nwarm,ns,false);
    for c = 1:2, i = 1:15:ns; v = zeros(numel(i),1); for j = 1:numel(i), [~,~,gq] = joint_loss(S.q(i(j),:,c)',S.g(i(j),:,c)',P); v(j) = gq(7); end, d(k,c) = -mean(v); end
    if k == k0, for c = 1:2, for j = round(linspace(1,ns,min(ns,200))), l0(end+1) = log_det_A(S.q(j,:,c)',S.g(j,:,c)',P); end, end, end %#ok<AGROW>
    fprintf('eta %.3f   d ln Z / d ln eta = %.3f and %.3f (two chains)\n',etas(k),d(k,:)); drawnow;
end
P = setup_dengue('stop',stop); n = size(s.Q,1); l1 = zeros(1,n); for j = 1:n, l1(j) = log_det_A(s.Q(j,:)',s.G(j,:)',P); end
lm = @(v) log(mean(exp(v-max(v))))+max(v); corr = lm(l1)-lm(l0); fprintf('Correction for det A: factor %.2f\n',exp(corr));
m = mean(d,2); l = log(etas(:)); lz = [m(1); m(1)+cumsum((m(2:end)+m(1:end-1))/2.*diff(l))];            % ln Z(eta) - ln Z(0)
y = x(1:10:end,:); y = y(:); bw = std(y)*numel(y)^(-1/5); k = find(etas > .05);
for j = k
    post = mean(exp(-.5*((l(j)-y)/bw).^2))/(bw*sqrt(2*pi)); prior = exp(-.5*((l(j)-log(.5))/1.5)^2)/(1.5*sqrt(2*pi));
    fprintf('evaluated at eta = %.2f: Bayes factor %.1f\n',etas(j),exp(corr+lz(j)-log(post/prior)));
end
save(fullfile(results_folder(),['bayes_factor_' full '.mat']),'etas','d','lz','corr');
end
