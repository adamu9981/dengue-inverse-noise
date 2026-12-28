function run_conventional(series, methods)
% RUN_CONVENTIONAL  Conventional PINNs, in which all states are network outputs (Table 7 of the paper); 5 to 15 minutes per run.
%   run_conventional               all six versions for the eight series of the paper
%   run_conventional(13,{'w1'})    one version for one series
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); if nargin < 1, series = [1:4 13:16]; end
if nargin < 2, methods = {'w1','w100','w1e4','increasing','balanced','w100_noise_known'}; end
D = load(fullfile(fileparts(mfilename('fullpath')),'..','data','simulated_dengue.mat')); P0 = setup_dengue(); nm = numel(methods); E = nan(24,17,nm); C = nan(24,nm);
for m = 1:nm, for s = series
    P = set_cases(P0,D.cases(:,s)); t0 = tic; [q,y,R] = fit(P,methods{m},D.seed(s)); E(s,:,m) = q'; c = corrcoef(y,D.noise(:,s)); C(s,m) = c(1,2);
    fprintf('%-17s series %2d: sqrt(v) %.4f  1/theta %9.3g  eta %.2f  tau_c %5.0f  residual %.4f  path %.2f  (%.0f s)\n',methods{m},s,exp(q(6)),exp(-q(5)),exp(q(7)),exp(q(8)),sqrt(R),C(s,m),toc(t0)); drawnow;
end, end
fprintf('\nRoot mean square errors on the logarithmic scale\n%-17s %6s %6s %6s %6s\n','Method','theta','eta','tau_c','path');
for m = 1:nm, e = zeros(numel(series),3); for k = 1:numel(series), e(k,:) = E(series(k),[5 7 8],m)-D.truth([5 7 8],series(k))'; end, fprintf('%-17s %6.2f %6.2f %6.2f %6.2f\n',methods{m},sqrt(mean(e.^2,1)),median(C(series,m))); end
estimates = E; path_correlation = C; save(fullfile(results_folder(),'conventional.mat'),'estimates','path_correlation','methods','series');
end
function [q, y, R] = fit(P, method, seed)
steps = 15000; if any(strcmp(method,{'increasing','balanced'})), steps = 20000; end, warm = 3000; T = P.nd; nf = 128; wd = 64; set_seed(seed);
t = (0:T)'/7; per = exp(log(2)+rand(1,nf)*(log(2*T/7)-log(2))); om = 2*pi./per; ph = 2*pi*rand(1,nf); a = bsxfun(@plus,t*om,ph); N0.X = sqrt(2)*cos(a); N0.dX = -sqrt(2)*bsxfun(@times,sin(a),om/7);   % derivative per day
q = start_values(P); S = dengue_states(q,P.off,P); [x,c] = control_flux(q,S.f,P);       % baseline: states integrated from the smoothed reported incidence
N0.off = [log(S.s./(1-S.s)) log(S.i) log(S.X) log(max(c,1e-3)) -x zeros(T+1,1)]; [~,N0.doff] = gradient(N0.off);
W = {randn(nf,wd)/sqrt(nf),zeros(1,wd),randn(wd,wd)/sqrt(wd),zeros(1,wd),.05*randn(wd+nf,9)/sqrt(wd+nf),zeros(1,9)}; mW = cell(1,6); vW = mW; for k = 1:6, mW{k} = 0*W{k}; vW{k} = mW{k}; end
mq = zeros(17,1); vq = mq; b1 = .9; b2 = .99; sc = P.ps.*[.3 .1 .1 .3 .5 .5 .6 .6 1 .6 .3 .6 .3 .3 .2 .2 1]'; wt = ones(8,1);
switch method, case 'w100', wt = 100*wt; case 'w1e4', wt = 1e4*wt; case 'w100_noise_known', wt = 100*wt; q(6) = log(.22); sc(6) = 0; end
fl = @(G) [G{1}(:); G{2}(:); G{3}(:); G{4}(:); G{5}(:); G{6}(:)];
for n = 1:steps
    if mod(n-1,100) == 0
        if strcmp(method,'increasing'), wt = 10^(4*min(1,(n-1)/(.7*steps)))*ones(8,1);
        elseif strcmp(method,'balanced')
            [~,G] = conventional_loss(W,q,wt,P,N0,0); g0 = max(abs(fl(G))); w = zeros(8,1); for j = 1:8, [~,G] = conventional_loss(W,q,wt,P,N0,j); w(j) = g0/(mean(abs(fl(G)))+1e-12); end
            wt = min(max(.9*wt+.1*w,1e-2),1e6);
        end
    end
    [~,G,gq] = conventional_loss(W,q,wt,P,N0); gn = 0; for k = 1:6, gn = gn+sum(G{k}(:).^2); end, gn = max(1,sqrt(gn)/1e4);                    % gradient clipping
    if n <= 500, a = 1e-4+(3e-3-1e-4)*(n-1)/500; else, a = 2e-5+(3e-3-2e-5)*.5*(1+cos(pi*(n-501)/(steps-500))); end
    for k = 1:6, g = G{k}/gn; mW{k} = b1*mW{k}+(1-b1)*g; vW{k} = b2*vW{k}+(1-b2)*g.^2; W{k} = W{k}-a*(mW{k}/(1-b1^n))./(sqrt(vW{k}/(1-b2^n))+1e-8); end
    g = gq.*sc; mq = b1*mq+(1-b1)*g; vq = b2*vq+(1-b2)*g.^2;
    if n > warm
        m = n-warm; if m <= 1000, a = 1e-2*(m-1)/1000; else, a = 1e-4+(1e-2-1e-4)*.5*(1+cos(pi*(m-1001)/(steps-warm-1000))); end
        q = q-a*sc.*(mq/(1-b1^n))./(sqrt(vq/(1-b2^n))+1e-8);
    end
end
[~,~,~,R,y] = conventional_loss(W,q,wt,P,N0);
end
