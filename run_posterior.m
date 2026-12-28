function run_posterior(name, chains, nwarm, ns)
% RUN_POSTERIOR  Posterior distribution by Hamiltonian Monte Carlo (Table 9 of the paper).
%   run_posterior                      reference model, 8 chains of 7000 iterations (several hours)
%   run_posterior('main',1:2,500,1500) a shorter run
%   run_posterior('no_control',1:4)    also 'constant_traits', 'reporting03', 'infectious9'
% Results: results/posterior_<name>.mat; for the reference model also the data of Figure 4.
addpath(fullfile(fileparts(mfilename('fullpath')),'core'));
if nargin < 1, name = 'main'; end, if nargin < 2, chains = 1:4+4*strcmp(name,'main'); end, if nargin < 3, nwarm = 1000; end, if nargin < 4, ns = 6000; end
[P,R] = fitted_variant(name); S = posterior_dengue(P,R,chains,nwarm,ns); f = find(P.free)'; nc = numel(chains);
D = zeros(17,2); for j = f, [D(j,1),D(j,2)] = chain_diagnostics(reshape(S.q(:,j,:),[],nc)); end
fprintf('\nLargest R-hat %.3f, smallest effective sample size %.0f\n',max(D(f,1)),min(D(f,2)));
th = max(1,round(ns*nc/600)); i = 1:th:ns; Q = []; G = []; for c = 1:nc, Q = [Q; S.q(i,:,c)]; G = [G; S.g(i,:,c)]; end %#ok<AGROW>
n = size(Q,1); l = zeros(n,1); tr = traits_dengue(R.q(17),P); T0 = mean(tr.T(1:P.nd)); r = zeros(n,4);
for k = 1:n, l(k) = log_det_A(Q(k,:)',G(k,:)',P); r(k,:) = regime_dengue(Q(k,:)',T0,P); end
W = exp(l-max(l)); W = W/sum(W); fprintf('ln det A: standard deviation %.2f; weighting keeps %.0f%% of the effective sample size\n',std(l),100/sum(W.^2)/n);
s0 = 1./(1+exp(-Q(:,10))); show = {'1/theta (days)',exp(-Q(:,5)),'sqrt(v)',exp(Q(:,6)),'eta',exp(Q(:,7)),'tau_c (days)',exp(Q(:,8)),'alpha_Z',Q(:,4), ...
    'tau_T (days)',exp(Q(:,17)),'alpha_T',Q(:,3),'alpha_R',Q(:,2),'s_h(0)',s0,'R0',r(:,1),'control effect E',r(:,2),'period (years)',r(:,4), ...
    'M0',exp(Q(:,1)),'phi',exp(Q(:,9)),'i_h(0)',exp(Q(:,11)),'c(0)',exp(Q(:,12)),'beta_1',Q(:,13),'beta_1p',Q(:,14),'beta_2',Q(:,15),'beta_2p',Q(:,16)};
fprintf('%-20s %10s   %s\n','Quantity','median','95% interval');
for k = 1:2:numel(show), x = show{k+1}; u = isfinite(x); v = weighted_quantile(x(u),W(u)/sum(W(u)),[.5 .025 .975]); fprintf('%-20s %10.4g   %.4g to %.4g\n',show{k},v); end
cyc = sum(W.*(r(:,3) > 0)); fprintf('Probability of cycles %.3f\n',cyc);
% 60 weighted draws for the forecasts
set_seed(7); w = W; ix = zeros(1,60); for k = 1:60, ix(k) = find(cumsum(w)/sum(w) >= rand,1); w(ix(k)) = 0; end
Z = zeros(P.N,60); for k = 1:60, q = Q(ix(k),:)'; s = dengue_states(q,G(ix(k),:)',P); Z(:,k) = ou_innovations(s.y,exp(q(5)),exp(q(6))); end
draws = struct('q',Q(ix,:)','z',Z); lneta = reshape(S.q(:,7,:),ns,nc); info = S.info;
save(fullfile(results_folder(),['posterior_' name '.mat']),'Q','G','W','r','D','draws','lneta','info','T0','cyc');
if strcmp(name,'main'), figure4_data(P,R,Q,G,r,T0); end
end
function figure4_data(P, R, Q, G, r, T0)
mid = P.t0+P.oend-P.len/2; k = P.keep; t_cases = mid; cases = P.C./P.len*7; used = double(k); t_fit = mid(k); fitted = R.fitted./P.len(k)*7;
m = min(size(Q,1),200); ix = round(linspace(1,size(Q,1),m)); Y = zeros(m,P.N); X = zeros(m,P.nd+1);
for j = 1:m, s = dengue_states(Q(ix(j),:)',G(ix(j),:)',P); Y(j,:) = s.y'; X(j,:) = s.xc'; end
p = [.025 .5 .975]; t_noise = P.t0+P.node-1; noise = quantiles(Y,p); d = 1:7:P.nd+1; t_control = P.t0+d'-1; control = quantiles(100*(1-exp(X(:,d))),p);
recovery = exp(-Q(:,5)); effect = r(:,2); cycles = double(r(:,3) > 0); H = cell(1,3); tc = [100 365 1000];
for a = 1:3                                                                % Hopf curves at the posterior medians of the other parameters
    q = median(Q)'; q(8) = log(tc(a)); H{a} = zeros(2,0);
    for D = exp(linspace(log(20),log(400),40)), for et = exp(linspace(log(.02),log(60),160))
        q(5) = -log(D); q(7) = log(et); o = regime_dengue(q,T0,P); if o(3) > 0, H{a}(:,end+1) = [D; o(2)]; break; end
    end, end
end
hopf100 = H{1}; hopf365 = H{2}; hopf1000 = H{3};
save(fullfile(results_folder(),'fig_thailand_data.mat'),'t_cases','cases','used','t_fit','fitted','t_noise','noise','t_control','control','recovery','effect','cycles','hopf100','hopf365','hopf1000');
fprintf('Figure 4: run fig_thailand\n');
end
