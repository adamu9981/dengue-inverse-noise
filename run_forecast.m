function run_forecast(models, step)
% RUN_FORECAST  Forecasts for 2024-2025 and their scores (Table 11 and Figure 5 of the paper).
%   run_forecast                                all methods, 26 dates of issue (several hours; needs run_posterior first)
%   run_forecast({'arima','season','walk','lstm'})   only the simpler methods (a few minutes)
%   run_forecast({'main','arima'},8)            a forecast every eight weeks
% Methods of this paper: main, no_control, constant_traits; with '_observed' the weather observed after the date of issue is used.
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); if nargin < 2, step = 4; end
if nargin < 1, models = {'main','no_control','constant_traits','arima','season','walk','lstm','main_observed','no_control_observed','constant_traits_observed','arima_climate_observed'}; end
D = read_data(); n = D.week; L = numel(n.total); lr = log(max(n.total,1)./n.days*7); k0 = find(n.stop <= datenum(2023,12,31),1,'last'); K = k0:step:L-4; keep = true(L,1);
for y = 2016:2027, d = n.stop-datenum(y,1,1)+1; keep(d >= -28 & d <= 8) = false; end
B = struct('n',n,'L',L,'lr',lr,'k0',k0,'K',K,'keep',keep); v = datevec(n.start); B.doy = n.start-datenum(v(:,1),1,1)+1+n.days/2; a = 2*pi*B.doy/365.25; B.S = [sin(a) cos(a) sin(2*a) cos(2*a)];
fd = fullfile(results_folder(),'forecasts.mat'); F = struct(); if exist(fd,'file'), s = load(fd); F = s.F; end
for m = 1:numel(models)
    t0 = tic; set_seed(m);
    switch models{m}
        case 'arima', X = arima(B,B.S); case 'arima_climate_observed', X = arima(B,[B.S climate(B,D.climate)]);
        case 'season', X = season(B); case 'walk', X = walk(B); case 'lstm', X = lstm(B); otherwise, X = dengue(B,models{m});
    end
    F.(models{m}) = struct('K',K,'X',{X}); save(fd,'F'); fprintf('%-26s done (%.0f s)\n',models{m},toc(t0)); drawnow;
end
score(B,F,models);
end
function X = to_cases(B, Y, k), h = size(Y,1); X = max(0,bsxfun(@times,exp(Y),B.n.days(k+(1:h))/7)); end
function l = known(B, k), m = find(B.keep & (1:B.L)' <= k); l = interp1(m,B.lr(m),min(max((1:k)',m(1)),m(end))); end          % series known at week k
function X = season(B)                                                     % reported cases of the same season, 2016-2023
X = cell(size(B.K)); u = (1:B.L)' <= B.k0;
for j = 1:numel(B.K), k = B.K(j); H = min(52,B.L-k); Y = zeros(H,2000);
    for h = 1:H, d = abs(B.doy(k+h)-B.doy); d = min(d,365.25-d); p = B.lr(u & B.keep & d <= 17); if isempty(p), p = B.lr(u & d <= 17); end, Y(h,:) = p(ceil(rand(1,2000)*numel(p))); end
    X{j} = to_cases(B,Y,k); end
end
function X = walk(B)
X = cell(size(B.K)); f = known(B,B.k0);
for j = 1:numel(B.K), k = B.K(j); H = min(52,B.L-k); l = known(B,k); Y = zeros(H,2000);
    for h = 1:H, p = f(1+h:end)-f(1:end-h); Y(h,:) = l(end)+p(ceil(rand(1,2000)*numel(p)))'.*sign(rand(1,2000)-.5); end, X{j} = to_cases(B,Y,k); end
end
function X = arima(B, S)
y = B.lr; y(~B.keep) = NaN; u = 1:B.k0; M = arima_fit(y(u),S(u,:)); fprintf('ARIMA order (%d,%d,%d), AIC %.1f\n',M.order,M.aic); [ar,ma] = arma_coefficients(M.a,M.p,M.q); if M.d == 0, S = [ones(B.L,1) S]; end
r = y-S*M.beta; X = cell(size(B.K));
for j = 1:numel(B.K), k = B.K(j); H = min(52,B.L-k); [~,~,m,C,T,Q] = arima_filter(r(1:k),ar,ma,M.d); Z = [1 zeros(1,numel(m)-1)]; if M.d == 1, Z(2) = 1; end, Y = zeros(H,2000);
    for h = 1:H, m = T*m; C = T*C*T'+Q; Y(h,:) = S(k+h,:)*M.beta+Z*m+sqrt(M.s2*(Z*C*Z'))*randn(1,2000); end, X{j} = to_cases(B,Y,k); end
end
function E = climate(B, c)                                                 % lagged temperature and rainfall, and slowly varying temperature
t = B.n.start-c.start(1)+B.n.days/2; x = (0:numel(c.T)-1)'*7+3.5; at = @(v,l) interp1(x,v,min(max(t-l,x(1)),x(end))); a = 1-exp(-7/199); w = filter(a,[1 -(1-a)],c.T,(1-a)*c.T(1)); E = [at(c.T,56) at(c.R,56) at(w,0)]; u = 1:B.k0;
E = bsxfun(@rdivide,bsxfun(@minus,E,mean(E(u,:))),std(E(u,:),1));
end
function X = lstm(B)                                                       % host-only SIR model; its transmission rate is extrapolated by an LSTM
sc = 7*.1*6.6e7; mu = 1/25550; nu = .2+mu; days = B.n.days; b0 = transmission(smooth(known(B,B.k0)),days,sc); mb = mean(b0); sb = std(b0,1); z = (b0-mb)/sb; W = 26; J = (W+1:numel(z))'; n = numel(J); XX = zeros(n,W,3);
for t = 1:W, i = J-W+t-1; XX(:,t,1) = z(i); XX(:,t,2) = B.S(i+1,1); XX(:,t,3) = B.S(i+1,2); end
Y = z(J); va = J-1 > numel(z)-78; P = cell(1,5); rs = []; for s = 1:5, P{s} = lstm_train(XX(~va,:,:),Y(~va),XX(va,:,:),Y(va),s-1); rs = [rs; lstm_predict(P{s},XX)-Y]; end %#ok<AGROW>
rs = rs-mean(rs); X = cell(size(B.K)); set_seed(0);
for j = 1:numel(B.K)
    k = B.K(j); H = min(52,B.L-k); [b,s,i] = transmission(smooth(known(B,k)),days,sc); Z = ones(500,1)*((b(end-W+1:end)-mb)/sb)'; s = s*ones(500,1); i = i*ones(500,1); Y = zeros(H,500);
    for h = 1:H
        c = min(k+h-W+1:k+h,B.L); F = zeros(500,W,3); F(:,:,1) = Z(:,end-W+1:end); F(:,:,2) = ones(500,1)*B.S(c,1)'; F(:,:,3) = ones(500,1)*B.S(c,2)'; x = zeros(500,1);
        for m = 1:5, g = (m-1)*100+(1:100); x(g) = lstm_predict(P{m},F(g,:,:)); end
        x = x+rs(ceil(rand(500,1)*numel(rs))); Z = [Z x]; be = exp(x*sb+mb); inc = 0; %#ok<AGROW>
        for d = 1:days(k+h), f = min(be.*s.*i,.3*s); inc = inc+f; s = s+mu*(1-s)-f; i = i+f-nu*i; end, Y(h,:) = log(max(inc/days(k+h)*sc,1e-3))';
    end
    X{j} = to_cases(B,Y,k);
end
end
function s = smooth(l), s = l; for j = 1:numel(l), s(j) = mean(l(max(1,j-3):j)); end, end                                    % mean of the last four weeks
function [b, s, i] = transmission(l, days, sc)
mu = 1/25550; nu = .2+mu; s = .5; i = exp(l(1))/sc/nu; b = zeros(numel(l),1);
for t = 1:numel(l), f = exp(l(t))/sc; j = i*exp(-nu*days(t))+f/nu*(1-exp(-nu*days(t))); b(t) = log(f/(s*(i+j)/2)); s = s+days(t)*(mu*(1-s)-f); i = j; end
end
function X = dengue(B, name)                                               % 60 posterior draws x 40 noise paths, updated with the cases known at the date of issue
obs = numel(name) > 9 && strcmp(name(end-8:end),'_observed'); base = name; if obs, base = name(1:end-9); end
f = fullfile(results_folder(),['posterior_' base '.mat']); if ~exist(f,'file'), error('Run run_posterior(''%s'') first.',base); end
s = load(f); q = s.draws.q; z0 = s.draws.z; nd = size(q,2); X = cell(size(B.K)); n = B.n;
for j = 1:numel(B.K)
    k = B.K(j); od = n.stop(k); en = n.stop(find(n.stop <= od+371,1,'last')); a = {'stop',datestr(en,'yyyy-mm-dd')}; if ~obs, a = [a {'season_after',od}]; end
    P = model_variant(base,a{:}); C = P.C; C(k+1:end) = 0; P.keep(k+1:end) = false; P = set_cases(P,C); N = P.N; z = [z0; zeros(600,nd)]; z = z(1:N,:); ZZ = zeros(N,nd*40);
    [~,mode,H] = laplace_solver(P,q,z,1e-2,true); z0 = mode;                            % the next date starts from this solution
    for c = 1:nd, ZZ(:,(c-1)*40+(1:40)) = bsxfun(@plus,mode(:,c),chol(H{c})\randn(N,40)); end
    M = simulate_paths(P,q,ou_path(mode,exp(q(5,:)),exp(q(6,:)))); u = P.keep; ok = mean(abs(log(bsxfun(@rdivide,M(u,:),max(C(u),1)))),1) < .25;
    Q = kron(q,ones(1,40)); mu = simulate_paths(P,Q,ou_path(ZZ,exp(Q(5,:)),exp(Q(6,:)))); mu = mu(k+1:min(k+52,P.no),:); c = find(kron(double(ok),ones(1,40)) & all(isfinite(mu),1)); x = zeros(size(mu,1),numel(c));
    for i = 1:numel(c), x(:,i) = random_counts(mu(:,c(i)),exp(Q(9,c(i)))); end, X{j} = x; fprintf('  %s: issued %s, %d of %d draws used\n',name,datestr(od,'dd mmm yyyy'),sum(ok),nd); drawnow;
end
end
function score(B, F, models)
G = [1 4; 5 13; 14 26; 27 52; 1 52]; lab = {'1-4','5-13','14-26','27-52','all'}; C = B.n.total; T = struct();
for m = 1:numel(models)
    f = F.(models{m}); a = zeros(0,5);
    for j = 1:numel(f.K), k = f.K(j); X = log(f.X{j}+1); for h = 1:size(X,1), if B.keep(k+h)
        x = sort(X(h,:)); o = log(C(k+h)+1); s = numel(x); q = quantiles(x',[.025 .975]); a(end+1,:) = [k h mean(abs(x-o))-sum((2*(1:s)-s-1).*x)/s^2 o >= q(1) && o <= q(2) 0]; end, end, end %#ok<AGROW>
    T.(models{m}) = a;
end
fprintf('\nMean CRPS of log cases by horizon (weeks), and coverage of the 95%% intervals\n%-26s',''); fprintf('%7s',lab{:}); fprintf('%10s\n','coverage');
for m = 1:numel(models), a = T.(models{m}); fprintf('%-26s',models{m}); for g = 1:5, u = a(:,2) >= G(g,1) & a(:,2) <= G(g,2); fprintf('%7.2f',mean(a(u,3))); end, fprintf('%9.0f%%\n',100*mean(a(:,4))); end
if any(strcmp(models,'main')), set_seed(0); A = T.main;                    % block bootstrap over the dates of issue
    for m = 1:numel(models), if strcmp(models{m},'main'), continue; end, b = T.(models{m}); K = unique(A(:,1)); if numel(K) < 6 || size(b,1) ~= size(A,1), continue; end
        d = zeros(numel(K),1); for j = 1:numel(K), d(j) = mean(A(A(:,1) == K(j),3))-mean(b(b(:,1) == K(j),3)); end, n = numel(d); r = zeros(4000,1);
        for i = 1:4000, s = ceil(rand(floor(n/6)+1,1)*n)-1; x = mod(bsxfun(@plus,s,0:5)',n)+1; r(i) = mean(d(x(1:n))); end, fprintf('main - %-24s %+.3f (%+.2f to %+.2f)\n',models{m},mean(d),quantiles(r,[.025 .975])); end
end
save(fullfile(results_folder(),'forecast_scores.mat'),'T'); all6 = {'main','no_control','arima','season','walk','lstm'}; if all(ismember(all6,models)), figure5_data(B,F,T,all6); end
end
function figure5_data(B, F, T, names)
n = B.n; k0 = B.k0; mid = n.start+(n.stop-n.start)/2; j = (k0-30:B.L)'; t_rep = mid(j); rep = n.total(j)./n.days(j)*7; horizon = (1:52)'; S = struct(); p = [.05 .25 .5 .75 .95]; K = F.main.K; c = min(14,numel(K));
s = @(a) bsxfun(@times,F.main.X{a},7./n.days(K(a)+(1:size(F.main.X{a},1)))); q1 = quantiles(s(1)',p); t1 = mid(K(1)+(1:size(q1,2))); q2 = quantiles(s(c)',p); t2 = mid(K(c)+(1:size(q2,2))); key = {'main','noeta','arma','clim','rw','lstm'};
for m = 1:6, a = T.(names{m}); g = nan(52,1); for h = 1:52, x = a(a(:,2) == h,3); if ~isempty(x), g(h) = mean(x); end, end, v = g; for h = 1:52, w = g(max(1,h-1):min(52,h+1)); v(h) = mean(w(isfinite(w))); end, S.(['crps_' key{m}]) = v; end
S.t_rep = t_rep; S.rep = rep; S.horizon = horizon; S.t1 = t1; S.q1 = q1; S.t2 = t2; S.q2 = q2; save(fullfile(results_folder(),'fig_forecast_data.mat'),'-struct','S'); fprintf('Figure 5: run fig_forecast\n');
end
