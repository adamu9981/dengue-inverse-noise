function run_recovery(series, with_solver)
% RUN_RECOVERY  Recovery of known parameters in 24 simulated series (Table 6 and Figure 3 of the paper).
%   run_recovery            network, nodal values, and network without evidence term (about 3 minutes per series)
%   run_recovery(1:24,true) also the reference method with the nonlinear solver (many hours in total)
% The simulated series are stored in data/simulated_dengue.mat (series 1-12: 1/theta = 20 days, 13-24: 45 days).
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); if nargin < 1, series = 1:24; end, if nargin < 2, with_solver = false; end
D = load(fullfile(fileparts(mfilename('fullpath')),'..','data','simulated_dengue.mat')); P0 = setup_dengue(); M = 3+with_solver;
E = nan(24,17,4); C = nan(24,4); L = nan(24,4); T = nan(24,4); lab = {'Network, with evidence term','Nodal values','Network, no evidence term','Numerical solver'};
sg = [.6 .4 .3 .22 .18 .15 .12 .1 .08 .06 .045 .03 .02]; JJ = nan(24,13); MM = JJ;
for s = series
    P = set_cases(P0,D.cases(:,s));
    for m = 1:M
        if m < 4, R = train_flux(P,'evidence',m < 3,'nodal',m == 2,'seed',D.seed(s),'verbose',false); y = R.y;
        else, R = solver_fit(P,start_values(P),50,false); y = ou_path(R.z,exp(R.q(5)),exp(R.q(6))); end
        E(s,:,m) = R.q'; c = corrcoef(y,D.noise(:,s)); C(s,m) = c(1,2); L(s,m) = R.loss; T(s,m) = R.seconds;
    end
    z = zeros(P.N,1);                                                      % loss as a function of the noise level, other parameters at their true values
    for k = 1:13, q = D.truth(:,s); q(6) = log(sg(k)); [F,z,~,J0] = laplace_solver(P,q,z); MM(s,k) = F; JJ(s,k) = J0+P.N*log(sg(k)); end
    fprintf('series %2d (1/theta = %2.0f): 1/theta %5.1f, sqrt(v) %.3f, eta %.2f, tau_c %4.0f | without evidence term sqrt(v) %.4f\n', ...
        s,D.recovery(s),exp(-E(s,5,1)),exp(E(s,6,1)),exp(E(s,7,1)),exp(E(s,8,1)),exp(E(s,6,3))); drawnow;
end
fprintf('\nRoot mean square error on the logarithmic scale\n%-8s %-30s %6s %8s %6s %6s %6s\n','1/theta','Method','theta','sqrt(v)','eta','tau_c','path');
for r = [20 45], for m = 1:M
    k = series(D.recovery(series) == r); if isempty(k), continue; end
    e = squeeze(E(k,5:8,m))-D.truth(5:8,k)'; if numel(k) == 1, e = reshape(E(k,5:8,m),1,[])-D.truth(5:8,k)'; end
    fprintf('%-8d %-30s %6.2f %8.2f %6.2f %6.2f %6.2f\n',r,lab{m},sqrt(mean(e.^2,1)),median(C(k,m)));
end, end
estimates = E; path_correlation = C; loss = L; seconds = T; joint = JJ; marginal = MM; %#ok<NASGU>
save(fullfile(results_folder(),'recovery.mat'),'estimates','path_correlation','loss','seconds','joint','marginal','sg','series');
fig_identifiability(D,E,JJ,MM,sg,series,with_solver);
end
function fig_identifiability(D, E, JJ, MM, sg, series, ws)
bl = [37 125 224]/255; og = [244 114 48]/255; fig = figure('Color','w','Units','centimeters','Position',[2 2 19 8]);
subplot(1,3,1); hold on; V = [.28 .11 .63 .70 .20 .58; .21 .09 .30 .36 .19 .48; .19 .08 .25 .32 .17 .45]; mk = 'osd'; cl = [132 185 243; 37 125 224; 15 58 120]/255; h = zeros(1,3);
for k = 1:3, h(k) = plot(V(k,:),1:6,mk(k),'Color',cl(k,:),'MarkerFaceColor',cl(k,:),'MarkerSize',5); end        % from run_precision (Table 5)
set(gca,'YDir','reverse','YTick',1:6,'YTickLabel',{'\theta','\surdv','\eta','\tau_c','\alpha_Z','\tau_T'},'XLim',[0 .78],'YLim',[-1.7 6.5]); xlabel('standard error'); title('(a)','FontWeight','normal');
legend(h,{'2019-2023','2016-2023','2016-2025'},'Location','northwest'); legend boxoff
subplot(1,3,2); hold on; plot([.5 4.5],[1 1],':','Color',[.4 .4 .4]); sgn = [-1 1 1 1]; h = [];
for a = 1:4, for r = 1:2
    rr = [20 45]; k = series(D.recovery(series) == rr(r)); if isempty(k), continue; end
    x = a+.4*(r-1.5)+.18*(rand(size(k))-.5); f = @(m) exp(sgn(a)*(E(k,4+a,m)'-D.truth(4+a,k)));
    if ws, plot(x,f(4),'o','MarkerSize',6,'Color',[.5 .5 .5]); end, c = [bl; og]; p = plot(x,f(1),'o','MarkerSize',3,'Color',c(r,:),'MarkerFaceColor',c(r,:)); if a == 1, h(end+1) = p; end %#ok<AGROW>
end, end
set(gca,'YScale','log','YLim',[.05 60],'YTick',[.1 .25 .5 1 2 4 8],'YTickLabel',{'0.1','0.25','0.5','1','2','4','8'},'XLim',[.5 4.5],'XTick',1:4,'XTickLabel',{'1/\theta','\surdv','\eta','\tau_c'}); ylabel('estimate / true value'); title('(b)','FontWeight','normal');
if numel(h) == 2, legend(h,{'1/\theta = 20 d','1/\theta = 45 d'},'Location','northwest'); legend boxoff; end
subplot(1,3,3); hold on; md = @(X) median(bsxfun(@minus,X(series,:),min(X(series,:),[],2)),1); j = md(JJ); m = md(MM); a = plot(sg,j-min(j),'--','Color',og,'LineWidth',1.5); b = plot(sg,m-min(m),'-','Color',bl,'LineWidth',1.5); plot([.22 .22],[0 680],':','Color',[.4 .4 .4]);
set(gca,'XScale','log','XLim',[.02 .6],'YLim',[0 680],'XTick',[.02 .05 .1 .2 .5],'XTickLabel',{'0.02','0.05','0.1','0.2','0.5'}); xlabel('noise standard deviation \surdv'); ylabel('loss above minimum'); title('(c)','FontWeight','normal'); legend([a b],{'joint loss','marginal loss'},'Location','northeast'); legend boxoff
save_figure(fig,'fig_identifiability.pdf',19,8);
end
