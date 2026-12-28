function R = run_thailand()
% RUN_THAILAND  Fit of the dengue model to Thailand, 2016-2023 (about one to two minutes). Start here.
% Expected: loss about 2284.5, 1/theta 42 days, sqrt(v) 0.21, eta 0.38, tau_c 437 days.
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); [P,q0] = model_variant('main');
R = train_flux(P,'q0',q0); save(fullfile(results_folder(),'fit_main.mat'),'R'); q = R.q;
fprintf('\nLoss: joint %.2f + evidence %.2f = %.2f\n',R.joint,R.evidence,R.loss);
fprintf('Vector recovery time 1/theta     %6.0f days\nNoise standard deviation sqrt(v) %6.2f\n',exp(-q(5)),exp(q(6)));
fprintf('Control strength eta             %6.2f\nControl memory tau_c             %6.0f days\n',exp(q(7)),exp(q(8)));
fprintf('Effect of restrictions alpha_Z   %6.2f\nTemperature memory tau_T         %6.0f days\n',q(4),exp(q(17)));
% without the evidence term
J = train_flux(P,'q0',q0,'evidence',false,'verbose',false);
fprintf('Without the evidence term: 1/theta %.0f days, sqrt(v) %.3f\n',exp(-J.q(5)),exp(J.q(6)));
fig = figure('Color','w','Position',[100 100 900 420]); hold on; r = P.C./P.len*7; mid = P.t0+P.oend-P.len/2; k = P.keep;
plot(mid(k),r(k),'o','MarkerSize',3,'Color',[.5 .5 .5]); plot(mid(k),R.fitted./P.len(k)*7,'-','LineWidth',1.3,'Color',[.15 .49 .88]);
y = 2016:2024; set(gca,'XTick',datenum(y,1,1),'XTickLabel',cellstr(num2str(y')),'XLim',[P.t0 P.t0+P.nd]); ylabel('Cases per week'); legend({'reported','fitted'},'Location','northwest'); legend boxoff
save_figure(fig,'fit_thailand.pdf',22,10); if nargout == 0, clear R; end
end
