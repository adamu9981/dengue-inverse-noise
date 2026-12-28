function run_recruitment()
% RUN_RECRUITMENT  Robustness check with explicit mosquito recruitment (assumption A3), fitted with the nonlinear solver (slow).
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); P = setup_dengue('recruit',true); [~,R] = fitted_variant('main');
S = solver_fit(P,R.q); q = S.q; fprintf('loss %.2f  1/theta %.0f  sqrt(v) %.2f  eta %.2f  tau_c %.0f\n',S.loss,exp(-q(5)),exp(q(6)),exp(q(7)),exp(q(8)));
save(fullfile(results_folder(),'recruitment.mat'),'S');
end
