function run_precision(nsim)
% RUN_PRECISION  Attainable standard errors for three observation windows (Table 5 of the paper), a few minutes.
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); if nargin < 1, nsim = 48; end          % the paper used 16 series
q = reference_values(45); win = {'2019-01-01','2023-12-31'; '2016-01-03','2023-12-31'; '2016-01-03','2025-12-31'};
fprintf('%-14s %6s %8s %6s %6s %8s %6s %8s %8s %6s\n','Window','theta','sqrt(v)','eta','tau_c','alpha_Z','ln M0','alpha_R','alpha_T','tau_T');
for w = 1:3
    P = setup_dengue('start',win{w,1},'stop',win{w,2}); se = zeros(nsim,17); set_seed(0);
    pr = 1./P.ps.^2; pr([1:9 13:16]) = 0;                                  % priors only for the initial state and tau_T
    for s = 1:nsim
        z = randn(P.N,1); I = fisher_information(P,q,z); se(s,:) = sqrt(diag(inv(I+diag(pr))))';
    end
    m = median(se,1); fprintf('%s-%s      %6.2f %8.2f %6.2f %6.2f %8.2f %6.2f %8.2f %8.2f %6.2f\n',win{w,1}(1:4),win{w,2}(1:4),m([5 6 7 8 4 1 2 3 17]));
end
end
