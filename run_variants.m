function run_variants(names)
% RUN_VARIANTS  Model comparison and robustness (Table 10 of the paper), about one to two minutes per variant.
addpath(fullfile(fileparts(mfilename('fullpath')),'core'));
if nargin < 1, names = {'main','stages1','stages6','no_control','immediate_temperature','constant_traits','no_yearly_pattern','no_covid','school', ...
    'without_pandemic','reporting03','reporting05','reporting20','infectious9','lag4weeks','lag12weeks','short_life','separate_recovery'}; end
[Pm,Rm] = fitted_variant('main'); pr = @(P,R) .5*sum(((R.q-P.pm)./P.ps).^2); L0 = Rm.loss; l0 = L0-pr(Pm,Rm);
fprintf('%-24s %3s %9s %9s %8s %8s %6s %7s %8s\n','Variant','d','d loglik','d loss','1/theta','sqrt(v)','eta','tau_c','alpha_Z');
for k = 1:numel(names)
    [P,R] = fitted_variant(names{k}); q = R.q;
    fprintf('%-24s %3d %+9.1f %+9.1f %8.0f %8.2f %6.2f %7.0f %8.2f\n',names{k},sum(P.free),R.loss-pr(P,R)-l0,R.loss-L0,exp(-q(5)),exp(q(6)),exp(q(7)),exp(q(8)),q(4));
end
fprintf('(Differences are not meaningful for without_pandemic, where fewer data are used.)\n');
end
