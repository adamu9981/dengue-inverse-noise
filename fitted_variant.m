function [P, R] = fitted_variant(name, verbose)
% FITTED_VARIANT  Load the stored fit of a variant, or compute and store it.
if nargin < 2, verbose = false; end
[P,q0] = model_variant(name); f = fullfile(results_folder(),['fit_' name '.mat']);
if exist(f,'file'), s = load(f); R = s.R; return; end
R = train_flux(P,'q0',q0,'verbose',verbose); save(f,'R');
end
