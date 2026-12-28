function run_regime()
% RUN_REGIME  Dynamical regime of the fitted model and of its variants (no noise, mean effective temperature).
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); [P,R] = fitted_variant('main'); tr = traits_dengue(R.q(17),P); T0 = mean(tr.T(1:P.nd));
fprintf('Mean effective temperature %.2f C\n',T0); r = regime_dengue(R.q,T0,P); fprintf('Best fit: R0 %.2f, control effect %.2f, stable %d, period %.1f years\n',r(1),r(2),r(3) < 0,r(4));
for d = 20:5:2000, q = R.q; q(5) = -log(d); r = regime_dengue(q,T0,P); if r(3) > 0, fprintf('Cycles would appear for 1/theta above about %d days\n',d); break; end, end
for m = [1 2 3 5 10 20], q = R.q; q(7) = q(7)+log(m); r = regime_dengue(q,T0,P); fprintf('eta x %2d: control effect %.2f, stable %d\n',m,r(2),r(3) < 0); end
end
