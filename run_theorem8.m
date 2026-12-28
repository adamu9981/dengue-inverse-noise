function run_theorem8()
% RUN_THEOREM8  Numerical check of Theorem 8 (signal-to-noise threshold), and its extension to autocorrelated noise.
addpath(fullfile(fileparts(mfilename('fullpath')),'core')); set_seed(0); g = exp(linspace(-6,4,200001))'; fprintf('Independent noise, measurement error s = 1, 20000 values\n');
fprintf('%8s %8s %14s %14s %12s\n','ratio','true','local minimum','formula','marginal');
for r = [1 2 2.8 3.2 4 6 10 30 100]
    C = sqrt(r)*randn(20000,1)+randn(20000,1); S = mean(C.^2); J = S./(2*(1+g.^2))+log(g); k = minima(J); a = NaN; if ~isempty(k), a = g(k(1)); end
    f = NaN; if S > 4, f = (sqrt(S)+sqrt(S-4))/2; end, [~,m] = min(S./(2*(1+g.^2))+.5*log(1+g.^2)); fprintf('%8.1f %8.3f %14.3f %14.3f %12.3f\n',r,sqrt(r),a,f,g(m));
end
fprintf('\nAutocorrelated noise, 400 values: smallest ratio with a local minimum, and estimate / true value at a ratio of 10\n');
g = exp(linspace(-7,3,4001))'; R = exp(linspace(-6,3,400)); n = 400;
for c = [0 .3 .6 .8 .9]
    K = eye(n); if c > 0, K = c.^abs(bsxfun(@minus,(1:n)',1:n)); end, l = eig(K)'; D = 1+g.^2*l; Jr = @(r) mean(bsxfun(@rdivide,1+r*l,2*D),2)+log(g);
    a = NaN; for r = R, if ~isempty(minima(Jr(r))), a = r; break; end, end, k = minima(Jr(10)); fprintf('correlation %.1f: %.2f, %.3f\n',c,a,g(k(1))/sqrt(10));
end
end
function k = minima(J), k = find(J(2:end-1) < J(1:end-2) & J(2:end-1) < J(3:end))+1; end
