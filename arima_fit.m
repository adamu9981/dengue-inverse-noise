function M = arima_fit(y, X)
% ARIMA_FIT  Regression with ARIMA(p,d,q) errors; missing values (NaN) allowed. The order is chosen by AIC.
% Exact likelihood by the Kalman filter; regression coefficients and variance are eliminated analytically.
M.aic = Inf; opt = optimset('Display','off','MaxFunEvals',4000,'MaxIter',4000,'TolX',1e-6,'TolFun',1e-6);
for d = 0:1, for p = 0:3, for q = 0:2
    f = @(a) nll(a,y,X,p,d,q); a = zeros(1,p+q);
    if p+q > 0, best = Inf; for s = [0 .5 -.5], b0 = a; if p > 0, b0(1) = s+1*(d == 0); else, b0(1) = s; end, [b,v] = fminsearch(f,b0,opt); if v < best, best = v; a = b; end, end, end
    v = f(a); k = p+q+size(X,2)+(d == 0)+1; if 2*v+2*k < M.aic, M = struct('aic',2*v+2*k,'p',p,'d',d,'q',q,'a',a); end
end, end, end
[~,M.beta,M.s2] = nll(M.a,y,X,M.p,M.d,M.q); M.order = [M.p M.d M.q];
end
function [v, b, s2] = nll(a, y, X, p, d, q)
[ar,ma] = arma_coefficients(a,p,q); if d == 0, X = [ones(size(y)) X]; end
[E,F] = arima_filter([y X],ar,ma,d); u = find(isfinite(E(:,1))); if d == 1, u = u(2:end); end        % the first value initialises the level
w = 1./sqrt(F(u)); A = bsxfun(@times,E(u,2:end),w); r = E(u,1).*w; b = A\r; e = r-A*b; n = numel(r); s2 = (e'*e)/n; v = .5*(n*log(2*pi*s2)+n+sum(log(F(u)))); if ~isfinite(v), v = 1e10; end
end
