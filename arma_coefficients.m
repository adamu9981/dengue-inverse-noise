function [ar, ma] = arma_coefficients(a, p, q)
% ARMA_COEFFICIENTS  Stationary AR and invertible MA coefficients from unrestricted numbers (partial autocorrelations).
ar = pacf(a(1:p)); ma = -pacf(a(p+(1:q)));
end
function f = pacf(a), r = tanh(a(:)'); f = zeros(1,0); for k = 1:numel(r), f = [f-r(k)*fliplr(f) r(k)]; end, end
