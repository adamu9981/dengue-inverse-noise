function [x, c] = control_flux(q, f, P, c0)
% CONTROL_FLUX  Control memory c and its effect x (equal to -d in the paper) for given daily flux f (columns allowed).
% With c0 = 0 the result is the linear part, used for derivatives.
if nargin < 4, c0 = exp(q(12)); end
th = exp(q(5)); if numel(q) > 17, th = exp(q(18)); end
et = exp(q(7)); w = exp(-q(8)); [F,a,b] = rk4_linear([-w 0; -th*et -th],[w*P.K; 0]);
f0 = f(1:end-1,:); f1 = f(2:end,:); o = ones(1,size(f,2));
c = filter(1,[1 -F(1,1)],[c0*o; a(1)*f0+b(1)*f1]);
x = filter(1,[1 -F(2,2)],[-et*c0*o; F(2,1)*c(1:end-1,:)+a(2)*f0+b(2)*f1]);
end
