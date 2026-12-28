function [s, i] = humans_flux(q, f, P)
% HUMANS_FLUX  Susceptible and infected proportions for given daily flux f (columns allowed).
mu = 1/25550; nu = P.gam+mu; f0 = f(1:end-1,:); f1 = f(2:end,:); o = ones(1,size(f,2));
[r,a,b] = rk4_linear(-mu,-1); s = 1+filter(1,[1 -r],[(1/(1+exp(-q(10)))-1)*o; a*f0+b*f1]);
[r,a,b] = rk4_linear(-nu,1); i = filter(1,[1 -r],[exp(q(11))*o; a*f0+b*f1]);
end
