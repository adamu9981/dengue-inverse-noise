function S = sirs_states(q, g, P, F0)
% SIRS_STATES  States of the SIRS model for given log flux; with F0 (daily derivatives of the flux) the derivatives of the states instead.
w = exp(q(4)); [F,a,b] = rk4_linear([-P.ga 0; -w -w],[1; -1]);              % variables: i and s-1
if nargin > 3, f = F0; o = zeros(1,size(f,2)); i0 = o; s0 = o; else, S.f = exp(P.Q*g); f = S.f; i0 = exp(q(7)); s0 = 1/(1+exp(-q(6)))-1; end
f0 = f(1:end-1,:); f1 = f(2:end,:); S.i = filter(1,[1 -F(1,1)],[i0; a(1)*f0+b(1)*f1]); S.s = filter(1,[1 -F(2,2)],[s0; F(2,1)*S.i(1:end-1,:)+a(2)*f0+b(2)*f1]);
if nargin > 3, return; end
S.s = S.s+1; S.F = F; S.a = a; S.b = b; S.lmu = log(P.scale*(P.B*f)); n = P.node; S.y = g-q(1)-log(P.ga)-log(max(S.s(n),1e-6))-log(max(S.i(n),1e-12));
end
