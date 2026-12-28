function S = dengue_states(q, g, P)
% DENGUE_STATES  All states for given log flux g at the weekly nodes.
% Given the flux, the equations are linear and are solved in time order
% (fourth-order Runge-Kutta, daily steps).
nd = P.nd; mu = 1/25550; nu = P.gam+mu; n = P.ns; S.lf = P.Q*g; S.f = exp(S.lf); f0 = S.f(1:nd); f1 = S.f(2:nd+1);
[S.s, S.i] = humans_flux(q,S.f,P); S.xc = control_flux(q,S.f,P);
S.tr = traits_dengue(q(17),P); r = @(x) x(1:nd); S.td = struct('bb',r(S.tr.bb),'k',r(S.tr.k),'m',r(S.tr.m));
S.Is = stages(S.i(1:nd),f0,f1,nu); [S.X0, S.dX0] = mosquito_start(exp(q(11)),S.tr,n);
S.M = mosquito_matrix(S.Is,S.td,n); b = mosquito_step(zeros(nd,n+1),S.Is,S.td,1)';
x = S.M\[S.X0(:); b(:)]; S.X = reshape(x,n+1,nd+1)'; S.iv = S.X(:,n+1);
S.lmu = log(P.scale*(P.B*S.f)); nn = P.node;
S.y = S.lf(nn)-S.tr.lab(nn)-log_abundance(q,P)-log(max(S.iv(nn),1e-14))-log(max(S.s(nn),1e-6))-S.xc(nn);
end
function Is = stages(i, f0, f1, nu)                                       % prevalence at the Runge-Kutta stages
fm = (f0+f1)/2; i2 = i+.5*(f0-nu*i); i3 = i+.5*(fm-nu*i2); Is = [i i2 i3 i+(fm-nu*i3)];
end
function M = mosquito_matrix(Is, td, n)                                   % lower triangular matrix of the recursion
m = n+1; nd = size(Is,1); V = zeros(nd,m*m); r = zeros(1,m*m); c = r; k = 0;
for j = 1:m
    X = zeros(nd,m); X(:,j) = 1; V(:,k+(1:m)) = mosquito_step(X,Is,td,0); r(k+(1:m)) = 1:m; c(k+(1:m)) = j; k = k+m;
end
d = (0:nd-1)'*m; row = bsxfun(@plus,d+m,r); col = bsxfun(@plus,d,c); T = m*(nd+1);
M = speye(T)-sparse(row(:),col(:),V(:),T,T);
end
