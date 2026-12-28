function [E, gE, H, A, Jl] = evidence_term(q, g, P)
% EVIDENCE_TERM  1/2 ln det H - ln det(dy/dg) and its gradient in the parameters (g fixed).
%   H  Gauss-Newton Hessian matrix of the joint loss in g;   A = dy/dg;   Jl = d ln(mu)/dg
S = dengue_states(q,g,P); nd = P.nd; nn = P.node; N = P.N; nu = P.gam+1/25550;
F = full(spdiags(S.f,0,nd+1,nd+1)*P.Q); Q0 = full(P.Q(nn,:)); z = q; Jl = full(P.B*F); Jl = bsxfun(@times,Jl,P.scale*exp(-S.lmu));
[Ds,Di] = dhumans(F,P); f0 = F(1:nd,:); f1 = F(2:end,:); fm = (f0+f1)/2;                    % derivatives of the states in g
d1 = Di(1:nd,:); d2 = d1+.5*(f0-nu*d1); d3 = d1+.5*(fm-nu*d2); dI = {d1,d2,d3,d1+(fm-nu*d3)};
part = @(s) bsxfun(@rdivide,Ds(nn,:),max(s(nn),1e-6)); Xc = dcontrol(q,F,P); X0 = dvector(S,dI,P);
[E,H,A] = value(Q0-part(S.s)-X0-Xc,Jl,S.lmu,q); if nargout < 2, return; end
gE = zeros(numel(q),1); h = 1e-3; sg = [1 -1]; Y = Q0-part(S.s)-X0;
for j = [5:11 17:numel(q)]                                                 % the other parameters do not enter
    if ~P.free(j), continue; end
    v = [0 0];
    for k = 1:2
        z = q; z(j) = q(j)+sg(k)*h; Yp = Y; Xp = Xc;
        if any(j == [5 7 8 18]), Xp = dcontrol(z,F,P); end
        if j == 10, Yp = Q0-part(humans_flux(z,S.f,P))-X0; end
        if j == 11 || j == 17, Yp = Y+X0-dvector(dengue_states(z,g,P),dI,P); end
        v(k) = value(Yp-Xp,Jl,S.lmu,z);
    end
    gE(j) = (v(1)-v(2))/(2*h);
end
end
function [E, H, A] = value(A, Jl, lmu, q)
r = exp(-7*exp(q(5))); sd = exp(q(6)); ph = exp(q(9)); mu = exp(lmu);
Z = [A(1,:)/sd; (A(2:end,:)-r*A(1:end-1,:))/(sd*sqrt(1-r^2))]; W = bsxfun(@times,sqrt(mu*ph./(mu+ph)),Jl);
H = Z'*Z+W'*W; E = sum(log(diag(chol(H))))-sum(log(diag(A)));
end
function [s, i] = dhumans(F, P)
mu = 1/25550; nu = P.gam+mu; o = zeros(1,size(F,2)); f0 = F(1:end-1,:); f1 = F(2:end,:);
[r,a,b] = rk4_linear(-mu,-1); s = filter(1,[1 -r],[o; a*f0+b*f1]); [r,a,b] = rk4_linear(-nu,1); i = filter(1,[1 -r],[o; a*f0+b*f1]);
end
function X = dcontrol(q, F, P), X = control_flux(q,F,P,0); X = X(P.node,:); end
function X = dvector(S, dI, P)                                             % d ln i_v / dg at the nodes
nd = P.nd; m = P.ns+1; N = P.N; [~,St] = mosquito_step(S.X(1:nd,:),S.Is,S.td,1); R = zeros(m*(nd+1),N);
w = [1 2 2 1]/6; h = [.5 .5 1];
for s = 1:4                                                                % effect of the prevalence at stage s on the step
    K = zeros(nd,m); K(:,1) = S.td.bb.*(1-sum(St{s},2)); T = w(s)*K;
    for k = s+1:4, K = homogeneous(h(k-1)*K,S.Is(:,k),S.td); T = T+w(k)*K; end
    for j = 1:m, R(m+j:m:end,:) = R(m+j:m:end,:)+bsxfun(@times,T(:,j),dI{s}); end
end
U = S.M\R; X = bsxfun(@rdivide,U(m*P.node,:),max(S.iv(P.node),1e-14));
end
function D = homogeneous(X, i, td)
n = size(X,2)-1; D = zeros(size(X)); D(:,1) = -td.bb.*i.*sum(X,2)-(td.k+td.m).*X(:,1);
for j = 2:n, D(:,j) = td.k.*X(:,j-1)-(td.k+td.m).*X(:,j); end
D(:,n+1) = td.k.*X(:,n)-td.m.*X(:,n+1);
end
