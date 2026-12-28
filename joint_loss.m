function [J, gg, gq, S] = joint_loss(q, g, P)
% JOINT_LOSS  Data term + OU law of the path + prior, with gradients in g and in the parameters.
% The gradient is computed by the adjoint method.
S = dengue_states(q,g,P); [L1,dl] = nb_loss(P.Ck,S.lmu,q(9)); th = exp(q(5)); sd = exp(q(6));
[z,r,L2] = ou_innovations(S.y,th,sd); J = L1+L2+.5*sum(((q-P.pm)./P.ps).^2); if nargout < 2, return; end
nd = P.nd; nn = P.node; n = P.ns; mu = 1/25550; nu = P.gam+mu;
s = sd*sqrt(1-r^2); yb = [z(1)/sd; z(2:end)/s]; yb(1:end-1) = yb(1:end-1)-r*z(2:end)/s;   % dJ/dy at the nodes
xb = zeros(nd+1,1); xb(nn) = yb; back = @(r,v) flipud(filter(1,[1 -r],flipud(v))); fb = zeros(nd+1,1);
% mosquitoes
m = n+1; v = zeros(m,nd+1); v(m,:) = (-xb.*(S.iv > 1e-14)./max(S.iv,1e-14))'; lam = reshape(S.M'\v(:),m,nd+1)';
di = stage_gradient(S.X(1:nd,:),S.Is,S.td,lam(2:end,:));
% prevalence: from its value at the stages to its value at the start of the day and to the flux
c2 = 1-nu/2; c3 = 1-nu/2*c2; c4 = 1-nu*c3; ib = [di*[1; c2; c3; c4]; 0];
a0 = [.5; .25-nu/4; .5-nu*(.25-nu/4)]; a1 = [0; .25; .5-nu/4];
fb(1:nd) = fb(1:nd)+di(:,2:4)*a0; fb(2:end) = fb(2:end)+di(:,2:4)*a1;
[R,a,b] = rk4_linear(-nu,1); li = back(R,ib); fb = push(fb,a,b,li);
[R,a,b] = rk4_linear(-mu,-1); ls = back(R,-xb.*(S.s > 1e-6)./max(S.s,1e-6)); fb = push(fb,a,b,ls);
% control
thc = th; if numel(q) > 17, thc = exp(q(18)); end
et = exp(q(7)); w = exp(-q(8)); [F,a,b] = rk4_linear([-w 0; -thc*et -thc],[w*P.K; 0]);
lx = back(F(2,2),-xb); lc = back(F(1,1),[F(2,1)*lx(2:end); 0]); fb = push(push(fb,a(1),b(1),lc),a(2),b(2),lx);
fb = fb+P.B'*(dl./exp(S.lmu)*P.scale); gg = P.Q'*(S.f.*fb+xb);
% parameters
gq = (q-P.pm)./P.ps.^2; h = 1e-4;
gq(1) = gq(1)-sum(yb); gq(2) = gq(2)-yb'*P.R(nn); gq(3) = gq(3)-yb'*P.T(nn); gq(4) = gq(4)+yb'*P.Z(nn);
gq(13:16) = gq(13:16)-P.S(nn,:)'*yb;
[~,~,p1] = ou_innovations(S.y,th*exp(h),sd); [~,~,p2] = ou_innovations(S.y,th*exp(-h),sd); gq(5) = gq(5)+(p1-p2)/(2*h);
[~,~,p1] = ou_innovations(S.y,th,sd*exp(h)); [~,~,p2] = ou_innovations(S.y,th,sd*exp(-h)); gq(6) = gq(6)+(p1-p2)/(2*h);
gq(9) = gq(9)+(nb_loss(P.Ck,S.lmu,q(9)+h)-nb_loss(P.Ck,S.lmu,q(9)-h))/(2*h);
id = [5 7 8 12]; if numel(q) > 17, id = [18 7 8 12]; end
for j = id
    qp = q; qm = q; qp(j) = q(j)+h; qm(j) = q(j)-h; gq(j) = gq(j)-xb'*(control_flux(qp,S.f,P)-control_flux(qm,S.f,P))/(2*h);
end
s0 = 1/(1+exp(-q(10))); gq(10) = gq(10)+ls(1)*s0*(1-s0); gq(11) = gq(11)+(li(1)+lam(1,:)*S.dX0(:))*exp(q(11));
v = [0 0]; sg = [1 -1];                                                    % temperature memory
for k = 1:2
    t = traits_dengue(q(17)+sg(k)*h,P); X0 = mosquito_start(exp(q(11)),t,n);
    td = struct('bb',t.bb(1:nd),'k',t.k(1:nd),'m',t.m(1:nd));
    X1 = mosquito_step(S.X(1:nd,:),S.Is,td,1); v(k) = sum(sum(lam(2:end,:).*X1))+lam(1,:)*X0(:)-xb'*t.lab;
end
gq(17) = gq(17)+(v(1)-v(2))/(2*h);
end
function fb = push(fb, a, b, l), fb(1:end-1) = fb(1:end-1)+a*l(2:end); fb(2:end) = fb(2:end)+b*l(2:end); end
function di = stage_gradient(X, Is, td, L)                                 % derivative of sum(L.*X1) in the stage prevalences
[~,St] = mosquito_step(X,Is,td,1); w = [1 2 2 1]/6; h = [.5 .5 1]; di = zeros(size(Is)); G = 0;
for s = 4:-1:1
    V = w(s)*L; if s < 4, V = V+h(s)*G; end
    di(:,s) = td.bb.*(1-sum(St{s},2)).*V(:,1); G = rate_transposed(V,Is(:,s),td);
end
end
function G = rate_transposed(V, i, td)
n = size(V,2)-1; c = -td.bb.*i.*V(:,1); G = zeros(size(V));
for j = 1:n, G(:,j) = c-(td.k+td.m).*V(:,j)+td.k.*V(:,j+1); end
G(:,n+1) = c-td.m.*V(:,n+1);
end
