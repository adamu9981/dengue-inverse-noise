function [J, GW, gq, R, y, res] = conventional_loss(W, q, wt, P, N0, only)
% CONVENTIONAL_LOSS  Loss of a conventional PINN for the dengue model: all states are network outputs and all equations are residuals.
%   wt  8 weights of the mean-square residuals;   N0  features and baseline (from run_conventional)
%   only (optional): 0 gradient without residuals, j gradient of residual j alone (for the balancing of gradients)
%   R   mean-square residual,  y  noise at the weekly nodes,  res  sum of squares of each residual
T = P.nd+1; n = sqrt(size(N0.X,2)); o = ones(T,1); wd = numel(W{2});
h1 = tanh(N0.X*W{1}+o*W{2}); v = N0.dX*W{1}; s1 = 1-h1.^2; d1 = s1.*v; h2 = tanh(h1*W{3}+o*W{4}); u = d1*W{3}; s2 = 1-h2.^2; d2 = s2.*u;
F = [h2 N0.X/n]; dF = [d2 N0.dX/n]; O = N0.off+F*W{5}+o*W{6}; D = N0.doff+dF*W{5};
tr = traits_dengue(q(17),P); e = equations(O,D,q,tr,P); res = sum(e.r.^2,1)'; R = sum(res)/T/8; wm = max(wt); dat = 1;
if nargin > 5, dat = only == 0; wt = zeros(8,1); wm = 0; if only > 0, wt(only) = 1; end, end
l = log(P.scale*(P.B*e.f)); [L1,dl] = nb_loss(P.Ck,l,q(9)); th = exp(q(5)); sd = exp(q(6)); et = exp(q(7)); w = exp(-q(8)); y = O(P.node,9); [z,rr,L2] = ou_innovations(y,th,sd);
s0 = 1/(1+exp(-q(10))); c0 = exp(q(12)); ic = [e.s(1)-s0, O(1,2)-q(11), O(1,7)-q(12), O(1,8)-et*c0]; W4 = 1e4*wm;
J = dat*(L1+L2+.5*sum(((q-P.pm)./P.ps).^2))+.5*wt'*res+.5*W4*sum(ic.^2); if nargout < 2, return; end
% derivatives in the outputs (Ob) and in their time derivatives (Db)
mu = 1/25550; nu = P.gam+mu; r = bsxfun(@times,e.r,wt'); K = tr.k+tr.m; Ob = zeros(T,9); Db = Ob; f = e.f; s = e.s; ss = s.*(1-s);
fb = r(:,1)*1e4.*f-r(:,2).*e.a2/nu-r(:,7)*100.*e.a7*w+dat*(P.B'*(dl./exp(l)*P.scale)).*f;                      % in ln f
Db(:,1) = r(:,1)*1e4.*ss; Ob(:,1) = r(:,1)*1e4.*ss.*((1-2*s).*D(:,1)+mu)+fb.*(1-s); Db(:,2) = r(:,2)/nu; Ob(:,2) = r(:,2).*e.a2/nu-r(:,3).*e.a3./K;
t3 = r(:,3)./K.*tr.bb.*e.i./e.E(:,1); Db(:,3) = r(:,3)./K; Ob(:,3) = r(:,3).*e.a3./K; Ob(:,3:5) = Ob(:,3:5)+bsxfun(@times,t3,e.E); Ob(:,6) = t3.*e.iv+fb;
for j = 4:5, a = r(:,j)./K; Db(:,j) = a; Ob(:,j-1) = Ob(:,j-1)-a.*e.a4(:,j-3); Ob(:,j) = Ob(:,j)+a.*e.a4(:,j-3); end
a = r(:,6)./tr.m; Db(:,6) = a; Ob(:,5) = Ob(:,5)-a.*e.a6; Ob(:,6) = Ob(:,6)+a.*e.a6; Db(:,7) = 100*r(:,7); Ob(:,7) = 100*r(:,7).*e.a7*w-30*th*et*r(:,8).*e.c;
Db(:,8) = 30*r(:,8); Ob(:,8) = 30*th*r(:,8)-fb; Ob(:,9) = fb; Ob(1,1) = Ob(1,1)+W4*ic(1)*ss(1); Ob(1,2) = Ob(1,2)+W4*ic(2); Ob(1,7) = Ob(1,7)+W4*ic(3); Ob(1,8) = Ob(1,8)+W4*ic(4);
sg = sd*sqrt(1-rr^2); yb = [z(1)/sd; z(2:end)/sg]; yb(1:end-1) = yb(1:end-1)-rr*z(2:end)/sg; Ob(P.node,9) = Ob(P.node,9)+dat*yb;
% network
A = W{5}(1:wd,:)'; hb = Ob*A; db = Db*A; ub = s2.*db; zb = s2.*(hb-2*h2.*u.*db); G5 = F'*Ob+dF'*Db; G3 = h1'*zb+d1'*ub; g4 = sum(zb,1);
hb = zb*W{3}'; db = ub*W{3}'; vb = s1.*db; z1 = s1.*(hb-2*h1.*v.*db); GW = {N0.X'*z1+N0.dX'*vb,sum(z1,1),G3,g4,G5,sum(Ob,1)}; if nargout < 3, return; end
% parameters
gq = (q-P.pm)./P.ps.^2; gq(1) = gq(1)+sum(fb); gq(2) = gq(2)+fb'*P.R; gq(3) = gq(3)+fb'*P.T; gq(4) = gq(4)-fb'*P.Z; gq(13:16) = gq(13:16)+P.S'*fb; h = 1e-4;
[~,~,a] = ou_innovations(y,th*exp(h),sd); [~,~,b] = ou_innovations(y,th*exp(-h),sd); gq(5) = gq(5)+(a-b)/(2*h)+30*th*(r(:,8)'*(O(:,8)-et*e.c));
[~,~,a] = ou_innovations(y,th,sd*exp(h)); [~,~,b] = ou_innovations(y,th,sd*exp(-h)); gq(6) = gq(6)+(a-b)/(2*h);
gq(7) = gq(7)-30*th*et*(r(:,8)'*e.c)-W4*ic(4)*et*c0; gq(8) = gq(8)+100*w*(r(:,7)'*(e.a7-1)); gq(9) = gq(9)+(nb_loss(P.Ck,l,q(9)+h)-nb_loss(P.Ck,l,q(9)-h))/(2*h);
gq(10) = gq(10)-W4*ic(1)*s0*(1-s0); gq(11) = gq(11)-W4*ic(2); gq(12) = gq(12)-W4*(ic(3)+ic(4)*et*c0); a = [0 0]; sn = [1 -1];
for k = 1:2, x = equations(O,D,q,traits_dengue(q(17)+sn(k)*h,P),P); a(k) = .5*sum(x.r.^2,1)*wt+nb_loss(P.Ck,log(P.scale*(P.B*x.f)),q(9)); end, gq(17) = gq(17)+(a(1)-a(2))/(2*h);
end
function e = equations(O, D, q, tr, P)
mu = 1/25550; nu = P.gam+mu; th = exp(q(5)); et = exp(q(7)); w = exp(-q(8)); e.s = 1./(1+exp(-O(:,1))); e.i = exp(O(:,2)); e.E = exp(O(:,3:5)); e.iv = exp(O(:,6)); e.c = exp(O(:,7));
lM = q(1)+q(2)*P.R+q(3)*P.T-q(4)*P.Z+P.S*q(13:16); e.f = exp(tr.lab+lM+O(:,9)-O(:,8)).*e.iv.*e.s; K = tr.k+tr.m;
e.a2 = e.f./e.i; e.a3 = tr.bb.*e.i.*(1-sum(e.E,2)-e.iv)./e.E(:,1); e.a4 = bsxfun(@times,tr.k,e.E(:,1:2)./e.E(:,2:3)); e.a6 = tr.k.*e.E(:,3)./e.iv; e.a7 = P.K*e.f./e.c;
e.r = [(e.s.*(1-e.s).*D(:,1)-mu*(1-e.s)+e.f)*1e4, (D(:,2)-e.a2+nu)/nu, (D(:,3)-e.a3)./K+1, (D(:,4)-e.a4(:,1))./K+1, (D(:,5)-e.a4(:,2))./K+1, ...
    (D(:,6)-e.a6)./tr.m+1, (D(:,7)-(e.a7-1)*w)*100, (D(:,8)+th*(O(:,8)-et*e.c))*30];
end
