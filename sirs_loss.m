function [J, gg, gq, S] = sirs_loss(q, g, P)
% SIRS_LOSS  Joint loss of the SIRS model for given log flux g at the weekly nodes, with gradients (adjoint method).
%   q = [ln R0, ln theta, ln sqrt(v), ln waning rate, ln phi, logit s(0), ln i(0)]
S = sirs_states(q,g,P); [L1,dl] = nb_loss(P.C,S.lmu,q(5)); th = exp(q(2)); sd = exp(q(3)); [z,r,L2] = ou_innovations(S.y,th,sd);
J = L1+L2+.5*sum(((q-P.pm)./P.ps).^2); if nargout < 2, return; end
s = sd*sqrt(1-r^2); yb = [z(1)/sd; z(2:end)/s]; yb(1:end-1) = yb(1:end-1)-r*z(2:end)/s; n = P.node; v = zeros(P.nd+1,1);
sb = v; sb(n) = -yb.*(S.s(n) > 1e-6)./max(S.s(n),1e-6); ib = v; ib(n) = -yb.*(S.i(n) > 1e-12)./max(S.i(n),1e-12);
back = @(r,v) flipud(filter(1,[1 -r],flipud(v))); F = S.F; ls = back(F(2,2),sb); li = back(F(1,1),ib+[F(2,1)*ls(2:end); 0]);
fb = P.B'*(dl./exp(S.lmu)*P.scale); fb(1:end-1) = fb(1:end-1)+S.a(1)*li(2:end)+S.a(2)*ls(2:end); fb(2:end) = fb(2:end)+S.b(1)*li(2:end)+S.b(2)*ls(2:end);
gg = P.Q'*(S.f.*fb)+yb; gq = (q-P.pm)./P.ps.^2; h = 1e-4; gq(1) = gq(1)-sum(yb);
[~,~,a] = ou_innovations(S.y,th*exp(h),sd); [~,~,b] = ou_innovations(S.y,th*exp(-h),sd); gq(2) = gq(2)+(a-b)/(2*h);
[~,~,a] = ou_innovations(S.y,th,sd*exp(h)); [~,~,b] = ou_innovations(S.y,th,sd*exp(-h)); gq(3) = gq(3)+(a-b)/(2*h);
gq(5) = gq(5)+(nb_loss(P.C,S.lmu,q(5)+h)-nb_loss(P.C,S.lmu,q(5)-h))/(2*h); s0 = 1/(1+exp(-q(6))); gq(6) = gq(6)+ls(1)*s0*(1-s0); gq(7) = gq(7)+li(1)*exp(q(7));
qp = q; qm = q; qp(4) = q(4)+h; qm(4) = q(4)-h; a = sirs_states(qp,g,P); b = sirs_states(qm,g,P); gq(4) = gq(4)+(sb'*(a.s-b.s)+ib'*(a.i-b.i))/(2*h);
end
