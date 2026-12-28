function [E, gE, H] = sirs_evidence(q, g, P)
% SIRS_EVIDENCE  Evidence term of the SIRS model, its gradient in the parameters, and the Hessian matrix in g.
[E,H] = value(q,g,P); gE = zeros(7,1); if nargout < 2, return; end
h = 1e-3; for j = 2:7, a = q; b = q; a(j) = a(j)+h; b(j) = b(j)-h; gE(j) = (value(a,g,P)-value(b,g,P))/(2*h); end
end
function [E, H] = value(q, g, P)
S = sirs_states(q,g,P); F = full(spdiags(S.f,0,P.nd+1,P.nd+1)*P.Q); D = sirs_states(q,g,P,F); n = P.node; N = P.N;
A = eye(N)-bsxfun(@rdivide,D.s(n,:),max(S.s(n),1e-6))-bsxfun(@rdivide,D.i(n,:),max(S.i(n),1e-12)); Jl = bsxfun(@times,full(P.B*F),P.scale*exp(-S.lmu));
r = exp(-7*exp(q(2))); sd = exp(q(3)); Z = [A(1,:)/sd; (A(2:end,:)-r*A(1:end-1,:))/(sd*sqrt(1-r^2))]; [~,~,w] = nb_loss(P.C,S.lmu,q(5)); W = bsxfun(@times,sqrt(w),Jl);
H = Z'*Z+W'*W; E = sum(log(diag(chol(H))))-sum(log(diag(A)));
end
