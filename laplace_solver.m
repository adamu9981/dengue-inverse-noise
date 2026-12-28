function [F, Z, H, J0] = laplace_solver(P, Q, Z, tol, fast)
% LAPLACE_SOLVER  Marginal loss by Laplace's method, computed with the nonlinear model (no network, no flux formulation).
%   Q  17 x G parameter vectors, Z  N x G starting values of the standardised noise. The G problems are solved together.
%   F  marginal loss, Z  most probable noise, H  Hessian matrices (cell), J0  joint loss for the standardised noise
% With fast = true the derivatives come from the flux formulation, at the start and again near the solution (used for the forecasts);
% the standard deviations of the noise then differ by less than 1%.
if nargin < 4, tol = 1e-5; end, if nargin < 5, fast = false; end
G = size(Q,2); N = P.N; k = P.keep; C = P.Ck; [v,L] = value(P,Q,Z); H = cell(1,G); J = H; act = true(1,G); last = false(1,G); new = act;
for it = 1:60
    A = find(act); if isempty(A), break; end, m = numel(A); D = zeros(N,m);
    if fast && it > 1 && mod(it,5) == 1, new(A) = true; end
    if any(new(A)), b = A(new(A)); J(b) = jacobians(P,Q(:,b),Z(:,b),fast); end
    for a = 1:m
        i = A(a); ph = exp(Q(9,i)); mu = exp(L(:,i)); g = (C-mu)*ph./(ph+mu); w = mu*ph./(mu+ph);
        H{i} = eye(N)+J{i}'*bsxfun(@times,w,J{i}); D(:,a) = H{i}\(J{i}'*g-Z(:,i));
    end
    s = ones(1,m); [nv,nL] = value(P,Q(:,A),Z(:,A)+D); bad = nv < v(A)-tol/10;
    while any(bad)
        s(bad) = s(bad)/2; b = find(bad & s > 1e-4); if isempty(b), break; end
        [nv(b),nL(:,b)] = value(P,Q(:,A(b)),Z(:,A(b))+bsxfun(@times,D(:,b),s(b))); bad = false(1,m); bad(b) = nv(b) < v(A(b))-tol/10;
    end
    Z(:,A) = Z(:,A)+bsxfun(@times,D,s); done = abs(nv-v(A)) < tol; v(A) = nv; L(:,A) = nL;
    if fast, act(A(done & last(A))) = false; new = false(1,G); new(A(done & ~last(A))) = true; last(A(done)) = true; else, act(A(done)) = false; end
end
F = -v; J0 = -v;
for a = 1:G, p = .5*sum(((Q(:,a)-P.pm)./P.ps).^2); F(a) = F(a)+sum(log(diag(chol(H{a}))))+p; J0(a) = J0(a)+p; end
end
function J = jacobians(P, Q, Z, fast)                                      % d ln(mu)/dz, by finite differences unless fast
G = size(Q,2); N = P.N; h = 1e-3; J = cell(1,G);
if fast
    [~,g] = simulate_paths(P,Q,ou_path(Z,exp(Q(5,:)),exp(Q(6,:))));
    for a = 1:G, sd = exp(Q(6,a)); J{a} = flux_jacobian(Q(:,a),g(:,a),P)*(ou_path(eye(N),exp(Q(5,a)),sd)+sd^2/2); end
    return;
end
for b = 1:10:G
    i = b:min(b+9,G); m = numel(i); ZZ = kron(Z(:,i),ones(1,N+1)); for a = 1:m, c = (a-1)*(N+1)+1+(1:N); ZZ(:,c) = ZZ(:,c)+h*eye(N); end
    if m == 1, q = Q(:,i); else, q = kron(Q(:,i),ones(1,N+1)); end
    L = log(simulate_paths(P,q,ou_path(ZZ,exp(q(5,:)),exp(q(6,:))))); L = L(P.keep,:);
    for a = 1:m, c = (a-1)*(N+1)+1; J{i(a)} = bsxfun(@minus,L(:,c+(1:N)),L(:,c))/h; end
end
end
function [v, L] = value(P, Q, Z)
L = log(simulate_paths(P,Q,ou_path(Z,exp(Q(5,:)),exp(Q(6,:))))); L = L(P.keep,:); v = zeros(1,size(Q,2));
for a = 1:size(Q,2), v(a) = -nb_loss(P.Ck,L(:,a),Q(9,a))-.5*sum(Z(:,a).^2); if ~isfinite(v(a)), v(a) = -1e30; end, end
end
