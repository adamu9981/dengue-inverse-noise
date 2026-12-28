function R = solver_fit(P, q, maxit, verbose)
% SOLVER_FIT  Reference method: quasi-Newton minimisation of the marginal loss with finite-difference gradients.
if nargin < 3, maxit = 50; end, if nargin < 4, verbose = true; end
free = find(P.free); np = numel(free); ps = P.ps(free); t0 = tic;
[F,z] = laplace_solver(P,q,zeros(P.N,1)); g = grad(P,q,z,free); H = metric(P,q,z,free); small = 0; p = q(free);
for n = 1:maxit
    d = -H*g; d = d*min(1,.5/max(abs(d)./ps)); if d'*g > 0, q(free) = p; H = metric(P,q,z,free); d = -H*g; d = d*min(1,.5/max(abs(d)./ps)); end
    s = 1; ok = false;
    while s > 1e-3
        q(free) = p+s*d; try, [F2,z2] = laplace_solver(P,q,z); catch, F2 = Inf; end
        if isfinite(F2) && F2 < F+1e-4*s*(d'*g), ok = true; break; end, s = s/2.5;
    end
    if ~ok, if small, break; end, small = 1; q(free) = p; H = metric(P,q,z,free); continue; end
    g2 = grad(P,q,z2,free); y = g2-g; v = s*d; if y'*v > 1e-8, r = 1/(y'*v); A = eye(np)-r*(v*y'); H = A*H*A'+r*(v*v'); end
    stop = F-F2 < .01 && small; small = F-F2 < .01; p = p+v; F = F2; z = z2; g = g2;
    if verbose, fprintf('iteration %2d  loss %.2f  (%.0f s)\n',n,F,toc(t0)); drawnow; end
    if stop, break; end
end
q(free) = p; R = struct('q',q,'z',z,'loss',F,'iterations',n,'seconds',toc(t0));
end
function g = grad(P,q,z,free)
np = numel(free); Q = q*ones(1,2*np); for j = 1:np, Q(free(j),j) = q(free(j))+.01; Q(free(j),np+j) = q(free(j))-.01; end
F = zeros(1,2*np); for b = 1:9:2*np, k = b:min(b+8,2*np); F(k) = laplace_solver(P,Q(:,k),z*ones(1,numel(k)),1e-4); end   % in groups, to save memory
g = (F(1:np)-F(np+1:end))'/.02;
end
function H = metric(P,q,z,free)
try, H = inv(sub(fisher_information(P,q,z)+diag(1./P.ps.^2),free)); if any(~isfinite(H(:))), error('x'); end, catch, H = diag(P.ps(free).^2*.05); end
end
function A = sub(A,f), A = A(f,f); end
