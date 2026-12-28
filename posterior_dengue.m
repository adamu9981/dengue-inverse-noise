function S = posterior_dengue(P, R, chains, nwarm, ns, verbose)
% POSTERIOR_DENGUE  Sampling of all parameters and of the flux path, started from a fit R of train_flux.
%   S.q  ns x 17 x chains,  S.g  ns x N x chains
if nargin < 6, verbose = true; end
q0 = R.q; g0 = R.g; f = find(P.free); nq = numel(f); N = P.N; [~,~,H] = evidence_term(q0,g0,P); Hgq = zeros(N,17); h = 1e-4;
for j = f(:)', a = q0; b = q0; a(j) = a(j)+h; b(j) = b(j)-h; [~,ga] = joint_loss(a,g0,P); [~,gb] = joint_loss(b,g0,P); Hgq(:,j) = (ga-gb)/(2*h); end
B = -(H\Hgq); [~,z] = laplace_solver(P,q0,zeros(N,1)); I = fisher_information(P,q0,z)+diag(1./P.ps.^2);
Lq = zeros(17,nq); C = inv(I(f,f)); Lq(f,:) = chol((C+C')/2)'; Lg = inv(chol(H)); BL = B*Lq;     % linear transformation of the variables
S = struct('q',zeros(ns,17,numel(chains)),'g',zeros(ns,N,numel(chains)),'loss',zeros(ns,numel(chains)));
for c = 1:numel(chains)
    if verbose, fprintf('Chain %d\n',chains(c)); end
    [X,V,info] = hmc_sample(@post,@(u) [q0+Lq*u(1:nq); g0+BL*u(1:nq)+Lg*u(nq+1:end)]',nq+N,nwarm,ns,.8,100+chains(c),verbose);
    S.q(:,:,c) = X(:,1:17); S.g(:,:,c) = X(:,18:end); S.loss(:,c) = V; S.info(c) = info;
end
    function [v,gu] = post(u)
        q = q0+Lq*u(1:nq); g = g0+BL*u(1:nq)+Lg*u(nq+1:end);
        if any(abs(q-q0) > 60*P.ps), v = Inf; gu = 0*u; return; end
        [v,gg,gq] = joint_loss(q,g,P); gu = [Lq'*gq+BL'*gg; Lg'*gg];
    end
end
