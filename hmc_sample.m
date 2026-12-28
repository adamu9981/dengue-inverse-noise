function [X, V, info] = hmc_sample(logpost, tr, n, nwarm, ns, target_shift, seed, verbose)
% HMC_SAMPLE  Hamiltonian Monte Carlo with step-size adaptation during the first nwarm iterations.
%   [v,gr] = logpost(u): negative log-posterior and gradient in the transformed variables u (n x 1)
%   x = tr(u): quantities to be stored
set_seed(seed); u = .7*randn(n,1); [v,gr] = logpost(u); le = log(target_shift/10); lb = le; Hb = 0; mu = log(target_shift);
x = tr(u); X = zeros(ns,numel(x)); V = zeros(ns,1); acc = 0; t0 = tic;
for i = 1:nwarm+ns
    if i <= nwarm, ep = exp(le); else, ep = exp(lb); end
    p = randn(n,1); L = min(max(ceil(1.6*(.6+.6*rand)/ep),3),40); h0 = v+.5*(p'*p); u1 = u; g1 = gr; v1 = v; p1 = p;
    for s = 1:L, p1 = p1-.5*ep*g1; u1 = u1+ep*p1; [v1,g1] = logpost(u1); p1 = p1-.5*ep*g1; if ~isfinite(v1), break; end, end
    a = exp(h0-v1-.5*(p1'*p1)); if ~isfinite(v1) || isnan(a), a = 0; end, a = min(1,a);
    if rand < a, u = u1; v = v1; gr = g1; end
    if i <= nwarm, Hb = (1-1/(i+10))*Hb+(.8-a)/(i+10); le = mu-sqrt(i)/.05*Hb; e = i^-.75; lb = e*le+(1-e)*lb;
    else, X(i-nwarm,:) = tr(u); V(i-nwarm) = v; acc = acc+a/ns; end
    if verbose && mod(i,500) == 0, fprintf('  iteration %5d  step %.3f  loss %.1f  (%.0f s)\n',i,ep,v,toc(t0)); drawnow; end
end
info = struct('acceptance',acc,'step',exp(lb),'seconds',toc(t0));
end
