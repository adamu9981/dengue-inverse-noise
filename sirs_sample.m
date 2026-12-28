function X = sirs_sample(q0, g0, H, P, chains)
% SIRS_SAMPLE  Hamiltonian Monte Carlo for the SIRS model (3300 iterations per chain, 800 of them for adaptation).
N = P.N; Hq = zeros(N,7); h = 1e-4; for j = 1:7, a = q0; b = q0; a(j) = a(j)+h; b(j) = b(j)-h; [~,ga] = sirs_loss(a,g0,P); [~,gb] = sirs_loss(b,g0,P); Hq(:,j) = (ga-gb)/(2*h); end
B = -(H\Hq); V = zeros(7); for i = 1:7, e = zeros(7,1); e(i) = .05*P.ps(i); V(:,i) = (slope(q0+e)-slope(q0-e))/(2*e(i)); end
V = (V+V')/2; [E,w] = eig(V); V = E*diag(1./max(diag(w),.3))*E'; Lq = chol((V+V')/2)'; Lg = inv(chol(H)); BL = B*Lq; X = zeros(2500,7,chains);
for c = 1:chains, X(:,:,c) = hmc_sample(@post,@(u) (q0+Lq*u(1:7))',7+N,800,2500,1,c,false); end
    function d = slope(q)                                                  % gradient of the marginal loss along the conditional mode
        g = g0+B*(q-q0); [~,gg,gq] = sirs_loss(q,g,P); [~,gE] = sirs_evidence(q,g,P); t = 1e-3; r = zeros(7,1);
        for k = 1:7, r(k) = (sirs_evidence(q,g+t*B(:,k),P)-sirs_evidence(q,g-t*B(:,k),P))/(2*t); end, d = gq+gE+B'*gg+r;
    end
    function [v,gu] = post(u)
        q = q0+Lq*u(1:7); g = g0+BL*u(1:7)+Lg*u(8:end); [v,gg,gq] = sirs_loss(q,g,P); gu = [Lq'*gq+BL'*gg; Lg'*gg]; if ~isreal(v), v = Inf; end
    end
end
