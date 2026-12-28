function I = fisher_information(P, q, z)
% FISHER_INFORMATION  Information on all parameters with the noise path integrated out (Gaussian approximation).
k = P.keep; th = exp(q(5)); sd = exp(q(6)); N = P.N; y = ou_path(z,th,sd); h = 1e-3; np = 17; e = 2e-3;
L = log(simulate_paths(P,q,[y bsxfun(@plus,y,h*eye(N))])); L = L(k,:); J = bsxfun(@minus,L(:,2:end),L(:,1))/h; mu = exp(L(:,1)); ph = exp(q(9));
Dt = 7*abs(bsxfun(@minus,(1:N)',1:N)); S0 = @(t) sd^2*exp(-t*Dt); V = J*S0(th)*J'; R = chol(diag(1./mu+1/ph)+(V+V')/2)';
Q = [q*ones(1,np)+e*eye(np), q*ones(1,np)-e*eye(np)]; f = log(simulate_paths(P,Q,y*ones(1,2*np))); f = f(k,:); dm = (f(:,1:np)-f(:,np+1:end))/(2*e);
dm(:,6) = dm(:,6)-J*(sd^2*ones(N,1)); dS = cell(1,np); n = numel(mu);
for i = [5 6 9]
    if i == 5, X = J*((S0(th*exp(e))-S0(th*exp(-e)))/(2*e))*J'; elseif i == 6, X = 2*(J*S0(th)*J'); else, X = -eye(n)/ph; end
    dS{i} = R\(R\X)';
end
dm = R\dm; I = dm'*dm;
for i = [5 6 9], for j = [5 6 9], I(i,j) = I(i,j)+.5*sum(sum(dS{i}.*dS{j})); end, end
end
