function C = random_counts(mu, phi)
% RANDOM_COUNTS  Negative-binomial counts with mean mu and size phi (gamma-Poisson mixture, base MATLAB only).
g = random_gamma(phi*ones(1,numel(mu))); C = reshape(random_poisson(g.*mu(:)'/phi),size(mu));
end
function g = random_gamma(a)                                               % Marsaglia and Tsang
b = a; s = a < 1; b(s) = a(s)+1; d = b-1/3; c = 1./sqrt(9*d); g = zeros(size(a)); k = 1:numel(a);
while ~isempty(k)
    x = randn(1,numel(k)); v = (1+c(k).*x).^3; u = rand(1,numel(k)); ok = v > 0; ok(ok) = log(u(ok)) < .5*x(ok).^2+d(k(ok)).*(1-v(ok)+log(v(ok)));
    g(k(ok)) = d(k(ok)).*v(ok); k = k(~ok);
end
g(s) = g(s).*rand(size(g(s))).^(1./a(s));
end
function n = random_poisson(m)
n = zeros(size(m)); k = find(m > 0 & m < 10);          % small means: multiplication of uniform numbers
if ~isempty(k), p = ones(size(k)); q = exp(-m(k)); a = true(size(k)); while any(a), p(a) = p(a).*rand(1,sum(a)); a = a & p > q; n(k(a)) = n(k(a))+1; end, end
k = find(m >= 10);                                                          % large means: transformed rejection (Hoermann)
while ~isempty(k)
    l = m(k); b = .931+2.53*sqrt(l); a = -.059+.02483*b; ia = 1.1239+1.1328./(b-3.4); vr = .9277-3.6224./(b-2);
    U = rand(size(k))-.5; V = rand(size(k)); us = .5-abs(U); j = floor((2*a./us+b).*U+l+.43);
    ok = (us >= .07 & V <= vr) | (j >= 0 & ~(us < .013 & V > us) & log(V)+log(ia)-log(a./us.^2+b) <= -l+j.*log(l)-gammaln(max(j,0)+1));
    n(k(ok)) = j(ok); k = k(~ok);
end
end
