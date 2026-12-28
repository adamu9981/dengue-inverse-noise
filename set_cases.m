function P = set_cases(P, C)
% SET_CASES  Insert a series of weekly cases and prepare the quantities that depend on it.
P.C = C(:); nd = P.nd; e = P.oend(P.keep); b = e-P.len(P.keep); nk = numel(e); n = e-b+1;
I = zeros(sum(n),1); J = I; V = ones(sum(n),1); k = 0;                    % trapezoidal rule for the flux of each interval
for j = 1:nk, r = k+(1:n(j)); I(r) = j; J(r) = b(j)+1:e(j)+1; V(r([1 end])) = .5; k = k+n(j); end
P.B = sparse(I,J,V,nk,nd+1); P.Ck = P.C(P.keep); P.scale = P.K*P.pop/1e5/7;
% baseline of the network: logarithm of the smoothed reported incidence, as daily flux
mid = P.oend-P.len/2; r = log(max(P.C,1)./P.len*7); mk = mid(P.keep); rk = r(P.keep); x = (0:nd-1)';
lr = interp1(mk,rk,min(max(x,mk(1)),mk(end))); s = conv([lr(1)*ones(14,1); lr; lr(end)*ones(14,1)],ones(29,1)/29);
P.off = interp1(x,s(29:end-28),min((0:P.N-1)'*7,nd-1))-log(P.K*P.pop/1e5);
end
