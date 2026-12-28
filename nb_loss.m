function [L, dl, w] = nb_loss(C, lmu, lphi)
% NB_LOSS  Negative log-likelihood of negative-binomial counts, its derivative and the expected information in ln(mu).
ph = exp(lphi); mu = exp(lmu);
L = -sum(gammaln(C+ph)-gammaln(ph)-gammaln(C+1)-ph*log1p(mu/ph)+C.*(lmu-log(ph+mu)));
dl = -(C-mu)*ph./(ph+mu); w = mu*ph./(mu+ph);
end
