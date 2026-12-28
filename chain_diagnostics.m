function [rhat, ess] = chain_diagnostics(X)
% CHAIN_DIAGNOSTICS  Split R-hat and effective sample size of one parameter; X is n x chains.
h = floor(size(X,1)/2); c = [X(1:h,:) X(h+1:2*h,:)]; [n,m] = size(c); W = mean(var(c)); vp = (n-1)/n*W+var(mean(c)); rhat = sqrt(vp/W);
L = 2^nextpow2(2*n); d = bsxfun(@minus,c,mean(c)); F = fft(d,L); a = real(ifft(F.*conj(F))); ac = mean(a(1:n,:),2)/n; r = 1-(W-ac)/vp; s = 0; t = 2;
while t+1 <= n && r(t)+r(t+1) > 0, s = s+r(t)+r(t+1); t = t+2; end
ess = m*n/(1+2*s);
end
