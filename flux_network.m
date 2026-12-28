function [X, W] = flux_network(N)
% FLUX_NETWORK  Random cosine features of time and initial weights (two hidden layers of 64 tanh units).
nf = 128; wd = 64; per = exp(log(2)+rand(1,nf)*(log(2*N)-log(2)));        % periods from 2 weeks to twice the window
X = sqrt(2)*cos(2*pi*(0:N-1)'*(1./per)+2*pi*ones(N,1)*rand(1,nf));
W = {randn(nf,wd)/sqrt(nf),zeros(1,wd),randn(wd,wd)/sqrt(wd),zeros(1,wd),.05*randn(wd+nf,1)/sqrt(wd+nf),0};
end
