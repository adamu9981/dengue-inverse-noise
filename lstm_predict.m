function y = lstm_predict(p, X)
% LSTM_PREDICT  One-step prediction of the LSTM (difference to the last value).
[n,T,~] = size(X); nh = 24; h = zeros(n,nh); c = h; o = ones(n,1); sg = @(x) 1./(1+exp(-x));
for t = 1:T, G = [reshape(X(:,t,:),n,3) h]*p{1}+o*p{2}; c = sg(G(:,nh+1:2*nh)).*c+sg(G(:,1:nh)).*tanh(G(:,3*nh+1:end)); h = sg(G(:,2*nh+1:3*nh)).*tanh(c); end
y = X(:,end,1)+h*p{3}+p{4};
end
