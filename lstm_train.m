function [p, best] = lstm_train(X, y, Xv, yv, seed)
% LSTM_TRAIN  Small LSTM (24 units) for the next value of a series; X is samples x steps x 3 features. Early stopping on (Xv,yv).
nh = 24; set_seed(seed); p = {randn(3+nh,4*nh)/sqrt(3+nh),[zeros(1,nh) ones(1,nh) zeros(1,2*nh)],.1*randn(nh,1),0}; m = cell(1,4); v = m; for k = 1:4, m{k} = 0*p{k}; v{k} = m{k}; end, best = Inf; pb = p;
for e = 1:600
    g = gradient_lstm(p,X,y); for k = 1:4, m{k} = .9*m{k}+.1*g{k}; v{k} = .999*v{k}+.001*g{k}.^2; p{k} = p{k}-3e-3*(m{k}/(1-.9^e))./(sqrt(v{k}/(1-.999^e))+1e-8); end
    if mod(e,10) == 0, l = mean((lstm_predict(p,Xv)-yv).^2); if l < best, best = l; pb = p; end, end
end
p = pb;
end
function g = gradient_lstm(p, X, y)
[n,T,~] = size(X); nh = 24; h = zeros(n,nh); c = h; S = cell(1,T); o = ones(n,1); sg = @(x) 1./(1+exp(-x)); a = 1:nh; b = a+nh; d = b+nh; u = d+nh;
for t = 1:T
    x = [reshape(X(:,t,:),n,3) h]; G = x*p{1}+o*p{2}; s = struct('x',x,'i',sg(G(:,a)),'f',sg(G(:,b)),'o',sg(G(:,d)),'u',tanh(G(:,u)),'c0',c); c = s.f.*c+s.i.*s.u; s.t = tanh(c); h = s.o.*s.t; S{t} = s;
end
r = 2*(X(:,end,1)+h*p{3}+p{4}-y)/n; g = {0*p{1},0*p{2},h'*r,sum(r)}; hb = r*p{3}'; cb = 0*h;
for t = T:-1:1
    s = S{t}; cb = cb+hb.*s.o.*(1-s.t.^2); D = [cb.*s.u.*s.i.*(1-s.i), cb.*s.c0.*s.f.*(1-s.f), hb.*s.t.*s.o.*(1-s.o), cb.*s.i.*(1-s.u.^2)];
    g{1} = g{1}+s.x'*D; g{2} = g{2}+sum(D,1); xb = D*p{1}'; hb = xb(:,4:end); cb = cb.*s.f;
end
end
