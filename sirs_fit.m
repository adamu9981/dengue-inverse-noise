function [q, g, H, P] = sirs_fit(C, evidence)
% SIRS_FIT  Fit of the flux network and the seven parameters to weekly counts C.
P.C = C(:); nw = numel(C); P.nd = 7*nw; P.N = nw+1; N = P.N; P.ga = 1/7; P.scale = 1e4; P.node = (0:nw)'*7+1; d = (0:P.nd)'; k = min(floor(d/7),nw-1); fr = (d-7*k)/7;
P.Q = sparse([d+1; d+1],[k+1; k+2],[1-fr; fr],P.nd+1,N); c = bsxfun(@plus,(0:nw-1)*7,(1:8)'); r = repmat(1:nw,8,1); v = repmat([.5 ones(1,6) .5]',1,nw); P.B = sparse(r(:),c(:),v(:),nw,P.nd+1);
P.pm = [log(2) -log(30) log(.4) -log(365) log(50) 0 log(1e-3)]'; P.ps = [.7 1.5 1 1 1.5 1.5 2]'; sc = .4*P.ps;
l = log(max(P.C,1)/7/P.scale); s = conv([l(1); l(1); l; l(end); l(end)],ones(5,1)/5); s = s(5:end-4); t = (0:N-1)'*7; m = (0:nw-1)'*7+3.5; off = interp1(m,s,min(max(t,m(1)),m(end)));
set_seed(0); [X,W] = flux_network(N); q = P.pm; q(7) = off(1)-log(P.ga); mW = cell(1,6); vW = mW; for k = 1:6, mW{k} = 0*W{k}; vW{k} = mW{k}; end
mq = zeros(7,1); vq = mq; gE = mq; b1 = .9; b2 = .99; steps = 3000; warm = 1000; o = ones(N,1);
for n = 1:steps
    h1 = tanh(X*W{1}+o*W{2}); h2 = tanh(h1*W{3}+o*W{4}); F = [h2 X/sqrt(128)]; g = off+F*W{5}+W{6};
    if evidence && mod(n-1,100) == 0 && n > warm-100, [~,gE] = sirs_evidence(q,g,P); end
    [~,gg,gq] = sirs_loss(q,g,P); d2 = (gg*W{5}(1:64)').*(1-h2.^2); d1 = (d2*W{3}').*(1-h1.^2); G = {X'*d1,sum(d1,1),h1'*d2,sum(d2,1),F'*gg,sum(gg)};
    if n <= 300, a = 1e-4+(3e-3-1e-4)*(n-1)/300; else, a = 3e-3*(.01+.99*.5*(1+cos(pi*(n-301)/(steps-300)))); end
    for k = 1:6, mW{k} = b1*mW{k}+(1-b1)*G{k}; vW{k} = b2*vW{k}+(1-b2)*G{k}.^2; W{k} = W{k}-a*(mW{k}/(1-b1^n))./(sqrt(vW{k}/(1-b2^n))+1e-8); end
    if n > warm
        m = n-warm; if m <= 500, a = 2e-2*(m-1)/500; else, a = 2e-2*(.02+.98*.5*(1+cos(pi*(m-501)/(steps-warm-500)))); end
        u = (gq+gE).*sc; mq = b1*mq+(1-b1)*u; vq = b2*vq+(1-b2)*u.^2; q = q-a*sc.*(mq/(1-b1^m))./(sqrt(vq/(1-b2^m))+1e-8);
    end
end
h1 = tanh(X*W{1}+o*W{2}); h2 = tanh(h1*W{3}+o*W{4}); g = off+[h2 X/sqrt(128)]*W{5}+W{6}; if nargout > 2, [~,~,H] = sirs_evidence(q,g,P); end
end
