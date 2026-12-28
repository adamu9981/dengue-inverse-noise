function R = train_flux(P, varargin)
% TRAIN_FLUX  Fit the flux network and the parameters together (Adam).
%   R = train_flux(P,'evidence',true,'nodal',false,'seed',0,'steps',3000,'q0',q0,'verbose',true)
% 'evidence',false leaves the evidence term out; 'nodal',true replaces the network by free nodal values.
o = struct('evidence',true,'nodal',false,'seed',0,'steps',3000,'warm',1000,'refresh',100,'q0',[],'lrW',3e-3,'lrq',2e-2,'verbose',true);
for k = 1:2:numel(varargin), o.(varargin{k}) = varargin{k+1}; end
q = o.q0; if isempty(q), q = start_values(P); end
q = q(:); np = numel(q); sc = P.ps.*[.3 .1 .1 .3 .5 .5 .6 .6 1 .6 .3 .6 .3 .3 .2 .2 1 .5*ones(1,np-17)]'.*P.free; N = P.N;
set_seed(o.seed); [X,W] = flux_network(N); if o.nodal, W = {zeros(N,1)}; end
nw = numel(W); mW = cell(1,nw); vW = mW; for k = 1:nw, mW{k} = 0*W{k}; vW{k} = 0*W{k}; end
mq = zeros(np,1); vq = mq; gE = mq; b1 = .9; b2 = .99; hist = zeros(o.steps,1); t0 = tic; warm = o.warm;
for n = 1:o.steps
    [g,c] = net(W,X,P.off,o.nodal);
    if o.evidence && mod(n-1,o.refresh) == 0 && n > warm-o.refresh, [~,gE] = evidence_term(q,g,P); end
    [hist(n),gg,gq] = joint_loss(q,g,P); gW = back(W,X,c,gg,o.nodal);
    if n <= 300, a = 1e-4+(o.lrW-1e-4)*(n-1)/300; else, a = o.lrW*(.01+.99*.5*(1+cos(pi*(n-301)/(o.steps-300)))); end
    for k = 1:nw
        mW{k} = b1*mW{k}+(1-b1)*gW{k}; vW{k} = b2*vW{k}+(1-b2)*gW{k}.^2;
        W{k} = W{k}-a*(mW{k}/(1-b1^n))./(sqrt(vW{k}/(1-b2^n))+1e-8);
    end
    if n > warm
        m = n-warm; T = o.steps-warm; if m <= 500, a = o.lrq*(m-1)/500; else, a = o.lrq*(.02+.98*.5*(1+cos(pi*(m-501)/(T-500)))); end
        G = (gq+gE).*sc; mq = b1*mq+(1-b1)*G; vq = b2*vq+(1-b2)*G.^2; q = q-a*sc.*(mq/(1-b1^m))./(sqrt(vq/(1-b2^m))+1e-8);
    end
    if o.verbose && mod(n,250) == 0
        fprintf('step %5d  loss %9.2f  1/theta %6.1f d  sqrt(v) %.3f  eta %.2f  tau_c %5.0f d  (%.0f s)\n', ...
            n,hist(n),exp(-q(5)),exp(q(6)),exp(q(7)),exp(q(8)),toc(t0)); drawnow;
    end
end
g = net(W,X,P.off,o.nodal); [J,~,~,S] = joint_loss(q,g,P); E = evidence_term(q,g,P);
R = struct('q',q,'g',g,'joint',J,'evidence',E,'loss',J+E,'y',S.y,'fitted',exp(S.lmu),'history',hist,'seconds',toc(t0));

end
function [g, c] = net(W, X, off, nodal)
c = []; if nodal, g = off+W{1}; return; end
N = size(X,1); c.h1 = tanh(X*W{1}+repmat(W{2},N,1)); c.h2 = tanh(c.h1*W{3}+repmat(W{4},N,1)); c.F = [c.h2 X/sqrt(size(X,2))]; g = off+c.F*W{5}+W{6};
end
function gW = back(W, X, c, gg, nodal)
if nodal, gW = {gg}; return; end
wd = numel(W{4}); d2 = (gg*W{5}(1:wd)').*(1-c.h2.^2); d1 = (d2*W{3}').*(1-c.h1.^2); gW = {X'*d1,sum(d1,1),c.h1'*d2,sum(d2,1),c.F'*gg,sum(gg)};
end
