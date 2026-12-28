function [lam, G] = simulate_paths(P, Q, Y, H)
% SIMULATE_PATHS  Expected weekly cases for given noise paths (the nonlinear model, without the flux formulation).
%   Q  17 x B parameters (or 17 x 1);  Y  noise y at nodes every H days (default 7), one column per path
%   G  log flux at the weekly nodes (only for H = 7)
% Daily Runge-Kutta steps; the columns are computed together.
if nargin < 4, H = 7; end
nd = P.nd; B = size(Y,2); if size(Q,2) == 1, Q = Q(:,ones(1,B)); end
[~,first,g] = unique(Q(17,:)); g = g(:)'; nT = numel(first); [A,Bv,Kk,Mm] = deal(zeros(nT,nd));   % traits: one set for each tau_T
A0 = zeros(nT,nd);
for j = 1:nT
    t = traits_dengue(Q(17,first(j)),P); A0(j,:) = exp(t.lab(1:nd))'; Bv(j,:) = t.bb(1:nd)'; Kk(j,:) = t.k(1:nd)'; Mm(j,:) = t.m(1:nd)';
end
A = log(A0); base = [ones(nd,1) P.R(1:nd) P.T(1:nd) -P.Z(1:nd) P.S(1:nd,:)]; one = all(all(bsxfun(@eq,Q,Q(:,1))));
q = Q; if one, q = Q(:,1); end
LM = base*q([1:4 13:16],:); mu = 1/25550; nu = P.gam+mu; n = P.ns; th = exp(q(5,:)); et = exp(q(7,:)); w = exp(-q(8,:));
o = ones(1,B); s = (1./(1+exp(-q(10,:)))).*o; i = exp(q(11,:)).*o; c = exp(q(12,:)).*o; x = -et.*c; F = zeros(1,B);
k = Kk(g,1)'; m = Mm(g,1)'; b = Bv(g,1)'; if nT == 1, k = Kk(1); m = Mm(1); b = Bv(1); end
p = k./(k+m); lv = b.*i; sv = m./(m+lv); E = zeros(n,B); for j = 1:n, E(j,:) = lv.*sv./(k+m).*p.^(j-1); end
iv = p.^n.*lv.*sv./m; if P.recruit, N0 = exp(LM(1,:)+Y(1,:)+x); E = bsxfun(@times,E,N0); iv = iv.*N0; end
lam = zeros(P.no,B); G = zeros(P.N,B); e = P.oend; r = 1; last = F; h = [0 .5 .5 1]; wt = [1 2 2 1]/6; ff = P.scale;
for d = 1:nd
    if nT == 1, k = Kk(d); m = Mm(d); b = Bv(d); a = A(d); else, k = Kk(g,d)'; m = Mm(g,d)'; b = Bv(g,d)'; a = A(g,d)'; end
    jn = floor((d-1)/H); fr = (d-1-jn*H)/H; y0 = Y(jn+1,:); dy = Y(jn+2,:)-y0; l0 = LM(d,:)+y0; km = k+m;
    ds = 0; di = 0; dE = 0; dv = 0; dc = 0; dx = 0; [Ts,Ti,TE,Tv,Tc,Tx,TF] = deal(0);
    for t = 1:4
        s1 = s+h(t)*ds; i1 = i+h(t)*di; E1 = E+h(t)*dE; v1 = iv+h(t)*dv; c1 = c+h(t)*dc; x1 = x+h(t)*dx;
        M = exp(l0+dy*(fr+h(t)/H)+x1); tot = sum(E1,1)+v1;
        if P.recruit, f = exp(a).*v1.*s1; inn = b.*i1.*max(M-tot,0); else, f = exp(a).*M.*v1.*s1; inn = b.*i1.*(1-tot); end
        if t == 1 && mod(d-1,7) == 0, G((d-1)/7+1,:) = log(f); end
        ds = mu*(1-s1)-f; di = f-nu*i1; dE = bsxfun(@times,k,[inn./k; E1(1:n-1,:)])-bsxfun(@times,km,E1); dv = k.*E1(n,:)-m.*v1;
        dc = (P.K*f-c1).*w; dx = -th.*(x1+et.*c1); u = wt(t);
        Ts = Ts+u*ds; Ti = Ti+u*di; TE = TE+u*dE; Tv = Tv+u*dv; Tc = Tc+u*dc; Tx = Tx+u*dx; TF = TF+u*f;
    end
    s = s+Ts; i = i+Ti; E = E+TE; iv = iv+Tv; c = c+Tc; x = x+Tx; F = F+TF;
    if r <= P.no && d == e(r), lam(r,:) = ff*(F-last); last = F; r = r+1; end
end
if ~P.recruit, G(P.N,:) = a+l0+dy*(fr+1/H)+x+log(iv)+log(s); end
end
