function r = regime_dengue(q, T0, P)
% REGIME_DENGUE  Dynamics without noise at constant temperature T0.
%   r = [R0, control index at the endemic equilibrium, largest real part of the eigenvalues, period in years]
br = @(k,a,b) k*T0*(T0-a)*sqrt(b-T0); a = br(2.02e-4,13.35,40.08); bh = br(8.49e-4,17.05,35.83); bv = br(4.91e-4,12.22,37.46);
kp = P.ns*br(6.65e-5,10.68,45.90); m = 1/(-.148*(T0-9.16)*(T0-37.73))/P.life; n = P.ns; mu = 1/25550; nu = P.gam+mu; p = kp/(kp+m);
R0 = sqrt(a^2*bh*bv*exp(q(1))/(m*nu)*p^n); r = [R0 NaN NaN NaN]; if R0 <= 1.001, return; end
et = exp(q(7)); tc = exp(q(8)); th = exp(q(5)); A = a*bv; B = R0^2*m*nu/(A*p^n); K = P.K;
f = @(l) 2*log(R0)-K*et*nu*exp(l)+log(m/(m+A*exp(l)))+log1p(-nu*exp(l)/mu); i = exp(fzero(f,[log(1e-16) log(mu/nu)-1e-12]));
s = 1-nu*i/mu; lv = A*i; sv = m/(m+lv); iv = p^n*lv*sv/m; c = K*nu*i; x = -et*c; g = B*exp(x); lh = g*iv; N = n+5; J = zeros(N); V = n+3; Cc = n+4; X = n+5;
J(1,1) = -mu-lh; J(1,V) = -g*s; J(1,X) = -lh*s; J(2,1) = lh; J(2,2) = -nu; J(2,V) = g*s; J(2,X) = lh*s;
J(3,2) = A*sv; J(3,3:V) = J(3,3:V)-lv; J(3,3) = J(3,3)-kp-m; for j = 2:n, J(2+j,1+j) = kp; J(2+j,2+j) = -(kp+m); end
J(V,n+2) = kp; J(V,V) = -m; J(Cc,1) = K*lh/tc; J(Cc,V) = K*g*s/tc; J(Cc,X) = K*lh*s/tc; J(Cc,Cc) = -1/tc; J(X,X) = -th; J(X,Cc) = -th*et;
e = eig(J); w = e(abs(imag(e)) > 1e-6); r(2) = et*c; r(3) = max(real(e)); if ~isempty(w), [~,j] = max(real(w)); r(4) = 2*pi/abs(imag(w(j)))/365.25; end
end
