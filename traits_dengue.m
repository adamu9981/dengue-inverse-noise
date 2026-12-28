function tr = traits_dengue(ltT, P)
% TRAITS_DENGUE  Temperature-dependent traits at the effective temperature with memory time exp(ltT) days.
r = exp(-exp(-ltT)); T = filter(1-r,[1 -r],P.air,r*mean(P.air(1:365))); T = T(P.pre+1:end); T = [T; T(end)];
br = @(k,a,b) k*T.*(T-a).*sqrt(b-T);                                       % Briere function
tr.a = br(2.02e-4,13.35,40.08); tr.bh = min(1,br(8.49e-4,17.05,35.83)); tr.bv = min(1,br(4.91e-4,12.22,37.46));
tr.k = P.ns*br(6.65e-5,10.68,45.90); tr.m = 1./(-.148*(T-9.16).*(T-37.73))/P.life;
tr.bb = tr.a.*tr.bv; tr.lab = log(tr.a.*tr.bh); tr.T = T;
end
