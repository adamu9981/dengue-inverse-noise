function [X, dX] = mosquito_start(i0, tr, n)
% MOSQUITO_START  Quasi-steady mosquito states for prevalence i0, and their derivative with respect to i0.
k = tr.k(1); m = tr.m(1); A = tr.bb(1); p = k/(k+m); lv = A*i0; w = [p.^(0:n-1)/(k+m), p^n/m];
X = lv*m/(m+lv)*w; dX = A*(m/(m+lv))^2*w;
end
