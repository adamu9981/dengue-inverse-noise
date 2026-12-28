function [E, F, m, C, T, Q] = arima_filter(Y, ar, ma, d)
% ARIMA_FILTER  Kalman filter of an ARIMA(p,d,q) process for all columns of Y at once (first column: data, NaN = missing).
%   E innovations, F their variances (relative to the innovation variance); m, C state after the last observation
r = max([numel(ar) numel(ma)+1]); A = zeros(r); A(1:numel(ar),1) = ar(:); A(1:r-1,2:r) = eye(r-1); R = [1; ma(:); zeros(r-1-numel(ma),1)];
P0 = reshape((eye(r^2)-kron(A,A))\reshape(R*R',[],1),r,r);
if d == 0, T = A; Q = R*R'; Z = [1 zeros(1,r-1)]; C = P0; else, T = [1 [1 zeros(1,r-1)]; zeros(r,1) A]; Q = blkdiag(0,R*R'); Z = [1 1 zeros(1,r-1)]; C = blkdiag(1e6,P0); end
n = size(Y,1); k = numel(Z); m = zeros(k,size(Y,2)); E = nan(size(Y)); F = nan(n,1);
for t = 1:n
    if t > 1, m = T*m; C = T*C*T'+Q; end
    if isfinite(Y(t,1)), e = Y(t,:)-Z*m; f = Z*C*Z'; K = C*Z'/f; m = m+K*e; C = C-K*(Z*C); C = (C+C')/2; E(t,:) = e; F(t) = f; end
end
end
