function [Phi, G0, G1] = rk4_linear(A, b)
% RK4_LINEAR  One Runge-Kutta step (length 1) of u' = A u + b f(t), with f linear between f0 and f1:
%   u1 = Phi*u0 + G0*f0 + G1*f1
n = size(A,1); Phi = eye(n)+A+A^2/2+A^3/6+A^4/24;
G0 = step(A,b,1,.5,0); G1 = step(A,b,0,.5,1);
end
function u = step(A,b,f0,fm,f1)
k1 = b*f0; k2 = A*k1/2+b*fm; k3 = A*k2/2+b*fm; k4 = A*k3+b*f1; u = (k1+2*k2+2*k3+k4)/6;
end
