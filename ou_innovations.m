function [z, r, L] = ou_innovations(y, th, sd)
% OU_INNOVATIONS  Standardised weekly innovations z of the OU process, and L = -ln p(y) up to a constant.
r = exp(-7*th); v = y+sd^2/2; N = numel(y); z = [v(1)/sd; (v(2:end)-r*v(1:end-1))/(sd*sqrt(1-r^2))];
L = .5*(z'*z)+N*log(sd)+.5*(N-1)*log(1-r^2);
end
