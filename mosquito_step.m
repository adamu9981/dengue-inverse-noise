function [X1, St] = mosquito_step(X, Is, tr, c)
% MOSQUITO_STEP  One Runge-Kutta step of the mosquito equations for all days at once.
%   X   nd x (n+1) states (e_1..e_n, i_v) at the start of each day
%   Is  nd x 4 human prevalence at the four stages of the step
%   c   1 for the equations themselves, 0 for their homogeneous part
%   St  states at the four stages
St = cell(1,4); St{1} = X; K = cell(1,4); h = [.5 .5 1];
for s = 1:4
    K{s} = rate(St{s},Is(:,s),tr,c); if s < 4, St{s+1} = X+h(s)*K{s}; end
end
X1 = X+(K{1}+2*K{2}+2*K{3}+K{4})/6;
end
function D = rate(X, i, tr, c)
n = size(X,2)-1; D = zeros(size(X)); D(:,1) = tr.bb.*i.*(c-sum(X,2))-(tr.k+tr.m).*X(:,1);
for j = 2:n, D(:,j) = tr.k.*X(:,j-1)-(tr.k+tr.m).*X(:,j); end
D(:,n+1) = tr.k.*X(:,n)-tr.m.*X(:,n+1);
end
