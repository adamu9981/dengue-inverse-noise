function q = start_values(P, rec)
% START_VALUES  Starting values of the parameters; rec is the starting recovery time in days.
if nargin < 2, rec = 30; end
q = P.pm; q(5) = -log(rec); q(11) = log(max(P.C(1),1)/P.len(1)*7/660/P.K/.2); if numel(q) > 17, q(18) = -log(rec); end
end
