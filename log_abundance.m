function v = log_abundance(q, P)
% LOG_ABUNDANCE  ln M(t) at the weekly nodes.
n = P.node; v = q(1)+q(2)*P.R(n)+q(3)*P.T(n)-q(4)*P.Z(n)+P.S(n,:)*q(13:16);
end
