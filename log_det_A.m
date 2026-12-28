function v = log_det_A(q, g, P)
% LOG_DET_A  ln det(dy/dg), the change of variables needed for the posterior.
P.free(:) = false; [~,~,~,A] = evidence_term(q,g,P); v = sum(log(diag(A)));    % no gradient is computed
end
