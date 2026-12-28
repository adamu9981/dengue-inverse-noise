function [J, g] = flux_jacobian(q, g, P)
% FLUX_JACOBIAN  d ln(mu)/dy at the weekly nodes, from the linear equations of the flux formulation.
P.free(:) = false; [~,~,~,A,Jl] = evidence_term(q,g,P); J = Jl/A;
end
