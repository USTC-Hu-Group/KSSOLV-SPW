function d = spw_b_residual(H,X,e)
% Achieved full-space residuals against this supplied Hamiltonian (Hartree).
hx=H*X;values=vecnorm(hx.psi-X.psi.*e(:).');
values(~isfinite(values))=Inf;
d=struct('max_residual',max(values),'occupied_residual',max(values), ...
    'orthogonality',norm(X.psi'*X.psi-eye(numel(e)),'fro'), ...
    'normalization',max(abs(sum(abs(X.psi).^2,1)-1)));
if numel(X.occ)==numel(e)&&any(X.occ>1e-8)
    d.occupied_residual=max(values(X.occ>1e-8));
end
end
