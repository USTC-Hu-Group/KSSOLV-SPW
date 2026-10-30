function [Y,energies,d] = spw_b_prepare(B,H,Y,X,d)
% One full H*Q serves Ritz preparation and all-partner residual validation.
timer=tic;na=numel(B.dim);energies=cell(na,1);
tr=tic;q=wfcY2X(Y);d.candidate_reconstruction_seconds=toc(tr);
if isempty(q.psi)
    d.orthogonality=0;d.max_residual=0;d.full_residual=0;
    d.full_checks_performed=true;d.candidate_seconds=toc(timer);return;
end
hq=H*q;first=0;d.max_residual=0;d.full_residual=0;
for a=1:na
    m=d.counts(a);energies{a}=zeros(0,1);if m==0,continue;end
    ids=first+(1:m);h=q.psi(:,ids)'*hq.psi(:,ids);
    [v,e]=eig((h+h')/2);[energies{a},order]=sort(real(diag(e)));v=v(:,order);
    y=Y{a};y.gpsi=y.gpsi*v;Y{a}=y;
    for j=1:B.dim(a)
        ids=first+(1:m);q.psi(:,ids)=q.psi(:,ids)*v;hq.psi(:,ids)=hq.psi(:,ids)*v;
        residual=hq.psi(:,ids)-q.psi(:,ids).*energies{a}.';
        values=vecnorm(residual);values(~isfinite(values))=Inf;
        d.full_residual=max(d.full_residual,max(values));
        if j==1,d.max_residual=max(d.max_residual,max(vecnorm(B.gmat{a,1}'*residual)));end
        first=first+m;
    end
end
d.orthogonality=norm(q.psi'*q.psi-eye(size(q.psi,2)),'fro');
d.normalization=max(abs(sum(abs(q.psi).^2,1)-1));
d.explicit_subspace_error=norm(X.psi-q.psi*(q.psi'*X.psi),'fro')/max(norm(X.psi,'fro'),eps);
d.full_checks_performed=true;d.candidate_seconds=toc(timer);
end
