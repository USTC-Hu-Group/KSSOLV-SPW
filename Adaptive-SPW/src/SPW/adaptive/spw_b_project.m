function [Y,energies,d] = spw_b_project(B,H,X,cfg,prepare)
% Cheap allocation first. No Hamiltonian applications when prepare=false.
if nargin<5,prepare=true;end
started=tic; na=numel(B.dim); nb=size(X.psi,2); prototype=full(X.psi(1));
spectra=cell(na,1); left=cell(na,1); projections=cell(na,1);
for a=1:na
    z=zeros(size(B.gmat{a,1},2),nb*B.dim(a),'like',prototype);
    for j=1:B.dim(a),z(:,(j-1)*nb+(1:nb))=B.gmat{a,j}'*X.psi;end
    projections{a}=z;
    if isempty(z),left{a}=zeros(size(z,1),0,'like',z);spectra{a}=zeros(0,1);
    else,[left{a},s,~]=svd(z,'econ');spectra{a}=diag(s);end
end
norm_squared=norm(X.psi,'fro')^2;
d=spw_b_allocate(spectra,B.dim,nb,norm_squared,cfg);d.irrep_dimensions=B.dim(:).';
d.input_orthogonality=norm(X.psi'*X.psi-eye(nb),'fro');
d.basis_error=abs(sum(cellfun(@(v)sum(v.^2),spectra))-norm_squared)/max(norm_squared,eps);
coeff=cell(na,1);
for a=1:na,coeff{a}=left{a}(:,1:d.counts(a));end
d.worst_subspace_error=NaN;d.worst_check_performed=false;
if d.physical_count==0,d.subspace_error=1;d.worst_subspace_error=1;d.worst_check_performed=true;
elseif d.physical_count==nb && d.rank_confident && d.subspace_error<=cfg.subspace_tolerance && ...
        d.input_orthogonality<=cfg.orthogonality_tolerance && d.basis_error<=cfg.basis_tolerance
    % Defer the N-by-N principal-angle calculation for obviously rejected ranks.
    overlap=zeros(nb,d.physical_count,'like',prototype);first=0;
    for a=1:na
        m=d.counts(a);
        for j=1:B.dim(a)
            overlap(:,first+(1:m))=projections{a}(:,(j-1)*nb+(1:nb))'*coeff{a};first=first+m;
        end
    end
    gram=eye(nb)-overlap*overlap';gram=(gram+gram')/2;
    d.worst_subspace_error=sqrt(max(0,max(real(eig(gram)))));d.worst_check_performed=true;
end
Y=SpwWavefunSet(coeff,X.n1,X.n2,X.n3,X.idxnz);
Y=genGpaInfo(Y,B);Y.ik=H.ik;Y.wks=X.wks;
energies=cell(na,1);d.orthogonality=NaN;d.max_residual=NaN;
d.full_residual=NaN;d.full_checks_performed=false;d.pw_residual=NaN;
d.rank_seconds=toc(started);d.candidate_seconds=0;d.candidate_reconstruction_seconds=0;
if prepare,[Y,energies,d]=spw_b_prepare(B,H,Y,X,d);end
end
