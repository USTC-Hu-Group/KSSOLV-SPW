function [Y,e,blocks,options,p,seconds,status] = spw_b_update_spw(mol,H,Y,prec,options) %#ok<INUSD>
% Same Davidson kernels and diagonal preconditioners; B-only stop diagnostics.
t=tic;ik=Y.ik;na=numel(Y.dim);counts=ncols(Y);
if ~options.spwdavidprec||~isfield(options,'h_diag')
    options.h_diag=cell(mol.nkpts,na);options.s_diag=cell(mol.nkpts,na);
end
if size(options.h_diag,2)<na,options.h_diag{mol.nkpts,na}=[];options.s_diag{mol.nkpts,na}=[];end
% Check a populated block, rather than assuming the first irrep is present.
nonempty=find(cellfun(@(v)~isempty(v),Y.gmat(:,1)),1);
if isempty(options.h_diag{ik,nonempty})
    hdiag=repmat(H.gkin,1+mol.noncolin,1)+mean(H.vion(:));
    [hdiag,sdiag]=addnlc(mol,hdiag,H.vnlsign,H.vnlmat);
    for a=1:na
        mat=Y.gmat{a,1};options.h_diag{ik,a}=sum(abs(mat).^2.*hdiag).';
        options.s_diag{ik,a}=sum(abs(mat).^2.*sdiag).';
    end
    options.spwdavidprec=1;
end
p=cell(na,1);blocks=cell(na,1);e=zeros(counts(:)'*Y.dim(:),1);first=0;
status=struct('notcnv',0,'tries',0,'converged',true,'stop_reason','eigenvalue_converged');
for a=1:na
    if counts(a)==0,continue;end
    [y,blocks{a},p{a},ss]=spw_b_davidson(mol,H,Y{a},options,options.h_diag{ik,a},options.s_diag{ik,a},true);
    Y{a}=y;ids=first+(1:counts(a)*Y.dim(a));e(ids)=repmat(blocks{a},Y.dim(a),1);first=ids(end);
    status.notcnv=status.notcnv+ss.notcnv;status.tries=max(status.tries,ss.tries);
end
status.converged=status.notcnv==0;if ~status.converged,status.stop_reason='retry_limit';end
seconds=toc(t);
end
