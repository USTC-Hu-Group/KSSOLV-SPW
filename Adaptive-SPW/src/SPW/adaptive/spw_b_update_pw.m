function [X,e,options,p,seconds,status] = spw_b_update_pw(mol,H,X,prec,options) %#ok<INUSD>
% B owns its PW cache; only the thin wrapper exposes new stop diagnostics.
t=tic;pre_seconds=0;ik=X.ik;
if ~isfield(options,'h_diag')||~isfield(options,'s_diag')
    options.h_diag=cell(mol.nkpts,1);options.s_diag=cell(mol.nkpts,1);
end
if isempty(options.h_diag{ik})||isempty(options.s_diag{ik})
    tp=tic;hdiag=repmat(H.gkin,1+mol.noncolin,1)+mean(H.vion(:));
    [options.h_diag{ik},options.s_diag{ik}]=addnlc(mol,hdiag,H.vnlsign,H.vnlmat);
    pre_seconds=toc(tp);
end
[X,e,p,status]=spw_b_davidson(mol,H,X,options,options.h_diag{ik},options.s_diag{ik},false);
post_seconds=0;
if (ischar(options.verbose)||isstring(options.verbose))
    verbose=~strcmpi(options.verbose,'off');else,verbose=logical(options.verbose);end
if verbose
    tp=tic;hx=H*X;g=X'*hx;e=sort(real(eig(g)));post_seconds=toc(tp);
end
if isstruct(p),p.t_preconditioner=pre_seconds;p.t_postcheck=post_seconds;end
seconds=toc(t);
end
