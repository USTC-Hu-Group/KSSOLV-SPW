function [w,e,p,status] = spw_b_davidson(mol,H,w,options,hdiag,sdiag,reduced)
% Preserve original Davidson iteration semantics, expose its actual stop status.
% The numerical diag_david[_spw][_profile] kernels remain unchanged.
cg=struct('tol',options.cgtol,'dav_iter',0,'maxiter',options.maxcgiter, ...
    'h_diag',hdiag,'s_diag',sdiag,'npol',1+mol.noncolin);
if reduced,cg.npol=1;cg.notcnv=size(w.gpsi,2);e=2*H.eband_spw{w.irep};
else,cg.notcnv=size(w.psi,2);e=2*H.eband;end
if isempty(mol.efermi),cg.btype=ones(1,cg.notcnv);
else,cg.btype=(e<2*(mol.efermi+5e-3));end
if options.diag_profile
    cg.prof_data=struct('t_total',0,'t_hpsi',0,'t_proj',0,'t_eig',0, ...
        't_upd',0,'n_hpsi_ops',0,'n_restarts',0,'restart_dims',[]);
end
tries=0;
while true
    cg.lrot=options.iterscf==1;
    if reduced
        if options.diag_profile,[w,e,cg]=diag_david_spw_profile(H,w,e,cg);
        else,[w,e,cg]=diag_david_spw(H,w,e,cg);end
    else
        if options.diag_profile,[w,e,cg]=diag_david_profile(H,w,e,cg);
        else,[w,e,cg]=diag_david(H,w,e,cg);end
    end
    tries=tries+1;if tries>5||cg.notcnv==0,break;end
end
e=e/2;p=[];if options.diag_profile,p=cg.prof_data;p.dav_iter=cg.dav_iter;end
status=struct('notcnv',cg.notcnv,'tries',tries,'converged',cg.notcnv==0,'stop_reason','eigenvalue_converged');
if ~status.converged,status.stop_reason='retry_limit';end
if isstruct(p),p.notcnv=status.notcnv;p.stop_reason=status.stop_reason;end
fprintf('Total number of iteration is %d\n',cg.dav_iter);
end
