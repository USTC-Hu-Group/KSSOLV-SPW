function packet = capture_strategy_b_run(mol,H,X,info,save_wavefunctions)
% Retain the reports/density without keeping large H/X objects by default.
check_start=tic;
packet=struct('crystal',mol,'info',info,'rho',{H.rho}, ...
    'eigenvalues',{cellfun(@(e)sort(e(:)),H.eband,'UniformOutput',false)}, ...
    'physical_bands',ncols(X),'checks',state_checks(mol,H,X),'wavefunctions',[]);
packet.postrun_validation_seconds=toc(check_start);
if save_wavefunctions,packet.wavefunctions=X;end
end

function d=state_checks(mol,H,X)
d=struct('electrons',0,'occupied_residual',0,'max_residual',0,'density_electrons',0,'gram_error',0,'norm_error',0);
for k=1:mol.nkpts
    x=X{k};fd=spw_b_residual(H{k},x,H.eband{k});
    d.max_residual=max(d.max_residual,fd.max_residual);
    d.occupied_residual=max(d.occupied_residual,fd.occupied_residual);
    d.gram_error=max(d.gram_error,fd.orthogonality);d.norm_error=max(d.norm_error,fd.normalization);
    d.electrons=d.electrons+(1+(mol.nspin==1))*mol.wks(k)*sum(x.occ(:).*sum(abs(x.psi).^2,1).');
end
rho=H.rho;if iscell(rho),rho=rho{1};end
d.density_electrons=real(sum(rho(:)))*mol.vol/numel(rho);
end
