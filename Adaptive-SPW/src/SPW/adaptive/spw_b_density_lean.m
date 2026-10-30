function [rho,X,occ,efermi,d] = spw_b_density_lean(mol,X,e,S,cfg) %#ok<INUSD>
% Same physical-state density path, without repeated full-band Gram diagnostics.
counts=ncols(X);capacity=1+(mol.nspin==1);weights=repelem(mol.wks(:),counts(:));
[occ,efermi]=getocc(e,mol.nel/capacity,mol.temperature*8.6173324e-5/13.6,mol.smear,weights);
first=0;
for k=1:mol.nkpts
    x=X{k};ids=first+(1:counts(k));first=first+counts(k);x.occ=occ(ids);X{k}=x;
end
rho=getcharge(mol,X,occ);rho=symcharge(mol,rho,S);
d=struct('full_checks_performed',false);
end
