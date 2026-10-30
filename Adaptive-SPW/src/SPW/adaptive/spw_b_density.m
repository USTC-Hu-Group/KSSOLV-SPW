function [rho,X,occ,efermi,d] = spw_b_density(mol,X,e,S,cfg)
% Physical states -> fresh occupations -> charge -> symmetry, before mixing.
% No normalization of the density hides errors in the reconstructed states.
counts=ncols(X);capacity=1+(mol.nspin==1);weights=repelem(mol.wks(:),counts(:));
[occ,efermi]=getocc(e,mol.nel/capacity,mol.temperature*8.6173324e-5/13.6,mol.smear,weights);
d=struct('orthogonality',zeros(mol.nkpts,1),'normalization',zeros(mol.nkpts,1), ...
    'occupation_electrons',capacity*sum(weights.*occ),'wavefunction_electrons',0, ...
    'raw_electrons',NaN,'symmetrized_electrons',NaN);
first=0;
for k=1:mol.nkpts
    x=X{k};ids=first+(1:counts(k));first=first+counts(k);
    assert(all(isfinite(x.psi(:))),'SPW:B:DensityStates','Nonfinite wavefunction before charge.');
    gram=x.psi'*x.psi;norms=real(diag(gram));
    d.orthogonality(k)=norm(gram-eye(counts(k)),'fro');
    d.normalization(k)=max(abs(norms-1));
    assert(d.orthogonality(k)<=cfg.orthogonality_tolerance, ...
        'SPW:B:DensityStates','Nonorthonormal wavefunction before charge at k=%d.',k);
    x.occ=occ(ids);X{k}=x;
    d.wavefunction_electrons=d.wavefunction_electrons+capacity*mol.wks(k)*sum(x.occ(:).*norms);
end
rho=getcharge(mol,X,occ);
d.raw_electrons=integral_charge(mol,rho);
rho=symcharge(mol,rho,S);
d.symmetrized_electrons=integral_charge(mol,rho);
values=[d.occupation_electrons,d.wavefunction_electrons,d.raw_electrons,d.symmetrized_electrons];
assert(all(isfinite(values))&&all(abs(values-mol.nel)<=1e-8*max(1,mol.nel)), ...
    'SPW:B:DensityCharge','Electron count changed during occupation/charge/symmetry stages.');
end

function n=integral_charge(mol,rho)
if iscell(rho),rho=rho{1};end
n=real(sum(rho(:)))*mol.vol/numel(rho);
end
