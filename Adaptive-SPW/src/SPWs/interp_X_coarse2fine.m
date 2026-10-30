function Xfine = interp_X_coarse2fine(X, mol_coarse, mol_fine)

nk = mol_fine.nkpts;
idxnz_set = cell(nk,1);
psi_set = cell(nk,1);
for ik = 1:nk
    grid_c = Ggrid(ik,mol_coarse);
    grid_f = Ggrid(ik,mol_fine);
    idxnz_set{ik} = grid_f.idxnz;
    nbnd = size(X{ik}.psi,2);
    psi_fk = zeros(grid_f.ng,nbnd);

    ggrid_c = round([grid_c.gkx,grid_c.gky,grid_c.gkz] * mol_coarse.supercell.' /(2*pi));
    ggrid_f = round([grid_f.gkx,grid_f.gky,grid_f.gkz] * mol_fine.supercell.' /(2*pi));

    [found,idxrefk] = ismember(ggrid_c,ggrid_f,'rows');
    if ~all(found)
        warning(' %d can not find conter part', sum(~found));
    end
    psi_fk(idxrefk,:) = X{ik}.psi;
    psi_set{ik} = psi_fk;
end

Xfine = BlochWavefun(psi_set,mol_fine.n1,mol_fine.n2,mol_fine.n3,idxnz_set,mol_fine.wks);

end