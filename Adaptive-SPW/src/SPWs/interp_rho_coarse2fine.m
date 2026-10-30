function rho_f = interp_rho_coarse2fine(rho_c, mol_coarse, mol_fine)

grid_c = Ggrid(mol_coarse,mol_coarse.ecut2);
grid_f = Ggrid(mol_fine,mol_coarse.ecut2);
Nc = mol_coarse.n1 * mol_coarse.n2 * mol_coarse.n3;
Nf = mol_fine.n1 * mol_fine.n2 * mol_fine.n3;
ggrid_c = round([grid_c.gkx,grid_c.gky,grid_c.gkz] * mol_coarse.supercell.' /(2*pi));
ggrid_f = round([grid_f.gkx,grid_f.gky,grid_f.gkz] * mol_fine.supercell.' /(2*pi));

rho_cg0 = fft3(rho_c) / Nc;
rho_cg0 = rho_cg0(:);
rho_cg = rho_cg0(grid_c.idxnz);

rho_fg = zeros(grid_f.ng,1);
rho_fgn = zeros(mol_fine.n1,mol_fine.n2,mol_fine.n3);

[found,idxrefk] = ismember(ggrid_c,ggrid_f,'rows');
if ~all(found)
    warning(' %d can not find conter part', sum(~found));
end
rho_fg(idxrefk) = rho_cg(:);
rho_fgn(grid_f.idxnz) = rho_fg;
rho_f = real(ifft3(rho_fgn)) * Nf;


end