function rho = symcharge(cry,rho,S)
n1 = cry.n1;
n2 = cry.n2;
n3 = cry.n3;
if cry.nspin == 1
    nsym = size(S.symops,1);
    rhog = fft3(rho);
    rhog = genRrhog(cry,rhog,S);
    rho = ifft3(rhog)/nsym;
    rho = real(reshape(rho.psi,n1,n2,n3));
elseif cry.nspin == 2
    nsym = size(S.symops,1) + size(S.symops_trs,1);
    rhog = cell(2,1);
    rhog_sum = cell(2,1); 
    for ispin = 1:length(rhog)
        rhog{ispin} = fft3(rho{ispin});
        rhog_sum{ispin} = genRrhog(cry,rhog{ispin},S);
    end
    
    rhog_sum{1} = rhog_sum{1} + genRrhog_trs(cry,rhog{2},S);
    rhog_sum{2} = rhog_sum{2} + genRrhog_trs(cry,rhog{1},S);
    
    for ispin = 1:length(rhog)
        rho{ispin} = ifft3(rhog_sum{ispin})/nsym;
        rho{ispin} = real(reshape(rho{ispin}.psi,n1,n2,n3));
    end
elseif cry.nspin == 4
    error('Symmetrized Charge is not written for NCL.')
end

end



function Rrhog = genRrhog(cry,rhog0,S)
rec = 2*pi*inv(cry.supercell)';

rotmat = rotReal2Rec(cry,S.symops(:,1));
trans_mat = S.symops(:,2);
istrans = sum(abs(cell2mat(trans_mat)),2) > 1e-5;
grid = Ggrid(cry,cry.ecut2);
rhog0 = rhog0(grid.idxnz);
kcoefs = cat(2,grid.gkx,grid.gky,grid.gkz);
klabel = round(kcoefs/rec);


nsym = size(rotmat,1);
Rrhog = rhog0;
for i = 2:nsym
    klabel_inv = klabel*round(inv(rotmat{i}).');
    [found, idx_inv] = ismember(klabel_inv,klabel,'rows');
    if ~all(found)
        warning(' %d can not find conter part', sum(~found));
    end
    if istrans(i)
        tau = trans_mat{i};
        trans_phase = mod(klabel * tau',1);
        trans_phase = exp(-1j*2*pi*trans_phase);
    else
        trans_phase = 1;
    end
    Rrhog = Rrhog + rhog0(idx_inv).*trans_phase;
end
Rrhog = Wavefun(Rrhog,cry.n1,cry.n2,cry.n3,grid.idxnz);
end

function Rrhog = genRrhog_trs(cry,rhog0,S)
rec = 2*pi*inv(cry.supercell)';

rotmat = rotReal2Rec(cry,S.symops_trs(:,1));
trans_mat = S.symops_trs(:,2);
istrans = sum(abs(cell2mat(trans_mat)),2) > 1e-5;
grid = Ggrid(cry,cry.ecut2);
rhog0 = rhog0(grid.idxnz);
kcoefs = cat(2,grid.gkx,grid.gky,grid.gkz);
klabel = round(kcoefs/rec);


nsym = size(rotmat,1);
Rrhog = zeros(grid.ng,1);
for i = 1:nsym
    klabel_inv = klabel*round(inv(rotmat{i}).');
    [found, idx_inv] = ismember(klabel_inv,klabel,'rows');
    if ~all(found)
        warning(' %d can not find conter part', sum(~found));
    end
    if istrans(i)
        tau = trans_mat{i};
        trans_phase = mod(klabel * tau',1);
        trans_phase = exp(-1j*2*pi*trans_phase);
    else
        trans_phase = 1;
    end
    Rrhog = Rrhog + rhog0(idx_inv).*trans_phase;
end
Rrhog = Wavefun(Rrhog,cry.n1,cry.n2,cry.n3,grid.idxnz);
end




