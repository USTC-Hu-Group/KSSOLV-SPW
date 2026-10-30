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
    nsym = size(S.symops,1) + size(S.symops_trs,1);
    if nsym == 0
        error('No symmetry operation is available for NCL symmetrization.')
    end

    rhog = cell(4,1);
    for ispin = 1:4
        rhog{ispin} = fft3(rho{ispin});
    end
    rhog_sum = genRrhog_ncl(cry,rhog,S);

    for ispin = 1:4
        rho{ispin} = ifft3(rhog_sum{ispin})/nsym;
        rho{ispin} = real(reshape(rho{ispin}.psi,n1,n2,n3));
    end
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

function Rrhog = genRrhog_ncl(cry,rhog0,S)
% Symmetrize (charge,mx,my,mz). Magnetization is an axial vector and
% changes sign under time reversal. Fractional translation acts only on
% the spatial Fourier coefficients and is common to all four components.

rec = 2*pi*inv(cry.supercell)';
grid = Ggrid(cry,cry.ecut2);
kcoefs = cat(2,grid.gkx,grid.gky,grid.gkz);
klabel = round(kcoefs/rec);

rhog_coef = complex(zeros(grid.ng,4));
for ispin = 1:4
    rhog_coef(:,ispin) = rhog0{ispin}(grid.idxnz);
end

rhog_sum = complex(zeros(grid.ng,4));
rhog_sum = accumulateNclOperations(cry,klabel,rhog_coef,S.symops, ...
    S.axial_rotations,1,rhog_sum);
rhog_sum = accumulateNclOperations(cry,klabel,rhog_coef,S.symops_trs, ...
    S.axial_rotations_trs,-1,rhog_sum);

Rrhog = cell(4,1);
for ispin = 1:4
    Rrhog{ispin} = Wavefun(rhog_sum(:,ispin),cry.n1,cry.n2,cry.n3, ...
        grid.idxnz);
end
end

function rhog_sum = accumulateNclOperations(cry,klabel,rhog_coef, ...
        symops,axial_rotations,time_reversal_sign,rhog_sum)

if isempty(symops)
    return;
end

rotmat = rotReal2Rec(cry,symops(:,1));
trans_mat = symops(:,2);
istrans = sum(abs(cell2mat(trans_mat)),2) > 1e-5;

for i = 1:size(symops,1)
    klabel_inv = klabel*round(inv(rotmat{i}).');
    [found,idx_inv] = ismember(klabel_inv,klabel,'rows');
    if ~all(found)
        error('%d reciprocal-grid points have no symmetry counterpart.', ...
            sum(~found));
    end

    if istrans(i)
        tau = trans_mat{i};
        trans_phase = exp(-1j*2*pi*mod(klabel*tau',1));
    else
        trans_phase = ones(size(klabel,1),1);
    end

    transformed = rhog_coef(idx_inv,:).*trans_phase;
    rhog_sum(:,1) = rhog_sum(:,1) + transformed(:,1);
    rhog_sum(:,2:4) = rhog_sum(:,2:4) + ...
        time_reversal_sign*transformed(:,2:4)*axial_rotations(:,:,i).';
end
end




