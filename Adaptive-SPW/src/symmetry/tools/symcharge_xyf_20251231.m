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
    if 1 
        rhog_sum{1} = rhog_sum{1} + genRrhog_trs(cry,rhog{2},S);
        rhog_sum{2} = rhog_sum{2} + genRrhog_trs(cry,rhog{1},S);
        rhog_sum = fill_rho(cry,rhog_sum,S);
        for ispin = 1:length(rhog)
            rho{ispin} = ifft3(rhog_sum{ispin})/nsym;
            rho{ispin} = real(reshape(rho{ispin}.psi,n1,n2,n3));
        end
    else
        for ispin = 1:length(rhog)
            rho{ispin} = ifft3(rhog{ispin});
            rho{ispin} = real(reshape(rho{ispin}.psi,n1,n2,n3));
        end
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
grid = Ggrid(cry);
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
grid = Ggrid(cry);
rhog0 = rhog0(grid.idxnz);
kcoefs = cat(2,grid.gkx,grid.gky,grid.gkz);
klabel = round(kcoefs/rec);


nsym = size(rotmat,1);
Rrhog = zeros(size(rhog0,1),size(rhog0,2));
% Rrhog = rhog0;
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

function rhofill=fill_rho(cry,rhog,S)
rhofill=rhog;
rec = 2*pi*inv(cry.supercell)';
rotmat = rotReal2Rec(cry,S.symops(:,1));
trans_mat = S.symops(:,2);
rotmat_trs=rotReal2Rec(cry,S.symops_trs(:,1));
trans_mat_trs=S.symops_trs(:,2);
istrans = {sum(abs(cell2mat(trans_mat)),2) > 1e-5;sum(abs(cell2mat(trans_mat_trs)),2) > 1e-5};

grid = Ggrid(cry);
filled=cell(2,1);
filled{1}=zeros(grid.ng,1);
filled{2}=zeros(grid.ng,1);
kcoefs = cat(2,grid.gkx,grid.gky,grid.gkz);
klabel = round(kcoefs/rec);
%{
for isym=1:size(S.symops,1)
    klabel_inv = klabel*round(inv(rotmat{isym}).');
    [found, idx_inv] = ismember(klabel_inv,klabel,'rows');
    filled{1}(filled{1}(:,1)>idx_inv,1)=idx_inv(filled{1}(:,1)>idx_inv,1);
    filled{2}(filled{2}(:,1)>idx_inv,1)=idx_inv(filled{2}(:,1)>idx_inv,1);
end
for isym=1:size(S.symops_trs,1)
    klabel_inv = klabel*round(inv(rotmat_trs{isym}).');
    [found, idx_inv] = ismember(klabel_inv,klabel,'rows');
    filled{1}(filled{1}(:,1)>=idx_inv(:,1),1)=idx_inv(filled{1}(:,1)>=idx_inv,1);
    filled{1}(filled{1}(:,1)>=idx_inv(:,1),2)=2;
    filled{2}(filled{2}(:,1)>=idx_inv(:,1),1)=idx_inv(filled{2}(:,1)>=idx_inv,1);
    filled{2}(filled{2}(:,1)>=idx_inv(:,1),2)=1;
end
%}
for ig=1:grid.ng
    if filled{1}(ig)==1
        continue
    end
    for isym=1:size(S.symops,1)
        klabel_inv = klabel(ig,:)*round(inv(rotmat{isym}).');
        [found, idx_inv] = ismember(klabel_inv,klabel,'rows');
        if istrans{1}(isym)
            tau = trans_mat{isym};
            trans_phase = mod(klabel(ig,:) * tau',1);
            trans_phase = exp(-1j*2*pi*trans_phase);
        else
            trans_phase = 1;
        end
        for is=1:cry.nspin
            rhofill{is}.psi(idx_inv)=rhofill{is}.psi(ig)*trans_phase;
            filled{is}(idx_inv)=1;
        end
    end
    for isym=1:size(S.symops_trs,1)
        klabel_inv = klabel(ig,:)*round(inv(rotmat_trs{isym}).');
        [found, idx_inv] = ismember(klabel_inv,klabel,'rows');
        if istrans{2}(isym)
            tau = trans_mat_trs{isym};
            trans_phase = mod(klabel(ig,:) * tau',1);
            trans_phase = exp(-1j*2*pi*trans_phase);
        else
            trans_phase = 1;
        end
        rhofill{1}.psi(idx_inv)=rhofill{2}.psi(ig)*trans_phase;
        rhofill{2}.psi(idx_inv)=rhofill{1}.psi(ig)*trans_phase;
        filled{1}(idx_inv)=1;
        filled{2}(idx_inv)=1;
    end
end
end




