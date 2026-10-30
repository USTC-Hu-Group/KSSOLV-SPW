function S = phaseSum(mask_group,coefs_group)
% this function calculate the selective summatioin of the coefs_matrix 
% mask_group is a logistic tensor [cur_len,nops,cur_len,ngroup]
% coefs_group is a complex tensor [cur_len,nops,ngruop]
% In projection, P_jk e^(iG.r) = \sum D^*_kj(g|tau} e^(-1i gG.tau) e^(i gG.r)
% dim of {g|tau} = nops, number of G = cur_len * ngroup.
% the coefs_group stores the coefs D^*_kj(g|tau} e^(-1i gG.tau) e^(i gG.r)
% the mask_group stores the localtion of gG(i=1:cur_len) = G_i
% so the dimension of mask_group is cur_len times larger than coefs_group.
% the result of the selective summation gives S [cur_len,cur_len,ngroup]
% [cur_len,cur_len] stores cur_len row vectors, and the coefs of a certain
% row vector irow is S(irow,:,igroup).

% see genSPWs_allirep_memory_1.m for more details.
% created by Liangyu Wang, 2025/11/25
% University of Science and Technology of China
if 1
    [cur_len,nops,ngroup] = size(coefs_group);
    rep = round(nops/cur_len);
    
    phase_value = zeros(nops*ngroup*cur_len,1);
    len_coefs_nz = nops*ngroup; 
    mask_group = permute(mask_group,[2,1,3,4]);
    coefs_group = permute(coefs_group,[2,1,3]);
    start = 1;
    for i = 1:cur_len
        phase_value(start:start+len_coefs_nz-1) = coefs_group(squeeze(mask_group(:,:,i,:)));
        start = start + len_coefs_nz;
    end
    phase_value = reshape(phase_value,rep,[]);
    phase_value = sum(phase_value,1);
    phase_value(abs(phase_value)<1e-2) = 0;
    phase_value = reshape(phase_value,cur_len*ngroup,[]);
    S = reshape(phase_value.',cur_len,cur_len,[]);
    S = permute(S,[2,1,3]);
else
    
    [cur_len,nops,ngroup] = size(coefs_group);
    rep = round(nops/cur_len);
    
    phase_value = zeros(nops*ngroup*cur_len,1);
    len_coefs_nz = nops*ngroup; 
    mask_group = permute(mask_group,[2,1,3,4]);
    coefs_group = permute(coefs_group,[2,1,3]);
    coefs_group = reshape(coefs_group,nops,[]);
    start = 1;
    for i = 1:cur_len
        phase_value(start:start+len_coefs_nz-1) = coefs_group(reshape(squeeze(mask_group(:,:,i,:)),nops,[]));
        start = start + len_coefs_nz;
    end
    phase_value = reshape(phase_value,rep,[]);
    phase_value = sum(phase_value,1);
    phase_value(abs(phase_value)<1e-2) = 0;
    phase_value = reshape(phase_value,cur_len*ngroup,[]);
    S = reshape(phase_value.',cur_len,cur_len,[]);
    S = permute(S,[2,1,3]);
end

end