function Sparse_mat_cell = genSPWs_allirep_k(cry,ik,idx,varargin)
% This function builds the symmetrized plane-wave (SPWs) basis according to the 
% symmetry of the input <Primitive> cell.
% The SPWs are the basis functions of IRREPs of the group.
% Because of the degeneracy and transformation property between 
% bands in the same Irrep, only the first row of basis function of each
% Irrep is computed. So the number of types SPWs is the same with the number
% of the Irreps. 
%---------------------------- 
% Description of input:
% 1.cry: CRYSTAL in KSSOLV Class
% 2.idx: Although we can get the Space Group Number by pymatgen, and read
% the Irreps form Bilbao, if the input cell is a supercell, the symmetry
% operations (Ops) do not form a group. The Ops containing
% frational translations should be excluded. So the <Effective> space group
% has to change. Here the idx is left to decide latter.
% 3.varargin: the varargin should be the translation matrix, which convert
% the conventional cell to the cell you use.
% ------------------------------
% Description of output:
% the output is a cell of sparse matrix.
% each matrix is the Irrep basis, which size is (ng * m).
% the output has some difference of genSPWs and genSPWs_allirrep.
% the former one only compute the first Irrep basis of one Irrep.
% the latter one compute all of the Irrep basis.
% Although the second row basis function of one Irrep give the same
% eigenvalue, however, we need to get the eigenvectors or wavefun to gain
% the new charge density after updateX.
% Without the info of the second Irrep basis function, we need to apply
% projection operator on all wavefuns, however, the projection operation on
% wavefuns at once costs much memory and more calculation of mat_mul.
% So the storage of all Irrep basis is necessary!
% see line 86,87 %(here I change to D_j1*,20260304)
%
% created by Liangyu Wang, 2025/11/25
% University of Science and Technology of China
tic;
% Part-1-Preparation-1 <Symmetry Operations>
    kpt = cry.kpts(ik,:) * cry.supercell.' /(2*pi);

% <get the symmetry operations and Irrep Table from Bilbao>
    [Xgc,Xtc,Xrep] = read_symops_from_Bilbao_k(idx,kpt);
    % % transform the matrix representation from standard.
    % % for this part of code, please see 'trans_symops' 
    % % 
    if ~isempty(varargin) 
        if isscalar(varargin)
           transmat = varargin{1};
           transmat_rot = transmat(1:3,1:3);
           if size(transmat,2) < 4 
              transmat_trans = [0;0;0];
           else
                transmat_trans = transmat(1:3,4);
           end
        else
            transmat_rot = varargin{1};
            transmat_trans = varargin{2};
        end

        Xgc = trans_symops(Xgc,transmat_rot,transmat_trans);
        Xtc(:,1) = trans_symops(Xtc(:,1),transmat_rot,transmat_trans);
        % Xrep = correct_all_irreps_vectorized(Xrep, L_g_list, kpt);
    end
    trans = genTrans(Xtc);
% Part-1-Preparation-2 <Irreducible Representations> 
    % 1-2-1: the reference of each Irrep.
    
    [nirep,nops] = size(Xrep);
     dimirep = cell2mat(cellfun(@(x) size(x,1),Xrep(:,1),'UniformOutput',false));
     tirepidx = repelem(1:length( dimirep),  dimirep);
     nireptot = length(tirepidx);
     irep_ref = zeros(nirep,1);
     cont_irep = zeros(nirep,1);
     for ir = 1:nireptot
         irep = tirepidx(ir);
         cont_irep(irep) = cont_irep(irep) + 1;
         irep_ref(irep,cont_irep(irep)) = ir;
     end
     clear("cont_irep")
    % 1-2-2: the conjugate of the <first row> of Matrix element of each
    % Irrep.
    % Note: here we store the <conjugate> of the Irrep D_1k^(\alpha)*.
    % In the projection theory, the element D_k1^* should be chosen instead
    % of D_ik^*, but due the definition of representation, the Matrix
    % representation of plane-waves differs by the traditional one by a
    % transpose, so the D_1k^* is chosen here.
    Xreptmat = [];
    for ir = 1:nirep
        % fprintf('ff')
        % Xreptmat = vertcat(Xreptmat,cell2mat(cellfun(@(x) x(1,:)',Xrep(ir,:),'UniformOutput',false)));
        Xreptmat = vertcat(Xreptmat,cell2mat(cellfun(@(x) conj(x(:,1)),Xrep(ir,:),'UniformOutput',false))); %(here I change to D_j1*,20260304)
    end
   % 1-2-3: the character of each Irrep.
    C = cell2mat(cellfun(@(x) trace(x), Xrep, 'UniformOutput', false));  % [nirep x nOps]
   

% Part-2-G_index_under_rotation-1 < lists of Indices related to rotation >

    % 2-1-1: generate the rotation matrix of each symmetry operations.
    % here, the gidx stores the rotated index.
    % for example, the G list [0,0,0;1,0,0;0,1,0;0,0,1] is rotated to
    % [0,0,0;1,0,0;0,0,1;0,1,0]. then, the index is [1,2,4,3]. 
    % Use Generators and the generate relation to get all matrix Reps.
    gidx_set = genGidx_set(cry,Xgc,ik);
    % gidxt is ng*n_ops, the index of rotation matrix.
    gidxt = ref_Gidx(gidx_set,Xtc(:,2));
    clear('gidx_set');
    ng = size(gidxt,1);
    
    % 2-1-2: generate the rotation invariant PW groups.
    % We devide the generation of SPWs into several group, each group
    % contains the PWs which have the same dimension of the inv-subspace.
    gidxt0 = filter_gidx(gidxt);
    uni_ele_0 = computeIndex(gidxt0);
    clear('gidxt0');
    lens = cellfun(@length, uni_ele_0); 
    unique_lens = unique(lens);
    
    % 2-1-3: data storage initiate
    % store the Irrep distribution
    % distri_rec_all stores the Irrep number of each rot_inv group.
    distri_rec_all = cell(length(unique_lens),1);
    % Sparse_mat_cell stores the SPWs for Irreps.
    Sparse_mat_cell = cell(nirep,max(dimirep));

% Part-3-distribution of Irreps. <the multiplicity of Irreps in each rot-inv
% group>
    % we seperate the rot_inv groups by length, so that we can use matrix 
    % sum or multiplication only once instead of doing that in 
    % 'for loop' for every rot-inv group. 
    for i_len = 1:length(unique_lens)
    % 3-1-1: get the rotation property of PWs in the group
        % length/size of the rot_inv subspace.(1,2,4,6,8,12,24,48)
        cur_len = unique_lens(i_len);
        
        % get the index of the group of the same length.
        idx_group = find(lens == cur_len);
        fprintf('    lenth of subspace = %3d, number of subspace = %3d\n',cur_len,length(idx_group));
        % get the index of a group of plane waves.
        group_cells = uni_ele_0(idx_group);  % cell(ngroup_len,1)
        
        % convert to matrix form.
        group_mat = cell2mat(group_cells); % matrix(ngroup_len,len)
        clear('group_cells');
        
        % the rotation property of each PW in group_mat          
        gidx_group = gidxt(reshape(group_mat.',[],1),:); % matrix(len*ngroup_len,nops)

    % 3-1-2: calculate the <phase factor> caused by fractional translation.
    % phase = e^(-1j* gG * tau)  {g|tau} is one sym_op
        gtphase_group = genGTphase(cry, gidx_group, trans,ik); % matrix(len*ngroup_len,nops)
        gtphase_group = exp(-1j * 2 * pi * gtphase_group); % matrix(len*ngroup_len,nops)
        
        % reshape the phase matrix to tensor.
        % because to get the character of sym_ops in each rot_inv group,
        % we need to do summation of certain element in one row
        % accodring to the rule: gG == G.
        % by reshaping the coefs matrix to tensor [cur_len,nops,ngroup_len]
        % the selection rule is more clear.
        gtphase_group = reshape(gtphase_group.', [nops, cur_len, length(idx_group)]);
        % change the dim12. means the transpose of gtphase_group(:,:,i)
        gtphase_group =  permute(gtphase_group,[2,1,3]);

     % 3-1-3: build the <Summation rule> of phase factor tensor.   
        % the build of gidx_group aims to give an logistic array to calculate 
        % distribution of the Irreps. sum(phase(idx),2), where the idx
        % fulfil R(idx)(G) = G. the SPW is invariant under this operator.
        % R(idx)(G) comes for gidx_group, and G comes form group_mat.

        % reshape gidx_group to the same size of gtphase_group.
        % [nGroupPerLen * cur_len, nOps] -> [nOps, cur_len, igroup]
        gidx_group = reshape(gidx_group', [nops, cur_len, length(idx_group)]);
        % transpose of dim12. [cur_len, nOps, igroup]
        gidx_group = permute(gidx_group,[2,1,3]);
        
        % 4. get the logistic number, to decide which element to consider
        % in summation to get the distribution of Irreps.
        % permute(group_mat, [2 3 1]) transform group_mat
        % [igroup, cur_len] to [cur_len,1,igroup]
        % (:,:,1)/(:,:,2) = [62;455]/[123;4494]
        % [cur_len, nOps, igroup] == [cur_len,1,igroup]
        % mask(i,:,j) tells for the i_th G in j_th group, which sym_op transform
        % G_ij to itself. 
        mask = gidx_group == permute(group_mat, [2 3 1]); % [cur_len x nOps x nGroupPerLen]

     % 3-1-4: calculate the <Character> of Irreps in each rot_inv group.
        % calculate the trace of matrix Reps, sum over cur_len_ops.
        % Note that we are calculating the matrix Rep on the basis of size
        % cur_len, so the matrix size should be cur_len*cur_len, and there
        % will be nOps matrices. the trace should be the sum of cur_len.
        temp = sum(gtphase_group .* mask, 1); % [1 x nOps x nGroupPerLen]
        trace_group = reshape(temp, size(gtphase_group, 2), size(gtphase_group, 3)); % [nOps x nGroupPerLen]
        clear('mask','temp')
        % 6. calculate the Irrep distribution: distri_rec

     % 3-1-5: calculate the <Multiplicity> of Irreps in each rot_inv group.   
        % n(i) = \sum_g chi(g) chi_i^*(g).
        distri_rec_group = real(( conj(C) * trace_group) / nops).';            % [nGroupPerLen x nirep]
        % distri_rec_group(abs(distri_rec_group)<1e-2) = 0;
        distri_rec_group = round(distri_rec_group);
        clear('trace_group')
        
        % 7. save the result.
        distri_rec_all{i_len} = distri_rec_group;
    
    %-------------------------------------------------------------------------%
    % the <irreps distribution> of group of index of length (cur_len) is already calculated.
    % the result is stored in distri_rec_group(length(idx_group),nirep)
    % the useful infos in the next step (calculate irrep basis) are:
    % 1. gtphase_group: [cur_len, nOps, length(idx_group)]
    % 2. irreps: 
    % <1,2> together consists the coefs of irrep basis without filting.
    % 3. gidx_group: [cur_len, nOps, length(idx_group)]
    % 4. group_mat: [length(idx_group), cur_len]
    %    permute(group_mat, [2 3 1]):  [cur_len, 1, length(idx_group)]
    % 5. <use of mask> 
    %    mask = gidx_group == permute(group_mat, [2 3 1]); % [cur_len x nOps x nGroupPerLen]
    % <3,4,5> contributes to summation of coefs.
    % 6. filter: How to do it in a fast way? 


% Part-4-construct SPWs First Row of each Irreps

    % 4-1-1: build the <Summation rule> of phase_group of each Irreduciable basis.    
        % group_mat_group is the list of the rot_inv group
        % [1,1,len,ngroup] e.g. [32;1605]/[63;1547]
        group_mat_group = reshape(group_mat',[1,1,cur_len,length(idx_group)]); 
        % gidx_group_group is the list of rotation of all G in rot_inv groups
        % [len, nops, 1, ngroup] 1 in dim3 means same for len
        gidx_group_group = reshape(gidx_group,[cur_len,nops,1,length(idx_group)]);


        % mask group list gives the sum rule
        % [len, nops, len, ngroup]
        % e.g. [2*24] == 32/ [2*24] == 1605 as mask_group(:,:,:,1);
        % [len,ops,1,ngroup] == [1,1,len,ngroup]
        % [len,nps] == len(1:len)
        % so mask_group(:,:,i,j) tells the location of G_ij in the matrix
        % gG (cur_len, nops). If we sum up nops, we will get a column vector
        % v(cur_len,1) tells the coefs of G_i in P_11 G_kj(k = 1:cur_len).
        mask_group = (gidx_group_group == group_mat_group);
        clear('gidx_group_group','group_mat_group');
        
        % because we need to seperate the basis of different Irrep, and the
        % dimension of Irreps is not large, we do the second 'for loop'. 
        for irep_s = 1:nirep
            % calculate the contribution of each group to this Irrep.
            % we need to know the number of vectors to select form the
            % groups.
            % fprintf(' %d %d \n',i_len,irep_s)
            dim_s = dimirep(irep_s);
            irep_idx = irep_ref(irep_s,1);
            ncont_irep = max(distri_rec_group(:,irep_s));
            if ncont_irep < 1
                continue
            end
     % 4-2-1: calculate the <phase factor> of each projected PW. 
     % P_11 e^{iG.r} = \sum D_11(g\tau)^* e^(-1i gG.tau) e^(igG.r)
     % we store the coefs D_11^*(g\tau) e^(-1i gG.tau)
     % I think Xreptmat has already do the conjugate part.

            coefs_group = gtphase_group .* Xreptmat(irep_idx,:);


     % 4-2-2: calculate the coefficients of each PW after projection.
     % for the PWs cur_len * ngroup, we should project out SPWs of the same
     % length. the coefs of SPWs is stored in S(cur_len,cur_len,ngroup)
     % S(i,:,j) means for the i_th PW in j_th group, the projected SPW
     % P_11 G_ij = \sum_k S(i,k,j) G_kj        
            if 0
            S = sum(reshape(coefs_group,[cur_len,nops,1,length(idx_group)]) .* mask_group,2);
            S = squeeze(S);
            S(abs(S) < 1e-2) = 0;
            else
                S = phaseSum(mask_group,coefs_group);
            end
            
            clear('coefs_group');

     % 4-3-1: build the <identify matrix>.
     % many of the projected SPWs cur_len*ngroup are <linear dependent>
     % We only need the <linear independent> SPWs.
     % By label the nonzero element as 1, we can filter the vector differs
     % by a phase factor by using the function 'unique'.
     
            % find the nonzero position, and filter the independent vector.
            % S_01 tells which row vector to select.
            S_01 = S~=0;


     % 4-3-2: select <linear independent> vectors.
            for icont_irep = 1:ncont_irep
                % select the groups that contribute 'icont_irep' vectors.
                % although we can decide which SPW is unique, but the
                % number of the unique vectors may exceed the number we
                % want, that is because if translation exists, <zero
                % vector>
                % will come out. So we need to select the last icont_irep 
                % SPWs to avoid over-select.
                % it is also convient for us to build sparse matrix if the
                % vectors contribute equally in each part.

                % idxnz_s tell the index of the group_len which contribute 
                % icont_irep basis in rot-inv group.
                idxnz_s = distri_rec_group(:,irep_s) == icont_irep;
                ngroup_nz = sum(idxnz_s);
                if cur_len < 2
                     % if the length of the rot-inv group is only 1, the
                     % tensor can not stay in the form [1,nops,1], so we
                     % specify this situation.
                     S_irep = S(1,:,idxnz_s);
                     value_irep = S_irep(:);
                     % cols_irep = int32(repmat(1:size(S_irep,4),1,cur_len));
                     cols_irep = int32(repelem(1:ngroup_nz,cur_len));
                     rows_irep =  reshape(group_mat(idxnz_s,:).',[],1);
                     sparse_mat = sparse(rows_irep,cols_irep,value_irep,ng,ngroup_nz);
                 else
                    % get the coefs
                    S_irep = S(:,:,idxnz_s);
                    % need to build referance.
                    % [cur_len1,cur_len2,1,ngroup_icount]
                    % S_ref_irep = S_01(:,:,irep_ref(irep_s,1),idxnz_s);
                    S_ref_irep = S_01(:,:,idxnz_s);
                    % [cur_len1*ngroup_icount, cur_len2]
                    % reshape back to matrix, the row vectors are all
                    % vectors in ngroup_icount.
                    S_ref_irep_mat = reshape(permute(S_ref_irep,[1,3,2]),cur_len*ngroup_nz,cur_len);
                    % find the unique combinations. label the unique
                    % vectors as 1,2,...,n
                    [~,~,s_ref_log_b] = unique(S_ref_irep_mat,'rows');
                    % reshape the unique label back to [cur_len(number of vectors), nggroup_icount]
                    % each column represent the unique label, need to
                    % select icount_rep from them.
                    s_ref_log_b = reshape(s_ref_log_b,cur_len,[]);
                    % [s_ref, s_ref_a,s_ref_b] = unique(s_ref_log_b,'rows')
                    % uni_ref_a = zeros(icont_irep, size(S_ref_irep,4));

                    value_irep = zeros(icont_irep*ngroup_nz,cur_len);
                    % cols_irep = int32(repmat(1:icont_irep*size(S_irep,4),1,cur_len));
                    cols_irep = int32(repelem(1:icont_irep*ngroup_nz,cur_len));
                    rows_irep = reshape(repmat(group_mat(idxnz_s,:),1,icont_irep).',[],1)';

                    % to select unique vector from a rotation invariant
                    % group of number cur_len, we can not aviod 'for loop'
               
                    % one 'for loop'
                    % we can not do 'unique' for all group only once.
                    for inggroup = 1:ngroup_nz
                        [~,a,~] = unique(s_ref_log_b(:,inggroup));
                        % the uni_ref_a pick the icount_irep number form
                        % the end, because zero vector [0,0,...,0] will
                        % appear. this zero vector will be labeled as 1,
                        % and we should avoid to pick the first index.
                        uni_ref_a = a(end + 1 - icont_irep:end);
                        value_irep(icont_irep*(inggroup -1)+1:icont_irep*inggroup,:) = S_irep(uni_ref_a,:,inggroup);
                    end
                   
                    value_irep = reshape(value_irep',[],1)';
                    sparse_mat = sparse(rows_irep,cols_irep,value_irep,ng,icont_irep*ngroup_nz);              
                end 
    
        % 4-3-2: do <nomalization> of SPWs.
                % do nomalization of the sparse matrix vectors.
                % if zero vector exists, there will NOT be an error.
                % You need to check whether NAN exist.
                col_norms = sqrt(sum(abs(sparse_mat).^2,1));
                D = spdiags(1./col_norms.', 0, size(sparse_mat,2), size(sparse_mat,2));  % n×n 对角矩阵 
                sparse_mat = sparse_mat*D;
                % cat the irrep basis
                Sparse_mat_cell{irep_s,1} =  horzcat(Sparse_mat_cell{irep_s,1},sparse_mat);
                if 1
  % Part-5-construct SPWs of D_jj (j>1) <the second/third Rows SPWs of Irreps more the dim 1> 
       % here, we need to apply P_j1 to \psi_1 to get psi_j.
       % where: \psi_1 = \sum_k value_k e_k
       % P_j1 \psi_1 = \sum_k value_k   P_j1 e_k
       % so P_j1 e_k need to do the similar step 4 without select/unique.
       % and we need to apply a combination of P_j1 e_k with the coefs
       % value_k.

       % 5-1-1: construct the coefs_group_proj.
       % the sparse_mat_proj stores the value_k.
                    if dim_s > 1
                       clear('S_irep','S_ref_irep','S_ref_irep_mat');
                       % do the projection P_k1 for the irreducible basis.
                       rows_phase_proj = repelem(1:icont_irep*ngroup_nz,cur_len); 
                       cols_phase_proj = reshape(1:cur_len*ngroup_nz,cur_len,ngroup_nz)';
                       cols_phase_proj = reshape(repmat(cols_phase_proj',icont_irep,1),1,[]);
                       sparse_mat_proj = sparse(rows_phase_proj,cols_phase_proj,value_irep,icont_irep*ngroup_nz,cur_len*ngroup_nz);
                       
                       for idim = 2:dim_s
      % 5-1-2: compute <P_j1 G_i,ngroup_nz>
      % instead of step 4, we do not need to select special/unique vectors.
      % because \psi_1 = \sum_k coefs_k e_k
      % the summatioin of k in a rot-inv group means we need all the row
      % vectors instead of selecting icount_irep form them.
   

                           %%%%%%%%%%% NEW EDIT 25/11/24/ 17:07 %%%%%%%%%%
                           coefs_group = gtphase_group(:,:,idxnz_s) .* Xreptmat(irep_ref(irep_s,idim),:);
                           if 0
                               S_irep_proj = sum(reshape(coefs_group,[cur_len,nops,1,ngroup_nz]) .* mask_group(:,:,:,idxnz_s),2);
                               S_irep_proj = squeeze(S_irep_proj);
                               S_irep_proj(abs(S_irep_proj) < 1e-2) = 0;
                           else
                               S_irep_proj = phaseSum(mask_group(:,:,:,idxnz_s),coefs_group);
                           end

      % 5-1-3: compute < \sum_i value_i (P_j1 G_i,ngroup_nz)>
                           % reshape the vector to matrix(cur_len*ngroup,cur_len)
                           S_irep_proj_mat = reshape(permute(S_irep_proj, [1 3 2]), [], size(S_irep_proj, 2));
                           % (icount_irep*ngroup,cur_len*ngroup) * (cur_len*ngroup,cur_len)  
                           value_proj = sparse_mat_proj*S_irep_proj_mat;
                           % value_proj(icount_irep*ngroup,cur_len) each
                           % row is a vector.
                           value_proj = reshape(value_proj.',1,[]);
                           value_proj(abs(value_proj)<1e-2) = 0;
                           sparse_mat_p = sparse(rows_irep,cols_irep,value_proj,ng,icont_irep*ngroup_nz);
       % 5-1-4: do <nomalization> of SPWs.                  
                           col_norms = sqrt(sum(abs(sparse_mat_p).^2,1));
                           D = spdiags(1./col_norms.', 0, size(sparse_mat_p,2), size(sparse_mat_p,2));  % n×n 对角矩阵 
                           sparse_mat_p = sparse_mat_p*D;
                           % fprintf('ngroup = %d, irep = %d , idim = %d\n',i_len,irep_s,idim);
                           Sparse_mat_cell{irep_s,idim} =  horzcat(Sparse_mat_cell{irep_s,idim},sparse_mat_p);
                       end  % idim_irep
                    end % dim_irep > 1?
                end
            end % icount_end
        end % irep_end
    end % ilen_end
    timep_end = toc;
    fprintf('End of generating <Symmetrized Plan Waves>.\n');
    fprintf('    SPWs <time> is %5f s\n',timep_end);
    fprintf('SPWs dimension report:\n')
    for irep = 1:nirep
        fprintf('    Irep = %2d, dim = %d, number of SPWs = %5d\n',irep,dimirep(irep),size(Sparse_mat_cell{irep,1},2));
    end
    dim_spw = sum(cell2mat(cellfun(@(x)size(x,2),Sparse_mat_cell(:),'UniformOutput',false)));
    if dim_spw == ng
        fprintf('Pass dimension check! The Projected SPWs and PWs have the same dimension.\n');
    else
        error('Error! \n The dimension of SPWs and PWs do not match. <Check the symmetry> \n');
    end
end


% function Xtc_transform = trans_symops(Xtc,P,p)
% % This transform the rotation and translation 4*4 matrix 
% % form Conventional setting in Supercell to conventional Primitive cell.
% % Although the origin shift exists, this code do not change the origin. 
% 
% % Assuming we have the conventional cell, and its Matrix Representation of
% % the sym_ops, to transform them to the Matrix Representation under the
% % primitive cell (your input cell), it should be:
% % basis_new = basis_old * P
% % M|new = inv(P) * M|old * P
% % here, the P should be the transformation matrix satisfying: 
% % C_prim = C_convt * P, so P = C_prim * inv(C_conv)
% % Notice that: the input matrix C here is in the column vector form, Not
% % the cry.suprecell in KSSOLV/VASP in row vector form.
% Xtc_rot = cellfun(@(x) round(inv(P)*x(1:3,1:3)*P),Xtc(:,1),'UniformOutput',false);
% 
% Xtc_trans_mat = cell2mat(cellfun(@(x) transpose(inv(P)*x(1:3,4)),Xtc(:,1),'UniformOutput',false));
% Xtc_trans_mat = round(Xtc_trans_mat, 4);
% Xtc_trans_mat = mod(Xtc_trans_mat,1);
% Xtc_trans = mat2cell(Xtc_trans_mat,ones(1,size(Xtc_trans_mat,1)),size(Xtc_trans_mat,2));
% 
% Xtc_transform = cellfun(@(A,B) [A,B';0,0,0,1],Xtc_rot,Xtc_trans,'UniformOutput',false);
% end

%{
function Xtc_transform = trans_symops(Xtc,P,p)
% This transform the rotation and translation 4*4 matrix 
% form Conventional setting in Supercell to conventional Primitive cell.
% Although the origin shift exists, this code do not change the origin. 
Xtc_rot = cellfun(@(x) round(inv(P)*x(1:3,1:3)*P),Xtc(:,1),'UniformOutput',false);

Xtc_trans_mat = cell2mat(cellfun(@(x) transpose(inv(P)*x(1:3,4)),Xtc(:,1),'UniformOutput',false));
Xtc_trans_mat = round(Xtc_trans_mat, 4);
Xtc_trans_mat = mod(Xtc_trans_mat,1);
Xtc_trans = mat2cell(Xtc_trans_mat,ones(1,size(Xtc_trans_mat,1)),size(Xtc_trans_mat,2));

Xtc_transform = cellfun(@(A,B) [A,B';0,0,0,1],Xtc_rot,Xtc_trans,'UniformOutput',false);

translationp = [eye(3),p;0,0,0,1];
Xtc_transform = cellfun(@(x) inv(translationp)*x*translationp,Xtc_transform,'UniformOutput',false);
Xtc_transform = filter_rot_trans(Xtc_transform);
end

function sym_out = filter_rot_trans(sym_input)

sym_out_rot = cellfun(@(x) round(x(1:3,1:3)),sym_input,'UniformOutput',false);
sym_out_trans = cellfun(@(x) mod(x(1:3,4),1),sym_input,'UniformOutput',false);
sym_out_trans =  cellfun(@(x) (x .* (x >= 1e-3)), sym_out_trans, 'UniformOutput', false);
sym_out = cellfun(@(A,B) [A,B;0,0,0,1],sym_out_rot,sym_out_trans,'UniformOutput',false);

end
%}

%{
function [Xtc_transform, L_g_list] = trans_symops(Xtc, P, p)
    % Xtc: 输入的 4*4 对称操作 cell 数组 (来自 Bilbao Conventional Cell)
    % P: 3*3 转换矩阵 (新基矢在旧基下的表示)
    % p: 3*1 原点平移向量 (新原点在旧坐标系下的坐标)
    % Xtc_transform: 取模 1 后的新对称操作
    % L_g_list: 每个操作对应被模掉的平移向量 (用于修正不可约表示)
    
    if size(p,1) < 3
        p = p.';
    end
    M = [P, p; 0, 0, 0, 1];
    invM = inv(M);
    
    % --- 1. 执行精确相似变换 (不丢失平移信息) ---
    Xtc_exact = cellfun(@(D) invM * D * M, Xtc, 'UniformOutput', false);
    
    % --- 2. 数值过滤、取模与提取 L_g ---
    [Xtc_transform, L_g_list] = filter_rot_trans(Xtc_exact);
end

function [sym_out, L_out] = filter_rot_trans(sym_input)
    tol = 1e-5;
    cleaned_ops = cell(size(sym_input));
    L_ops = cell(size(sym_input)); % 用于存储整数平移向量
    
    for i = 1:length(sym_input)
        R = round(sym_input{i}(1:3, 1:3)); 
        t_exact = sym_input{i}(1:3, 4);
        
        % 预先清理微小的浮点误差，防止 0.99999 干扰 mod 的结果
        t_exact(abs(t_exact - round(t_exact)) < tol) = round(t_exact(abs(t_exact - round(t_exact)) < tol));
        
        % 取模操作
        t_mod = mod(t_exact, 1);
        t_mod(abs(t_mod) < tol) = 0;          
        t_mod(abs(t_mod - 1) < tol) = 0;      
        
        % --- 核心：计算被切掉的平移向量 L_g ---
        % 注意：t_exact = t_mod + L_g
        L_g = round(t_exact - t_mod); 
        
        cleaned_ops{i} = [R, t_mod; 0, 0, 0, 1];
        L_ops{i} = L_g; 
    end
    
    % --- 3. 去重处理 ---
    num_ops = length(cleaned_ops);
    flat_ops = zeros(num_ops, 16);
    for i = 1:num_ops
        flat_ops(i, :) = reshape(cleaned_ops{i}, 1, 16);
    end
    
    [~, ia, ~] = unique(round(flat_ops, 6), 'rows', 'stable');
    
    sym_out = cleaned_ops(ia);
    L_out = L_ops(ia); % 确保 L_g 列表与去重后的对称操作严格对应
end
%}

function Xtc_transform = trans_symops(Xtc, P, p)
    % Xtc: 输入的 4*4 对称操作 cell 数组 (来自 Bilbao Conventional Cell)
    % P: 3*3 转换矩阵 (新基矢在旧基下的表示)
    % p: 3*1 原点平移向量 (新原点在旧坐标系下的坐标)
    % Xtc_transform: 经过基矢和原点变换后的精确对称操作 (不做 mod 1)
    
    if size(p,1) < 3
        p = p.';
    end
    M = [P, p; 0, 0, 0, 1];
    invM = inv(M);
    
    % --- 1. 执行精确相似变换 (不丢失平移信息) ---
    Xtc_exact = cellfun(@(D) invM * D * M, Xtc, 'UniformOutput', false);
    
    % --- 2. 数值过滤与去重 (不再提取 L_g) ---
    Xtc_transform = filter_rot_trans(Xtc_exact);
end

function sym_out = filter_rot_trans(sym_input)
    tol = 1e-5;
    cleaned_ops = cell(size(sym_input));
    
    for i = 1:length(sym_input)
        R = round(sym_input{i}(1:3, 1:3)); 
        t_exact = sym_input{i}(1:3, 4);
        
        % 清理微小的浮点误差 (例如将 0.99999 清理为 1.0, -0.00001 清理为 0.0)
        % 注意：这里只对接近整数的值做硬性 round，普通分数(如 0.25)保留原样
        diff_from_int = abs(t_exact - round(t_exact));
        t_exact(diff_from_int < tol) = round(t_exact(diff_from_int < tol));
        
        % 组合清洗后的精确旋转和平移 (不再进行 t = mod(t, 1) 的操作)
        cleaned_ops{i} = [R, t_exact; 0, 0, 0, 1];
    end
    
    % --- 3. 去重处理 ---
    num_ops = length(cleaned_ops);
    flat_ops = zeros(num_ops, 16);
    for i = 1:num_ops
        flat_ops(i, :) = reshape(cleaned_ops{i}, 1, 16);
    end
    
    % 使用 unique 寻找唯一行，round(..., 6) 用于消除浮点数比较误差，'stable' 保持原有顺序
    [~, ia, ~] = unique(round(flat_ops, 6), 'rows', 'stable');
    
    sym_out = cleaned_ops(ia);
end


function trans = genTrans(Xtc)
    % nsym = size(Xtc,1);
    trans = cellfun(@(x) x(1:3,4)',Xtc(:,1),'UniformOutput',false);
    trans = cell2mat(trans);
end

function rkidx_set = genGidx_set(cry,Xgc,ik)

    ngen = size(Xgc,1);
    rkidx_set = cell(ngen,1);
    
    % Transform matrix representation of sym_ops to Reciprocal lattice vector basis.
    Rec = transpose(2*pi*inv(cry.supercell));
    kpt = cry.kpts(ik,:)/Rec;

    real2rec = cry.supercell*cry.supercell';
    Xgc_r = cellfun(@(x) round(real2rec*x(1:3,1:3)*inv(real2rec)),Xgc(:,1),'UniformOutput', false);
    
    % generate plane-wave basis and its coordinates under Rec lattice vector.
    grid = Ggrid(ik,cry);
    kcoef = cat(2,grid.gkx,grid.gky,grid.gkz);  
    klabel =  round(kcoef / Rec);
    fprintf("Start generating <Rotation matrix> representation of %d generators.\n",ngen);
    for i = 1:ngen
        rotmat = Xgc_r{i,1}';
        G0 = round(kpt*rotmat - kpt);
        klabelc = klabel*rotmat + G0;
        [found, rkidx] = ismember(klabelc,klabel,'rows');
        rkidx_set{i} = int32(rkidx);
        if ~all(found)
            error(' %d can not find conter part at No.%d generator', sum(~found),i);
        end
    end
end

function refidx1 = ref_Gidx(idxlist,ref_set)

nsym = size(ref_set,1);
fprintf('Start generating <Rotation matrix> for all %d sym_ops.\n',nsym);
refidx1 = cell(1,nsym);
for i = 1:nsym
    refidx1{1,i} = ref_Gidx0(idxlist,ref_set{i});
end
refidx1 = int32(cell2mat(refidx1));
end

function refidx = ref_Gidx0(idxlist, ref)
% this code calculates the rotation matrix representation under plane-wave 
% basis. By using the generator's index and the ref_relation, the index is
% generated without fully calculation of rotation matrix of each sym_ops.
% input 'idxlist' is the index/matrix representation of the generator.
% input 'ref' is the relation between the sym_opt and the generators.
% for example: [2,3] means G = G2 * G3, the index of G should be:
% index(G) = index{3}(index{2})

    if isempty(ref)
        error('Indices array cannot be empty');
    end
    
    len = length(ref);
    for i = len:-1:1
        if i > len -1
    % for i = 1:1:len
    %     if i < 2
            refidx = idxlist{ref(i)};
        else
            refidx = idxlist{ref(i)}(refidx);
        end
    end
end


function fgidxt = filter_gidx(gidxt)
ng = size(gidxt,1);
sgidxt = sort(gidxt,2);
idx = (sgidxt(:,1) - int32((1:ng)'))==0;
fgidxt = gidxt(idx,:);
end

function unique_elements_cell = computeIndex(gidxt)
    % computeIndex - 为矩阵 a 的每行计算独立元素和类别编号
    %
    % 输入:
    %   a - n×m 矩阵，包含 n 个行向量
    %
    % 输出:
    %   unique_elements_cell - 每行的独立元素 (cell 数组)
    %   indices_cell - 每行的类别编号 (cell 数组)

    [n, ~] = size(gidxt);  % 获取矩阵的行数

    % 预分配存储索引的变量
    unique_elements_cell = cell(n, 1);  % 存储每行的独立元素
    % indices_cell = cell(n, 1);          % 存储每行的类别编号

    for i = 1:n
        % 对每一行计算独立元素和索引
        [unique_elements, ~, ~] = unique(gidxt(i, :));
        
        % 存储结果
        unique_elements_cell{i} = unique_elements;
        % indices_cell{i} = indices;  % 类别编号，用于快速分组
    end
end

function gtphase = genGTphase(cry,gidxt,tau,ik)
Rec = 2*pi*inv(cry.supercell)';
kpt_label = cry.kpts(ik,:)/Rec;
kpt_label(abs(kpt_label)<1e-5) = 0;
% disp(kpt_label)
grid = Ggrid(ik,cry);
kcoef = cat(2,grid.gkx,grid.gky,grid.gkz);
klabel = round(kcoef/Rec);

nsym = size(gidxt,2);
gtphase = zeros(size(gidxt));

plusk = sum(abs(kpt_label)) > 1e-3;
for i = 1:nsym
    idx = gidxt(:,i);
    G = klabel(idx,:);
    if plusk
    G = G + kpt_label;
    end
    gtphase(:,i) = sum(G.*tau(i,:),2);
end

gtphase = mod(gtphase,1);
gtphase(abs(gtphase) < 1e-3) = 0;
end


function irrep_new = correct_all_irreps_vectorized(irrep_bilbao, L_g_list, k_prim)
    % irrep_bilbao: 尺寸为 (nirep, nsym) 的 cell 数组。
    % L_g_list: trans_symops 提取出的 L_g 向量的 cell 数组。
    % k_prim: 在 Primitive Cell 下的 k 点坐标，例如 [-0.5; -0.5; 0]

    [nirep, nsym] = size(irrep_bilbao);
    
    % --- 1. 向量化计算所有相位因子 ---
    % 确保 k_prim 是行向量 (1 x 3)
    k_row = k_prim(:).'; 
    
    % 将所有 3x1 的 L_g 向量横向拼接成一个矩阵 (3 x nsym)
    % 这里假设 L_g_list 中的元素都是列向量
    L_mat = cell2mat(L_g_list(:).'); 
    
    % 利用矩阵乘法一次性算出所有 k * L_g 内积 (1 x 3) * (3 x nsym) -> (1 x nsym)
    k_dot_L = k_row * L_mat;
    
    % 计算所有操作的相位补偿因子 (1 x nsym)
    phases = exp(1i * 2 * pi * k_dot_L);
    
    % --- 2. 向量化应用相位修正 ---
    % 为了使用 cellfun，我们需要将一维的 phases 数组扩展为与 irrep_bilbao 尺寸相同的 cell 数组
    % repmat 复制 nirep 行，使每一行的操作列都对应相同的相位
    phase_matrix = repmat(phases, nirep, 1);
    phase_cell = num2cell(phase_matrix);
    
    % 利用 cellfun 逐元素相乘，避免了双重 for 循环
    irrep_new = cellfun(@(mat, phase) mat * phase, irrep_bilbao, phase_cell, 'UniformOutput', false);
    
    % --- 3. 向量化清除浮点误差 ---
    % 再用一次 cellfun 对所有矩阵进行数据清洗
    irrep_new = cellfun(@clean_float_noise, irrep_new, 'UniformOutput', false);
end

% 辅助函数：专门用于清洗单个矩阵的浮点误差
function M_clean = clean_float_noise(M)
    % 四舍五入到小数点后第 5 位
    M_clean = round(real(M)*1e5)/1e5 + 1i * round(imag(M)*1e5)/1e5;
    
    % 如果矩阵是纯实数，去除虚部，保持数据干净
    if all(imag(M_clean(:)) == 0)
        M_clean = real(M_clean);
    end
end