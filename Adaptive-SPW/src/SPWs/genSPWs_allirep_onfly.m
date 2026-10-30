function [Sparse_mat_cell,info] = genSPWs_allirep_onfly(cry,ik,varargin)
%GENSPWS_ALLIREP_ONFLY Scalar SPWs from the actual primitive Crystal.
%   S = genSPWs_allirep_onfly(cry,ik) generates all irrep partner rows at k.
%   [S,info] also returns Xtc (Seitz matrices), Xrep (active matrix irreps),
%   dimensions, kpoint and backend diagnostics. S{a,j} has PW rows and
%   multiplicity columns, exactly as in genSPWs_allirep_k.
%   No BCS tables, space-group number, setting matrix P or origin p are used.
%   Name/value options: PythonExecutable, OnflyRoot, Symprec, Tolerance,
%   Operations (rotations: nops-by-3-by-3; translations: nops-by-3),
%   ScalarMethod ('qr' default, 'columns', or 'svd').
%   Requires Python with onfly_irrep, numpy, scipy, sympy and spglib.
%   Scalar primitive input cells only.
%   Irrep ordering/bases are local numerical choices, not BCS labels.
%
% Adapted from genSPWs_allirep_k: orbit batching, sparse assembly and partner
% projection are retained. Dense numerical irreps require QR in place of
% the BCS support-pattern selection and roundoff-level coefficient cleanup.
if nargin < 2 || isempty(ik), ik = 1; end
assert(cry.nspin==1 && ~cry.lspinorb,'SPWs:ScalarOnly', ...
    'This public SPW implementation supports scalar nspin=1 without SOC.');

scalar_method='qr';
method_arg=find(strcmpi(varargin(1:2:end),'ScalarMethod'),1);
if ~isempty(method_arg)
    option_idx=2*method_arg-1;
    assert(option_idx<numel(varargin),'SPWs:Scalar:Method', ...
        'ScalarMethod requires a value.');
    scalar_method=char(varargin{option_idx+1});
    assert(ismember(scalar_method,{'qr','columns','svd'}), ...
        'SPWs:Scalar:Method','ScalarMethod must be qr, columns, or svd.');
    varargin(option_idx:option_idx+1)=[];
end
total_start = tic;
fprintf('Start generating <Symmetrized Plane Waves> at k-point %d using on-the-fly irreps.\n',ik);
info = spw_irreps_onfly(cry,ik,varargin{:});
irrep_seconds = toc(total_start);
basis_start = tic;
assert(strcmp(info.sector,'single'),'SPWs:ScalarOnly','Only scalar irreps are supported.');
if ~strcmp(scalar_method,'qr')
    Sparse_mat_cell=genSPWs_scalar_projected(cry,ik,info,scalar_method);
    report_generation(Sparse_mat_cell,info,irrep_seconds,toc(basis_start),total_start);
    return;
end
Xtc = info.Xtc;
Xrep = info.Xrep;
trans = info.translations;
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
    % Active unitary irreps: P_j1 = (d/|G|) sum_g conj(D_j1(g)) U(g).
    Xreptmat = [];
    for ir = 1:nirep
        Xreptmat = vertcat(Xreptmat,cell2mat(cellfun(@(x) conj(x(:,1)),Xrep(ir,:),'UniformOutput',false)));
    end
   % 1-2-3: the character of each Irrep.
    C = cell2mat(cellfun(@(x) trace(x), Xrep, 'UniformOutput', false));  % [nirep x nOps]
   

% Part-2-G_index_under_rotation-1 < lists of Indices related to rotation >

    % 2-1-1: generate the rotation matrix of each symmetry operations.
    % here, the gidx stores the rotated index.
    % for example, the G list [0,0,0;1,0,0;0,1,0;0,0,1] is rotated to
    % [0,0,0;1,0,0;0,0,1;0,1,0]. then, the index is [1,2,4,3]. 
    % Evaluate all returned operations directly in their backend order.
    gidx_set = genGidx_onfly(cry,Xtc,ik);
    % gidxt is ng*n_ops, the index of rotation matrix.
    gidxt = cell2mat(gidx_set.');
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
        fprintf('    length of subspace = %3d, number of subspaces = %3d\n',cur_len,length(idx_group));
        % get the index of a group of plane waves.
        group_cells = uni_ele_0(idx_group);  % cell(ngroup_len,1)
        
        % convert to matrix form.
        group_mat = cell2mat(group_cells); % matrix(ngroup_len,len)
        clear('group_cells');
        
        % the rotation property of each PW in group_mat          
        gidx_group = gidxt(reshape(group_mat.',[],1),:); % matrix(len*ngroup_len,nops)

    % 3-1-2: calculate the <phase factor> caused by fractional translation.
    % phase = e^(-1j* gG * tau)  {g|tau} is one sym_op
        gtphase_group = genGTphase_onfly(cry, gidx_group, trans,ik); % matrix(len*ngroup_len,nops)
        gtphase_group = exp(-1j * 2 * pi * gtphase_group); % active Seitz convention
        
        % Reshape WITHOUT conjugation: preserve the active negative phase.
        % MATLAB .' is essential here; ' would reverse the translation sign.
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
        multiplicities = ((conj(C) * trace_group) / nops).';
        assert(max(abs(multiplicities(:)-round(real(multiplicities(:))))) < 1e-7 ...
            && all(real(multiplicities(:)) > -1e-7), ...
            'SPWs:Onfly:Multiplicity','Invalid character multiplicities; check operations and PW phases.');
        distri_rec_group = real(multiplicities);            % [nGroupPerLen x nirep]
        % distri_rec_group(abs(distri_rec_group)<1e-12 * nops) = 0;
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
            S(abs(S) < 1e-12 * nops) = 0;
            else
                S = phaseSum_onfly(mask_group,coefs_group);
            end
            
            clear('coefs_group');

     % 4-3: Select an orthonormal basis of the first-row projector image.
     % Dense numerical irrep gauges require numerical rank, not zero patterns.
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
                if ngroup_nz == 0, continue; end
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
                    % Numerical irrep bases are dense. Select an orthonormal
                    % basis of the P_11 image, independently in each orbit.
                    value_irep = zeros(icont_irep*ngroup_nz,cur_len);
                    % cols_irep = int32(repmat(1:icont_irep*size(S_irep,4),1,cur_len));
                    cols_irep = int32(repelem(1:icont_irep*ngroup_nz,cur_len));
                    rows_irep = reshape(repmat(group_mat(idxnz_s,:),1,icont_irep).',[],1)';

                    % to select unique vector from a rotation invariant
                    % group of number cur_len, we can not aviod 'for loop'
               
                    % one 'for loop'
                    % we can not do 'unique' for all group only once.
                    for inggroup = 1:ngroup_nz
                        [Q,R,~] = qr(S_irep(:,:,inggroup).',0);
                        numerical_rank = sum(abs(diag(R)) > 1e-9 * max(1,norm(R,2)));
                        assert(numerical_rank == icont_irep, ...
                            'SPWs:Onfly:ProjectorRank','P_11 rank disagrees with character multiplicity.');
                        value_irep(icont_irep*(inggroup-1)+(1:icont_irep),:) = Q(:,1:icont_irep).';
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
                       clear('S_irep');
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
                               S_irep_proj(abs(S_irep_proj) < 1e-12 * nops) = 0;
                           else
                               S_irep_proj = phaseSum_onfly(mask_group(:,:,:,idxnz_s),coefs_group);
                           end

      % 5-1-3: compute < \sum_i value_i (P_j1 G_i,ngroup_nz)>
                           % reshape the vector to matrix(cur_len*ngroup,cur_len)
                           S_irep_proj_mat = reshape(permute(S_irep_proj, [1 3 2]), [], size(S_irep_proj, 2));
                           % (icount_irep*ngroup,cur_len*ngroup) * (cur_len*ngroup,cur_len)  
                           value_proj = sparse_mat_proj*S_irep_proj_mat;
                           % value_proj(icount_irep*ngroup,cur_len) each
                           % row is a vector.
                           value_proj = reshape(value_proj.',1,[]);
                           value_proj(abs(value_proj)<1e-12 * nops) = 0;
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
    report_generation(Sparse_mat_cell,info,irrep_seconds,toc(basis_start),total_start);
end

function report_generation(basis,info,irrep_seconds,basis_seconds,total_start)
% Report the checks for scalar on-the-fly bases.
check_start = tic;
dims = double(info.dimensions(:));
counts = cellfun(@(M)size(M,2),basis(:,1));
fprintf('SPWs dimension report:\n');
for a = 1:numel(dims)
    fprintf('    Irrep = %2d, dim = %d, number of SPWs = %5d\n',a,dims(a),counts(a));
end
first_basis = find(~cellfun(@isempty,basis),1);
assert(~isempty(first_basis),'SPWs:Onfly:Dimension','No SPW basis vectors were generated.');
pw_rows = size(basis{first_basis},1);
spw_columns = sum(counts.*dims);
assert(spw_columns==pw_rows,'SPWs:Onfly:Dimension', ...
    'SPW dimension %d does not match the %d plane-wave rows.',spw_columns,pw_rows);
fprintf('Pass dimension check! The Projected SPWs and PWs have the same dimension (%d).\n',pw_rows);

M = [basis{:}];
assert(all(isfinite(nonzeros(M))),'SPWs:Onfly:Orthonormality', ...
    'The SPW basis contains nonfinite coefficients.');
gram_error = norm(M'*M-speye(pw_rows),'fro');
assert(gram_error<1e-8,'SPWs:Onfly:Orthonormality', ...
    'The SPW basis is not orthonormal: Gram error %.3e.',gram_error);
fprintf('Pass orthonormality check! ||M''M-I||_F = %.3e.\n',gram_error);
fprintf('End of generating <Symmetrized Plane Waves>.\n');
fprintf('    Irrep generation time: %.3f s\n',irrep_seconds);
fprintf('    SPW basis time: %.3f s\n',basis_seconds);
fprintf('    Accuracy check time: %.3f s\n',toc(check_start));
fprintf('    SPWs total time: %.3f s\n',toc(total_start));
end
function indices = genGidx_onfly(cry,Xtc,ik)
% With row reciprocal labels, active W^(-T) acts as q_new = q / W.
Rec = 2*pi*inv(cry.supercell).';
k = cry.kpts(ik,:)/Rec;
grid = Ggrid(ik,cry);
G = round([grid.gkx,grid.gky,grid.gkz]/Rec);
indices = cell(size(Xtc,1),1);
for i = 1:numel(indices)
    labels = (G+k)/Xtc{i}(1:3,1:3)-k;
    assert(max(abs(labels(:)-round(labels(:)))) < 1e-7, ...
        'SPWs:Onfly:NotLittle','Operation does not preserve the supplied k point.');
    [found,idx] = ismember(round(labels),G,'rows');
    assert(all(found),'SPWs:Onfly:GridNotClosed', ...
        'PW cutoff/FFT grid is not closed under little-group operation %d.',i);
    indices{i} = int32(idx);
end
end

function gtphase = genGTphase_onfly(cry,gidxt,tau,ik)
% Exact input Seitz translations: never reduce t or omit a small nonzero k.
Rec = 2*pi*inv(cry.supercell).';
grid = Ggrid(ik,cry);
q = round([grid.gkx,grid.gky,grid.gkz]/Rec) + cry.kpts(ik,:)/Rec;
gtphase = zeros(size(gidxt));
for i = 1:size(gidxt,2)
    gtphase(:,i) = q(gidxt(:,i),:)*tau(i,:).';
end
end

function fgidxt = filter_gidx(gidxt)
ng = size(gidxt,1);
sgidxt = sort(gidxt,2);
fgidxt = gidxt(sgidxt(:,1) == int32((1:ng).'),:);
end

function groups = computeIndex(gidxt)
groups = cell(size(gidxt,1),1);
for i = 1:numel(groups), groups{i} = unique(gidxt(i,:)); end
end

function S = phaseSum_onfly(mask_group,coefs_group)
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
    phase_value(abs(phase_value)<1e-12 * nops) = 0;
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
    phase_value(abs(phase_value)<1e-12 * nops) = 0;
    phase_value = reshape(phase_value,cur_len*ngroup,[]);
    S = reshape(phase_value.',cur_len,cur_len,[]);
    S = permute(S,[2,1,3]);
end

end
