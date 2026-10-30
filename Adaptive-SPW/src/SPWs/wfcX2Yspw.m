function Y = wfcX2Yspw(spwprec,H,X)
% wfcX2Y transform Wavefun Class X to GpaWavefunSet Y or cell of array Y0.
% It returns GpaWavefunSet Y with Y{i} being its subset.
% Y{i} is the coordinate of GpaWavefun in subspace Gi, which is projected
% and orthogonalized from X. 
% Here H & X should be that of 1 k-point, not BH or BX.
%-------------------------------------------------------------------------%
% Mind: Because of band degeneracy, if the highest band is degenerate and
% its invariant subspace in not fully included, there will be some extra
% bands distributed equally on GPA subspaces. 
% So there will be several extra bands after projection than the input Wavefun X. 
% The treatment of projection and orthogonalization   
%-------------------------------------------------------------------------%
% see block_orthogonalize & analyze_array for details about orth-steps.

% Created by Liangyu Wang, 2025
% University of Science and Technology of China
if ~isa(spwprec,'Spwprec')
    error('Input should be Spwprec Class, use Spwprec(cry,idx,P).');
end

assert(isempty(spwprec.metadata) || ~strcmp(spwprec.metadata.sector,'double'), ...
    'SPWs:ScalarOnly','Spinor SPW projection is not included in this public package.');
smat = spwprec.gmat(:,1);
nirep = size(smat,1);
Y0 = cell(nirep,1);
tol1 = 1e-2;
%tol2 = 1e-5;
if isa(X,'Wavefun') && isa(H,'Ham')
    nbnd = size(X.psi,2);
    % ngpa = Gprec.gorder;
    xcontri = zeros(nbnd,nirep);
    %xcont = zeros(nbnd,ngpa);
    for i = 1:nirep
        if isempty(smat{i,1})
            continue;
        end
        %projmat = Gprec.gmat{i}*Gprec.gmat{i}';
        Y = smat{i,1}'*X.psi;
        %Y(abs(Y) < tol2) = 0;
        MMX = smat{i,1}*Y;
        %MMX(abs(MMX) < tol1) = 0;
        normvecc = vecnorm(MMX);
        %normvecc(normvecc < tol) = 0;
        idx = normvecc > tol1;
        Y0{i} = Y(:,idx)./normvecc(:,idx);
        ebnd = H.eband(idx);
        [~, ~, e_index] = analyze_array(ebnd);
        Y0{i} = block_orthogonalize(Y0{i},e_index);
    end
else
    fprintf('X should be Wavefun & H should be Ham')
end
    % transform Y0 cell to GpaWavefunSet class
     Y = SpwWavefunSet(Y0,X.n1,X.n2,X.n3,X.idxnz);
     Y.gmat = spwprec.gmat;
     Y.dim = spwprec.dim;

end

function orthogonalized_matrix = block_orthogonalize(input_matrix, e_index)
% block_orth: compute the orthogonalization of input column vectors
% block by block according to e_index, So that the property of eigenvectors 
% is preserved.
 
% Created by Liangyu Wang, 2025
% University of Science and Technology of China
    orthogonalized_matrix = [];

    
    for i = 1:length(e_index)
        % current_indices = e_index{i};
        if length(e_index{i}) < 2
        orthogonalized_block = input_matrix(:,e_index{i});
        else
        % current_block = input_matrix(:, e_index{i});

        orthogonalized_block = gram_schmidt(input_matrix(:, e_index{i}));
        % orthogonalized_block = qr(input_matrix(:, e_index{i}));
        end
        orthogonalized_matrix = [orthogonalized_matrix, orthogonalized_block];
    end
end

function independent_vectors = gram_schmidt(Y)
% use gram_schmidt method to extract linearly independent column vectors.
[n, m] = size(Y);
independent_vectors = zeros(n, m);  
count = 0;  

for i = 1:m
    v = Y(:, i);  

    for j = 1:count
        % Subtract the projection of the current vector onto the known linearly independent vectors
        v = v - independent_vectors(:, j) * (independent_vectors(:, j)' * v);
    end
    % If the vector is not zero, add it to the set of linearly independent vectors
    if norm(v) > 1e-3  % Use a small threshold to determine if it is a zero vector
        count = count + 1;  % Update the count of linearly independent vectors
        independent_vectors(:, count) = v / norm(v);  % Normalize and store
    end
end

% Trim to the effective linearly independent vectors
independent_vectors = independent_vectors(:, 1:count);
end


function independent_vectors = qr_y0(Y)
% use qr method to extract linearly independent column vectors.
    [Q, R] = qr(Y);  
    tol = 1e-5;    
    independent_indices = abs(diag(R)) > tol;   
    independent_vectors = Q(:, independent_indices);
end

function [unique_values, counts, indices] = analyze_array(arr)
% anaylze_array is used to give the band degeneracy of H{ik}.eband.
% A tolerance of 1e-5 is used here to determine the band degeneracy.
% the output has the format below:
%      energy of band   |   degeneracy   |  index of the bands in H.eband
%           0.2620               3                      [2,3,4]
%-------------------------------------------------------------------------%
% Mind: 
% the eigenvectors of projected wavefun Y will then be reduced to linear-
% independent basis set. The the division of the eigenvectors not only
% reduces the cost of orthogonalization, but most importantly, assures the
% orthogonalized basis set still be the eigenvector of H or P'HP in GPA.
% So after this step, qr or gram_schmidt method will give the same and
% correct result. Without this step, only gram_schmidt can assure the
% eigenvectors after orthogonalization!
%-------------------------------------------------------------------------%

% Created by Liangyu Wang, 2025
% University of Science and Technology of China

tol = 1e-5;  
n = length(arr);  

unique_values = [];  % Store unique values
counts = [];         % Store counts of duplicates
indices = {};        % Store index sets

if n == 0
    return;  % If the input is empty, return directly
end

current_value = arr(1);  % Current value being processed
count = 1;                % Count of the current value
index_list = [1];         % Index list of the current value

for i = 2:n
    % Check if the current value is the same as the previous one (considering tolerance)
    if abs(arr(i) - current_value) < tol
        count = count + 1;  % Increase count
        index_list(end + 1) = i;  % Record index
    else
        % Save the current value, its count, and indices
        unique_values = [unique_values; current_value];
        counts = [counts; count];
        indices{end + 1} = index_list;  % Save index list

        % Update current value
        current_value = arr(i);
        count = 1;  % Reset count
        index_list = i;  % Reset index list
    end
end

% Process the last value
unique_values = [unique_values; current_value];
counts = [counts; count];
indices{end + 1} = index_list;

end
