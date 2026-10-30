function Hmat = genHmatk(cry,H,varargin)
% Hamiltonian matrix form for BlochHam class
%    Hmat = genHmat(cry,H) returns the matrix form of Hamiltonian of each k
%    on plane-wave basis set. Size of cell(nk,1), cell{i} ~ ng*ng

%  Copyright (c) 2025 Sheng Chen and Liangyu Wang,
%                     University of Science and Technology of China
%  This file is distributed under the terms of the MIT License.

    

    if isempty(varargin)
        nk = cry.nkpts;
        Hmat = cell(nk,1);
    % kin and vnl for each k
        for ik = 1:nk
            vtot = genVtotk(cry,H,ik);
            % kinetic
            gkink = H.gkincell{ik,1};
            % vnl
            vnalmatk = H.vnlmatcell{ik,1};
            vnalsignk = H.vnlsigncell{ik,1};
            vnlk = vnalmatk*diag(vnalsignk)*(vnalmatk');
    
            Hmat{ik} = diag(gkink) + vnlk + vtot ;
        end
    else
        idxk = varargin{1};
        vtot = genVtotk(cry,H,idxk);
        gkink = H.gkincell{idxk,1};
        % vnl
        vnalmatk = H.vnlmatcell{idxk,1};
        vnalsignk = H.vnlsigncell{idxk,1};
        vnlk = vnalmatk*diag(vnalsignk)*(vnalmatk');
        
        Hmat = diag(gkink) + vnlk + vtot ;
    end
end

function glabel0 = gindex_array(glabel,cry)
%    glabel0 = gindex_array(glabel,cry) returns an array of the
%    coordinates(x,y,z) of plane waves (in reciprocal basis) in fft/ifft.
%    e.g. while ni = 3; Transform [0 0 0;-1 0 1] to [1 1 1; 3 1 2]
    n1 = cry.n1;
    n2 = cry.n2;
    n3 = cry.n3;
    nn = [n1,n2,n3];
    glabel0 = zeros(size(glabel));
    for i = 1:size(glabel,1)
        for j = 1:size(glabel,2)
            glabel0(i,j) = gindex(glabel(i,j),nn(j));
        end
    end
end

function glabel = gindex(nk,n)
%    glabel = gindex(nk,n) returns the coordinates in of a plane wave 
%    (in reciprocal basis) in fft/ifft. 
%    e.g. while n1 = 3, Transform [-1] [0] [1] to [3] [1] [2]
    if nk>=0
        glabel = nk + 1;
    else
        glabel = nk + 1 + n;
    end
end

function vtot = genVtotk(cry,H,ik)

    grid = Ggrid(ik,cry);
    glocation = grid.kkxyz(grid.idxnz,:);
    Rec = 2*pi*inv(cry.supercell)';  
    %-----------------------mat vtot----------------------%
    % vtot
    %%gpair
    ng = cry.n1*cry.n2*cry.n3;
    %coordinates under Rec basis vector:(m,n,l)
    glabel = round(glocation/Rec);
    
    %%vtot-fft
    vtotg = fft3(H.vtot)/ng;
    vtot = zeros(grid.ng);
    for i = 1:grid.ng-1
            matlabel = repmat(glabel(i,:),grid.ng-i,1) - glabel(i+1:end,:);
            vtot_idx = gindex_array(matlabel,cry);
            count = 1;
            for j = i+1:grid.ng
            vtot(i,j) = vtotg(vtot_idx(count,1),vtot_idx(count,2),vtot_idx(count,3));
            vtot(j,i) = conj(vtot(i,j));
            count = count + 1;
            end
    end
    vtot = vtot + vtotg(1,1,1)*eye(grid.ng);

end