function [Rcart,Qspin,Uspin] = spinSymmetryData(cry,rotations_frac)
%SPINSYMMETRYDATA Generate spatial, axial-vector, and spinor rotations.
%   [RCART,QSPIN,USPIN] = SPINSYMMETRYDATA(CRY,ROTATIONS_FRAC) converts
%   fractional-coordinate rotations to Cartesian coordinates. QSPIN is
%   det(R)*R, the action on an axial vector. USPIN is one canonical SU(2)
%   lift of QSPIN; -USPIN is the corresponding barred double-group element.

if ~isa(cry,'Crystal')
    error('Input cry should be a Crystal object.');
end
if ~iscell(rotations_frac)
    rotations_frac = {rotations_frac};
end

nops = numel(rotations_frac);
Rcart = zeros(3,3,nops);
Qspin = zeros(3,3,nops);
Uspin = complex(zeros(2,2,nops));
C = cry.supercell;
% CIF files and manually transcribed cells commonly round lattice lengths
% and angles independently. Accept a small metric inconsistency, but then
% replace the accepted matrix by its nearest exactly orthogonal matrix so
% the error is not propagated to axial-vector and SU(2) operations.
orthogonality_tolerance = 1e-6;

for i = 1:nops
    Rfrac = rotations_frac{i};
    detR = round(det(Rfrac));
    if abs(detR) ~= 1
        error('Symmetry rotation %d has determinant different from +/-1.',i);
    end

    % KSSOLV stores lattice vectors as rows and fractional positions as
    % row vectors, while Rfrac acts on fractional-coordinate columns.
    Rcart_raw = C.'*Rfrac/C.';
    Qspin_raw = detR*Rcart_raw;

    orthogonality_error = norm(Qspin_raw.'*Qspin_raw-eye(3),'fro');
    determinant_error = abs(det(Qspin_raw)-1);
    if orthogonality_error > orthogonality_tolerance || ...
            determinant_error > orthogonality_tolerance
        error('KSSOLV:Symmetry:NonOrthogonalRotation', ...
            ['Symmetry rotation %d is not Cartesian orthogonal ', ...
             '(orthogonality error %.3e, determinant error %.3e, ', ...
             'tolerance %.3e).'], ...
            i,orthogonality_error,determinant_error, ...
            orthogonality_tolerance);
    end

    [left,~,right] = svd(Qspin_raw);
    Qproper = left*right.';
    if det(Qproper) < 0
        % Qspin_raw should be proper by construction. This branch only
        % guards against an anomalous SVD caused by an invalid input.
        left(:,end) = -left(:,end);
        Qproper = left*right.';
    end
    Qspin(:,:,i) = Qproper;
    Rcart(:,:,i) = detR*Qproper;
    Uspin(:,:,i) = properRotationToSpinor(Qspin(:,:,i));
end
end

function U = properRotationToSpinor(Q)
% U = cos(theta/2)I - i sin(theta/2) n.sigma.

q = rotationQuaternion(Q);
w = q(1);
x = q(2);
y = q(3);
z = q(4);
U = [w-1i*z, -y-1i*x; ...
     y-1i*x,  w+1i*z];
end

function q = rotationQuaternion(Q)
% Robust unit quaternion [w,x,y,z] for a proper Cartesian rotation.

tr = trace(Q);
if tr > 0
    s = 2*sqrt(max(0,tr+1));
    q = [0.25*s, (Q(3,2)-Q(2,3))/s, ...
         (Q(1,3)-Q(3,1))/s, (Q(2,1)-Q(1,2))/s];
elseif Q(1,1) >= Q(2,2) && Q(1,1) >= Q(3,3)
    s = 2*sqrt(max(0,1+Q(1,1)-Q(2,2)-Q(3,3)));
    q = [(Q(3,2)-Q(2,3))/s, 0.25*s, ...
         (Q(1,2)+Q(2,1))/s, (Q(1,3)+Q(3,1))/s];
elseif Q(2,2) >= Q(3,3)
    s = 2*sqrt(max(0,1+Q(2,2)-Q(1,1)-Q(3,3)));
    q = [(Q(1,3)-Q(3,1))/s, (Q(1,2)+Q(2,1))/s, ...
         0.25*s, (Q(2,3)+Q(3,2))/s];
else
    s = 2*sqrt(max(0,1+Q(3,3)-Q(1,1)-Q(2,2)));
    q = [(Q(2,1)-Q(1,2))/s, (Q(1,3)+Q(3,1))/s, ...
         (Q(2,3)+Q(3,2))/s, 0.25*s];
end

q = q/norm(q);
tol = 1e-12;
if q(1) < -tol
    q = -q;
elseif abs(q(1)) <= tol
    first_nonzero = find(abs(q(2:4)) > tol,1);
    if ~isempty(first_nonzero) && q(first_nonzero+1) < 0
        q = -q;
    end
end
end
