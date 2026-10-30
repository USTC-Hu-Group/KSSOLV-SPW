function X = wfcY2X(Y)
% Reconstruct PW wavefunctions from SPW coefficients.
% SPW cases preserved from the former gpa_reformat dispatcher.
% Original implementation by Liangyu Wang, USTC, 2025.
X = Wavefun();
switch class(Y)
    case 'SpwWavefun'
        X.psi = Y.gmat*Y.gpsi;
        X.n1 = Y.n1;
        X.n2 = Y.n2;
        X.n3 = Y.n3;
        X.idxnz = Y.idxnz;
        X.iscompact = Y.iscompact;
        X.trans = Y.trans;
        X.ispin = Y.ispin;
    case 'SpwWavefunSet'
        X = wfcY2X_spw(Y);
    otherwise
        error('SPW:Reconstruction:Type','Expected SpwWavefun or SpwWavefunSet.');
end
