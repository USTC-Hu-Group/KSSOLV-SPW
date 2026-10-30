function Y = subsref(X,S)
% WAVEFUN/SUBSREF Subsref function for wave function class
%    Y = X(idx) returns the sub wave function.
%
%    See also Wavefun.

%  Copyright (c) 2016-2017 Yingzhou Li and Chao Yang,
%                          Stanford University and Lawrence Berkeley
%                          National Laboratory
%  This file is distributed under the terms of the MIT License.

if numel(S) > 1
    Y = builtin('subsref',X,S);
    return;
end

switch S(1).type
    case '()'
        rows = S(1).subs{1};
        cols = S(1).subs{2};
        Y = X;
        Y.gpsi = X.gpsi(rows,cols);
        if ~(ischar(rows) && strcmp(rows,':'))
            Y.gmat = X.gmat(:,rows);
        end
    otherwise
        Y = builtin('subsref',X,S);
end

end