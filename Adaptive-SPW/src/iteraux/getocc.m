function [occ,efermi] = getocc(ev,nocc,Tbeta,smear,weights)
% GETOCC calculates occupation ratio for each eigenvalues.
%    [occ,efermi] = GETOCC(ev,nocc,Tbeta,smear) returns the occupation ration for
%    each eigenvalues and the fermi parameter efermi such that the sum of
%    smearing function with efermi and ev equals nocc.
%   
%    See also fermidirac.

%  Copyright (c) 2016-2017 Yingzhou Li and Chao Yang,
%                          Stanford University and Lawrence Berkeley
%                          National Laboratory
%  This file is distributed under the terms of the MIT License.

if nargin >= 5
    [occ,efermi] = weighted_occ(ev,nocc,Tbeta,smear,weights);
    return;
end
tol = 1e-15;
maxiter = 200;

if Tbeta < eps
    [ev,idx] = sort(ev);
    occ = zeros(size(ev));
    occ(1:nocc) = 1;
    occ(idx) = occ;
    efermi = ev(nocc);
    return;
end

lev = min(ev);
uev = max(ev);
efermi = (lev+uev)/2;

for iter = 1:maxiter
    occ = wgauss(ev,efermi,Tbeta,smear);
    occsum = sum(occ);
    if abs(occsum - nocc) < tol*nocc
        return;
    elseif occsum < nocc
        lev = efermi;
    else
        uev = efermi;
    end
    efermi = (lev+uev)/2;
end

end

function [occ,ef] = weighted_occ(ev,target,beta,smear,w)
% One capacity per state; target and weights are in physical electrons.
ev = ev(:); w = w(:);
assert(numel(w)==numel(ev) && all(w>0) && all(isfinite(ev)), ...
    'SPWs:Occupation','Invalid weighted spectrum.');
assert(target>=0 && target<=sum(w)+1e-10, ...
    'SPWs:Occupation','Insufficient bands for the electron count.');
occ = zeros(size(ev));
if beta < eps
    [e,idx] = sort(ev); remaining = target; j = 1; ef = e(1);
    while j<=numel(e) && remaining>1e-12
        last = j;
        while last<numel(e) && abs(e(last+1)-e(j))<1e-7
            last = last+1;
        end
        ids = idx(j:last); capacity = sum(w(ids));
        occ(ids) = min(1,remaining/capacity);
        remaining = remaining-sum(w(ids).*occ(ids));
        ef = e(last); j = last+1;
    end
else
    lo = min(ev)-max(1,100*beta); hi = max(ev)+max(1,100*beta);
    for j=1:250
        ef=(lo+hi)/2; occ=wgauss(ev,ef,beta,smear);
        count=sum(w.*occ);
        if abs(count-target)<1e-12*max(1,target), break; end
        if count<target,lo=ef;else,hi=ef;end
    end
end
assert(abs(sum(w.*occ)-target)<1e-9*max(1,target), ...
    'SPWs:Occupation','Weighted Fermi solve failed to conserve electrons.');
end
