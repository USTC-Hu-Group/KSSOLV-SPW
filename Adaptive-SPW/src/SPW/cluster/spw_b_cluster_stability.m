function [counts,stable]=spw_b_cluster_stability(previous,stable,current,eligible)
% Only consecutive eligible PW solves qualify, compared by the WHOLE vector.
if ~eligible,counts=[];stable=0;return;end
if isequal(previous,current),stable=stable+1;else,stable=1;end
counts=current;
end
