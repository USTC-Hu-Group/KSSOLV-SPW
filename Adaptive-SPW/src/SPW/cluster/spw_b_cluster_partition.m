function [bounds,forced]=spw_b_cluster_partition(e,cfg)
% Adjacent-gap connected runs. Cap long runs at their largest available gap.
e=e(:);nb=numel(e);bounds=zeros(nb,2);n=0;forced=0;first=1;
assert(all(diff(e)>=0),'SPW:BCluster:Order','Energies must be sorted.');
while first<=nb
    last=first;
    while last<nb&&e(last+1)-e(last)<=cfg.adjacent_gap_tolerance,last=last+1;end
    cursor=first;
    while last-cursor+1>cfg.max_cluster_size
        candidates=cursor:cursor+cfg.max_cluster_size-1;
        gaps=e(candidates+1)-e(candidates);
        % Prefer the last boundary on an exact tie, avoiding singleton chains.
        largest=max(gaps);cut=candidates(find(gaps==largest,1,'last'));
        n=n+1;bounds(n,:)=[cursor cut];cursor=cut+1;forced=forced+1;
    end
    n=n+1;bounds(n,:)=[cursor last];first=last+1;
end
bounds=bounds(1:n,:);
end
