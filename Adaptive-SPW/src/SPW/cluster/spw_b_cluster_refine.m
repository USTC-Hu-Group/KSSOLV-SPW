function [bounds,spectra,stats]=spw_b_cluster_refine(z,e,initial,cfg)
% Per-irrep streaming repair. z is projected ONCE for all bands by the caller.
% Only bounded neighboring blocks enter Gram products; never form z'*z globally.
timer=tic;
if isempty(initial)
    bounds=initial;spectra=cell(0,1);
    stats=struct('seconds',toc(timer),'checks',0,'merges',0,'blocked_by_cap',0,'repair_seconds',0,'eigensolves',0);return;
end
current=initial(1,:);left=factor(z(:,current(1):current(2)),cfg);
[bounds,spectra,stats]=refine_cached(z,e,initial,2,current,left,cfg);
stats.eigensolves=stats.eigensolves+left.eigensolves;stats.seconds=toc(timer);
end

function [bounds,spectra,stats]=refine_cached(z,e,initial,c,current,left,cfg)
% Iterative pending-factor cache; no recursion or repeated neighboring factors.
capacity=size(initial,1)+1;bounds=zeros(capacity,2);spectra=cell(capacity,1);n=0;
stats=struct('checks',0,'merges',0,'blocked_by_cap',0,'repair_seconds',0,'eigensolves',0);
while c<=size(initial,1)
    next=initial(c,:);right=factor(z(:,next(1):next(2)),cfg);
    stats.eigensolves=stats.eigensolves+right.eigensolves;
    near=e(next(1))-e(current(2))<=cfg.repair_gap_tolerance;
    suspect=ambiguous(left,cfg)||ambiguous(right,cfg);
    fits=next(2)-current(1)+1<=cfg.max_cluster_size;merge=false;
    if cfg.repair_neighbors&&near&&suspect
        repair_timer=tic;
        if ~fits,stats.blocked_by_cap=stats.blocked_by_cap+1;
        else
            stats.checks=stats.checks+1;
            zl=z(:,current(1):current(2));zr=z(:,next(1):next(2));cross=full(zl'*zr);
            coupling=norm(cross,'fro')/sqrt(max(realmin,left.total*right.total));
            merge=coupling>cfg.repair_overlap_tolerance;
            if merge
                gl=left.gram;if isempty(gl),gl=full(zl'*zl);end
                gr=right.gram;if isempty(gr),gr=full(zr'*zr);end
                left=factor([],cfg,[gl cross;cross' gr],left.total+right.total);
                stats.eigensolves=stats.eigensolves+left.eigensolves;
                current(2)=next(2);stats.merges=stats.merges+1;
            end
        end
        stats.repair_seconds=stats.repair_seconds+toc(repair_timer);
    end
    if ~merge,n=n+1;bounds(n,:)=current;spectra{n}=left;current=next;left=right;end
    c=c+1;
end
n=n+1;bounds(n,:)=current;spectra{n}=left;bounds=bounds(1:n,:);spectra=spectra(1:n);
end

function yes=ambiguous(s,cfg)
w=cfg.repair_ambiguity_window;yes=any(s.lambda>w(1)&s.lambda<w(2));
end

function s=factor(z,cfg,gram,total)
if nargin<3
    k=size(z,2);total=full(sum(abs(z(:)).^2));gram=[];
else,k=size(gram,1);end
s=struct('total',total,'floor',16*eps(class(total))*k*max(1,total), ...
    'lambda',[],'v',[],'gram',gram,'eigensolves',0,'skip',false);
s.skip=k>1&&total<=max(cfg.projection_weight_tolerance,s.floor);
if k==1,s.lambda=total;s.v=1;s.gram=total;
elseif ~s.skip
    if isempty(gram),gram=full(z'*z);end
    gram=(gram+gram')/2;[v,lambda]=eig(gram,'vector');
    [lambda,p]=sort(max(real(lambda),0),'descend');
    s.lambda=lambda;s.v=v(:,p);s.gram=gram;s.eigensolves=1;
end
end
