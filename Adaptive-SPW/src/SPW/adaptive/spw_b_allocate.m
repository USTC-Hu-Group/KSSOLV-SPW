function d = spw_b_allocate(spectra,dim,target,norm_squared,cfg)
% Optimal prefix ranks at fixed physical count, with independent confidence gates.
dim=dim(:).'; na=numel(dim); raw=zeros(1,na); weights=cell(na,1);
for a=1:na
    s=spectra{a}(:); raw(a)=sum(s>cfg.rank_tolerance); weights{a}=s.^2/dim(a);
end
d=struct('singular_values',{spectra},'weights',{weights},'raw_counts',raw, ...
    'raw_physical_count',raw*dim(:),'counts',raw,'allocation_feasible',true, ...
    'rank_policy',cfg.rank_policy,'rank_confident',true,'retained_min_weight',NaN, ...
    'discarded_max_weight',0,'rank_gap',Inf,'discarded_weight',0);
if strcmp(cfg.rank_policy,'adaptive')
    % If the unconstrained positive-profit choice already costs target, it is
    % globally optimal: profit=sum(sigma^2)-0.5*sum(dim*m), a fixed shift.
    counts=cellfun(@(w)sum(w>0.5),weights).';
    if counts*dim(:)~=target
        cost=inf(1,target+1); cost(1)=0; selected=-ones(na,target+1);
        for a=1:na
            next=inf(1,target+1); s=spectra{a}(:);
            tails=sum(s.^2)-[0;cumsum(s.^2)];
            for m=0:min(numel(s),floor(target/dim(a)))
                shift=m*dim(a); from=1:target+1-shift; to=from+shift;
                candidate=cost(from)+max(0,tails(m+1)); improve=candidate<next(to);
                ids=to(improve); next(ids)=candidate(improve); selected(a,ids)=m;
            end
            cost=next;
        end
        if ~isfinite(cost(end))
            d.allocation_feasible=false; counts=raw;
        else
            remaining=target;
            for a=na:-1:1
                counts(a)=selected(a,remaining+1); remaining=remaining-counts(a)*dim(a);
            end
        end
    end
    d.counts=counts;
end
kept=[]; dropped=[];
for a=1:na
    s=spectra{a}(:); w=weights{a}; m=d.counts(a);
    d.discarded_weight=d.discarded_weight+sum(s(m+1:end).^2);
    if m>0,kept(end+1)=w(m);end %#ok<AGROW>
    if m<numel(w),dropped(end+1)=w(m+1);end %#ok<AGROW>
end
if ~isempty(kept),d.retained_min_weight=min(kept);end
if ~isempty(dropped),d.discarded_max_weight=max(dropped);end
if ~isempty(kept),d.rank_gap=d.retained_min_weight/max(d.discarded_max_weight,eps);end
if strcmp(cfg.rank_policy,'adaptive')
    d.rank_confident=d.allocation_feasible && ~isempty(kept) && ...
        d.retained_min_weight>=cfg.retained_weight_min && ...
        d.discarded_max_weight<=cfg.discarded_weight_max && d.rank_gap>=cfg.rank_gap_ratio;
end
d.physical_count=d.counts*dim(:); d.representative_count=sum(d.counts);
d.subspace_error=sqrt(d.discarded_weight/max(norm_squared,eps));
end
