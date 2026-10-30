function [Y,energies,d] = spw_b_project_cluster(B,H,X,e,cfg)
% Independent adjacent-gap experiment; small per-irrep repairs, unchanged global QR.
% Extra summaries use coefficients and local spectra already computed below.
% Detailed diagnostics are optional and NEVER alter construction/acceptance.
started=tic;na=numel(B.dim);nb=size(X.psi,2);
assert(numel(e)==nb&&all(isfinite(e)),'SPW:BLean:Eigenvalues','Invalid PW eigenvalues.');
[e,order]=sort(e(:));needs_order=~isequal(order,(1:nb)');
[initial_bounds,forced_cuts]=spw_b_cluster_partition(e,cfg);
nc=size(initial_bounds,1);bounds=initial_bounds;
local_bounds=cell(na,1);local_energy_bounds=cell(na,1);repair_stats=cell(na,1);
cluster_counts=zeros(1,na);actual_max_size=0;singleton_evaluations=na*sum(initial_bounds(:,1)==initial_bounds(:,2));
coeff=cell(na,1);energies=cell(na,1);detail=logical(cfg.projection_diagnostics);
if detail
    weights=cell(na,nc);totals=NaN(na,nc);floors=NaN(na,nc);screened=false(na,nc);
else
    weights=cell(0,0);totals=[];floors=[];screened=[];
end
counts=zeros(1,na);raw_counts=counts;tp=0;tm=0;tq=0;td=0;
trace_weights=zeros(1,na);ambiguous_counts=zeros(1,na);
top_trace=zeros(1,na);top_max_weight=NaN(1,na);top_local_counts=zeros(1,na);
retained_min=Inf;discarded_max=0;discarded_bound=0;discarded_exact=true;
discarded_weight=0;projected_weight=0;n_screened=0;n_eig=0;n_diag_eig=0;
for a=1:na
    timer=tic;z=B.gmat{a,1}'*X.psi;if needs_order,z=z(:,order);end
    tp=tp+toc(timer);timer=tic;
    [bounds,spectra,repair_stats{a}]=spw_b_cluster_refine(z,e,initial_bounds,cfg);
    nc=size(bounds,1);sizes=bounds(:,2)-bounds(:,1)+1;
    local_bounds{a}=bounds;local_energy_bounds{a}=[e(bounds(:,1)) e(bounds(:,2))];
    cluster_counts(a)=nc;
    if ~isempty(sizes),actual_max_size=max(actual_max_size,max(sizes));end
    n_eig=n_eig+repair_stats{a}.eigensolves;
    seeds=cell(1,nc);seed_energies=cell(nc,1);
    for c=1:nc
        cols=bounds(c,1):bounds(c,2);zc=z(:,cols);k=numel(cols);
        % O(m*k) whole-cluster screen; no individual-column amplitude filter.
        local=spectra{c};total=local.total;projected_weight=projected_weight+total;
        trace_weights(a)=trace_weights(a)+total;
        floor_weight=local.floor;cutoff=max(cfg.projection_weight_tolerance,floor_weight);
        skip=local.skip;lambda=local.lambda;v=local.v;
        if skip
            n_screened=n_screened+1;
            if detail
                dt=tic;gram=full(zc'*zc);gram=(gram+gram')/2;
                lambda=sort(max(real(eig(gram)),0),'descend');
                n_diag_eig=n_diag_eig+1;td=td+toc(dt);
            end
        end
        if skip
            % trace <= cutoff proves no retained local direction. Diagnostic
            % roundoff cannot override this same construction decision.
            keep=false(numel(lambda),1);discarded_weight=discarded_weight+total;
            if detail||total==0
                if ~isempty(lambda),discarded_max=max(discarded_max,max(lambda));end
            else,discarded_exact=false;
            end
            discarded_bound=max(discarded_bound,total);
        else
            keep=lambda>cutoff;kept=lambda(keep);dropped=lambda(~keep);
            if ~isempty(kept),retained_min=min(retained_min,min(kept));end
            if ~isempty(dropped)
                discarded_max=max(discarded_max,max(dropped));
                discarded_bound=max(discarded_bound,max(dropped));
            end
            discarded_weight=discarded_weight+sum(dropped);
        end
        % Diagnostic interval (0.1,0.9) does not participate in selection.
        ambiguous_counts(a)=ambiguous_counts(a)+sum(lambda>.1 & lambda<.9);
        if skip&&isempty(lambda)&&total>.1,ambiguous_counts(a)=NaN;end
        if c==nc
            top_trace(a)=total;top_local_counts(a)=sum(keep);
            if ~isempty(lambda),top_max_weight(a)=max(lambda);end
        end
        if detail
            dt=tic;weights{a,c}=lambda(:).';totals(a,c)=total;floors(a,c)=floor_weight;
            screened(a,c)=skip;td=td+toc(dt);
        end
        if ~any(keep)
            seeds{c}=zeros(size(z,1),0,'like',z);seed_energies{c}=zeros(0,1);
        elseif k==1
            seeds{c}=zc/sqrt(total);seed_energies{c}=e(cols);
        else
            vk=v(:,keep);kept=lambda(keep);
            seeds{c}=(zc*vk)./sqrt(kept(:).');
            % Labels only; the next ordinary SPW solve computes Ritz energies.
            seed_energies{c}=sum(abs(vk).^2.*e(cols),1).';
        end
    end
    if nc==0,seed=zeros(size(z,1),0,'like',z);seed_e=zeros(0,1);
    else,seed=horzcat(seeds{:});seed_e=vertcat(seed_energies{:});end
    tm=tm+toc(timer);raw_counts(a)=size(seed,2);timer=tic;
    if isempty(seed),coeff{a}=seed;energies{a}=seed_e;
    else
        % Retain cross-cluster overlap/dependence repair, with unchanged cutoff.
        [q,r,p]=qr(seed,'econ','vector');pivots=abs(diag(r));
        stop=find(pivots<=cfg.independence_tolerance,1);
        m=numel(pivots);if ~isempty(stop),m=stop-1;end
        coeff{a}=q(:,1:m);energies{a}=seed_e(p(1:m));
    end
    tq=tq+toc(timer);counts(a)=size(coeff{a},2);
end
if isinf(retained_min),retained_min=NaN;end
if ~discarded_exact,discarded_max=NaN;end
max_cluster_size=actual_max_size;
Y=SpwWavefunSet(coeff,X.n1,X.n2,X.n3,X.idxnz);Y=genGpaInfo(Y,B);Y.ik=H.ik;Y.wks=X.wks;
physical=counts*B.dim(:);
d=struct('counts',counts,'raw_counts',raw_counts,'irrep_dimensions',B.dim(:).', ...
    'physical_count',physical,'raw_physical_count',raw_counts*B.dim(:), ...
    'representative_count',sum(counts),'allocation_feasible',physical==nb, ...
    'rank_confident',false,'rank_confidence_checked',false,'rank_policy','energy_clusters', ...
    'independent_count',true,'worst_check_performed',false,'full_checks_performed',false, ...
    'subspace_error',NaN,'worst_subspace_error',NaN,'orthogonality',NaN,'full_residual',NaN, ...
    'pw_residual',NaN,'candidate_seconds',0, ...
    'partner_projection_seconds',tp,'cluster_orthogonalization_seconds',tm,'retained_qr_seconds',tq, ...
    'projection_method','adjacent_gap_local_repair','cluster_count',size(initial_bounds,1),'max_cluster_size',max_cluster_size, ...
    'cluster_retained_min_weight',retained_min,'cluster_discarded_max_weight',discarded_max, ...
    'cluster_discarded_max_weight_exact',discarded_exact, ...
    'cluster_discarded_max_weight_upper_bound',discarded_bound, ...
    'cluster_discarded_weight',discarded_weight,'cluster_projected_weight',projected_weight, ...
    'qr_removed_count',sum(raw_counts-counts),'projection_weight_tolerance',cfg.projection_weight_tolerance, ...
    'projection_norm_tolerance',cfg.projection_norm_tolerance,'projection_diagnostics',detail, ...
    'singleton_evaluations',singleton_evaluations,'screened_cluster_count',n_screened, ...
    'construction_eigensolves',n_eig,'diagnostic_eigensolves',n_diag_eig,'projection_diagnostic_seconds',td);
% Detailed arrays keep explicit {irrep,cluster} coordinates in MAT. CSV export
% later emits one row per weight with IDs; never flatten a 2D cell as JSON.
% Common bounds describe INITIAL energy clusters. Repaired clusters are per irrep.
d.cluster_bounds=initial_bounds;d.cluster_energy_bounds=[e(initial_bounds(:,1)) e(initial_bounds(:,2))];
d.cluster_bounds_by_irrep=local_bounds;d.cluster_energy_bounds_by_irrep=local_energy_bounds;
d.cluster_count_by_irrep=cluster_counts;d.cluster_repair=repair_stats;
d.cluster_forced_cuts=forced_cuts;d.cluster_gap_tolerance=cfg.adjacent_gap_tolerance;
d.cluster_size_limit=cfg.max_cluster_size;
d.cluster_factor_and_repair_seconds=sum(cellfun(@(r)r.seconds,repair_stats));
d.cluster_repair_seconds=sum(cellfun(@(r)r.repair_seconds,repair_stats));
d.cluster_repair_checks=sum(cellfun(@(r)r.checks,repair_stats));
d.cluster_repair_merges=sum(cellfun(@(r)r.merges,repair_stats));
d.cluster_repair_blocked_by_cap=sum(cellfun(@(r)r.blocked_by_cap,repair_stats));
d.cluster_weights=weights;d.cluster_total_weights=totals;d.cluster_numerical_floors=floors;
d.cluster_screened=screened;d.projection_weight_scan=cfg.projection_weight_scan;
d.monitor=struct('trace_weights',trace_weights,'ambiguous_interval',[.1 .9], ...
    'ambiguous_counts',ambiguous_counts,'top_cluster_trace',top_trace, ...
    'top_cluster_max_weight',top_max_weight,'top_cluster_local_counts',top_local_counts);
d.monitor.top_bounds_by_irrep=cellfun(@(b)b(end,:),local_bounds,'UniformOutput',false);
d.rank_seconds=toc(started);
end
