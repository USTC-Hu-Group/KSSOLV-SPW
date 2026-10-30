function [weights,thresholds] = spw_b_lean_projection_report(info,weights_path,thresholds_path)
% Detailed exports AFTER the driver timer. Threshold scans are LOCAL ranks,
% not alternate final-QR allocations or predictions of other SCF trajectories.
records=info.profile_b.records;list=records(:);list=list(~cellfun(@isempty,list));
nw=0;ns=0;
for j=1:numel(list)
    d=list{j}.diagnostics;
    if ~isstruct(d)||~isfield(d,'projection_diagnostics')||~d.projection_diagnostics,continue;end
    nw=nw+sum(cellfun(@numel,d.cluster_weights),'all');
    ns=ns+(numel(d.counts)+1)*numel(d.projection_weight_scan);
end
wdata=zeros(nw,16);sdata=NaN(ns,12);iw=0;is=0;
for j=1:numel(list)
    rec=list{j};d=rec.diagnostics;
    if ~isstruct(d)||~isfield(d,'projection_diagnostics')||~d.projection_diagnostics,continue;end
    na=numel(d.counts);nc=size(d.cluster_bounds,1);
    sizes=d.cluster_bounds(:,2)-d.cluster_bounds(:,1)+1;
    for a=1:na
        for c=1:nc
            lambda=d.cluster_weights{a,c}(:);n=numel(lambda);ids=iw+(1:n);iw=iw+n;
            cutoff=max(d.projection_weight_tolerance,d.cluster_numerical_floors(a,c));
            kept=lambda>cutoff;
            if d.cluster_screened(a,c),kept(:)=false;end
            wdata(ids,:)=[repmat([rec.iteration rec.kpoint a d.irrep_dimensions(a) c sizes(c) ...
                d.cluster_energy_bounds(c,:) ],n,1), ...
                (1:n)',lambda,repmat([d.projection_weight_tolerance d.cluster_numerical_floors(a,c)],n,1), ...
                kept,repmat([d.cluster_screened(a,c) sizes(c)==1 d.cluster_total_weights(a,c)],n,1)];
        end
    end
    for cutoff=d.projection_weight_scan
        single=zeros(1,na);multi=single;
        for a=1:na
            for c=1:nc
                effective=max(cutoff,d.cluster_numerical_floors(a,c));
                if d.cluster_total_weights(a,c)<=effective,n=0;
                else,n=sum(d.cluster_weights{a,c}>effective);end
                if sizes(c)==1,single(a)=single(a)+n;else,multi(a)=multi(a)+n;end
            end
        end
        local=single+multi;active=cutoff==d.projection_weight_tolerance;
        for a=1:na
            final=NaN;if active,final=d.counts(a);end
            is=is+1;sdata(is,:)=[rec.iteration rec.kpoint a d.irrep_dimensions(a) cutoff ...
                local(a) local(a)*d.irrep_dimensions(a) single(a) multi(a) ...
                final final*d.irrep_dimensions(a) active];
        end
        final=NaN;if active,final=sum(d.counts);end
        phys=NaN;if active,phys=d.physical_count;end
        is=is+1;sdata(is,:)=[rec.iteration rec.kpoint 0 NaN cutoff sum(local) ...
            local*d.irrep_dimensions(:) sum(single) sum(multi) final phys active];
    end
end
weights=array2table(wdata,'VariableNames',{'iteration','kpoint','irrep','irrep_dimension', ...
    'cluster','cluster_size','energy_min_Ha','energy_max_Ha','spectral_index','weight', ...
    'active_weight_tolerance','numerical_floor','retained_locally','construction_screened','singleton','cluster_total_weight'});
for name={'retained_locally','construction_screened','singleton'},weights.(name{1})=logical(weights.(name{1}));end
thresholds=array2table(sdata,'VariableNames',{'iteration','kpoint','irrep','irrep_dimension', ...
    'weight_tolerance','local_representatives','local_physical_bands','singleton_representatives', ...
    'multiband_representatives','actual_final_qr_representatives','actual_final_qr_physical_bands','active_cutoff'});
thresholds.active_cutoff=logical(thresholds.active_cutoff);
if nargin>1&&~isempty(weights_path),writetable(weights,weights_path);end
if nargin>2&&~isempty(thresholds_path),writetable(thresholds,thresholds_path);end
end
