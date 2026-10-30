function [summary,rows] = spw_b_cluster_profile_report(info,csv_path)
% Allocation detail timers below are nested within projection_seconds.
[summary,rows]=spw_b_profile_report(info);names={'partner_projection_seconds', ...
    'cluster_orthogonalization_seconds','retained_qr_seconds'};
records=info.profile_b.records;
for name=names
    fn=name{1};rows.(fn)=zeros(height(rows),1);
    for j=1:height(rows)
        d=records{rows.iteration(j),rows.kpoint(j)}.diagnostics;
        if isstruct(d)&&isfield(d,fn),rows.(fn)(j)=d.(fn);end
    end
    summary.(fn)=sum(rows.(fn));
end
% Local spectra are descriptive; the baseline full-space confidence gate is absent.
metrics={'cluster_count','max_cluster_size','cluster_retained_min_weight', ...
    'cluster_discarded_max_weight','cluster_discarded_weight','cluster_projected_weight','qr_removed_count', ...
    'cluster_discarded_max_weight_upper_bound','projection_weight_tolerance','singleton_evaluations', ...
    'cluster_forced_cuts','cluster_factor_and_repair_seconds','cluster_repair_seconds','cluster_repair_checks','cluster_repair_merges','cluster_repair_blocked_by_cap','stable_steps', ...
    'screened_cluster_count','construction_eigensolves','diagnostic_eigensolves','projection_diagnostic_seconds'};
for name=metrics,rows.(name{1})=NaN(height(rows),1);end
rows.projection_method=strings(height(rows),1);rows.cluster_weights_json=strings(height(rows),1);
rows.cluster_energy_bounds_json=strings(height(rows),1);
rows.cluster_bounds_by_irrep_json=strings(height(rows),1);
rows.cluster_count_by_irrep_json=strings(height(rows),1);
rows.projection_diagnostics=false(height(rows),1);rows.cluster_discarded_max_weight_exact=false(height(rows),1);
for j=1:height(rows)
    d=records{rows.iteration(j),rows.kpoint(j)}.diagnostics;
    if ~isstruct(d),continue;end
    for name=metrics
        fn=name{1};if isfield(d,fn),rows.(fn)(j)=d.(fn);end
    end
    if isfield(d,'projection_method'),rows.projection_method(j)=string(d.projection_method);end
    if isfield(d,'cluster_weights')&&~isempty(d.cluster_weights)
        payload=struct('shape',size(d.cluster_weights),'order','column_major');
        payload.values=d.cluster_weights(:);rows.cluster_weights_json(j)=string(jsonencode(payload));
    end
    for name={'projection_diagnostics','cluster_discarded_max_weight_exact'}
        fn=name{1};if isfield(d,fn),rows.(fn)(j)=d.(fn);end
    end
    rows.cluster_bounds_by_irrep_json(j)=string(jsonencode(d.cluster_bounds_by_irrep));
    rows.cluster_count_by_irrep_json(j)=string(jsonencode(d.cluster_count_by_irrep));
    if isfield(d,'cluster_energy_bounds'),rows.cluster_energy_bounds_json(j)=string(jsonencode(d.cluster_energy_bounds_by_irrep));end
end
rows.independent_count=rows.rank_checked;rows.spectral_rank_confidence_checked=false(height(rows),1);
summary.implementation='lean';
if nargin>1&&~isempty(csv_path)
    writetable(rows,csv_path);
    if any(rows.projection_diagnostics)
        [folder,stem]=fileparts(csv_path);
        if startsWith(stem,'b_steps')
            weight_stem=replace(stem,'b_steps','b_projection_weights');
            scan_stem=replace(stem,'b_steps','b_projection_thresholds');
        else,weight_stem=[stem '_projection_weights'];scan_stem=[stem '_projection_thresholds'];end
        spw_b_cluster_projection_report(info,fullfile(folder,[char(weight_stem) '.csv']), ...
            fullfile(folder,[char(scan_stem) '.csv']));
    end
end
end
