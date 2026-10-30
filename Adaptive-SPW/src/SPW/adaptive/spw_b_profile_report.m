function [summary,rows] = spw_b_profile_report(info,csv_path)
% Outer wall timers are disjoint; allocation/candidate timers are nested.
records=info.profile_b.records;list=records(:);list=list(~cellfun(@isempty,list));
fields={'pw_seconds','spw_seconds','projection_seconds','switch_seconds', ...
    'reconstruction_seconds','validation_seconds','restart_seconds'};
summary=struct('strategy','B','basis_seconds',info.profile_b.basis_seconds, ...
    'total_wall_seconds',info.t_total_wall,'first_allocation_iteration',info.allocation_iteration, ...
    'first_spw_iteration',info.activation_iteration);
rows=table;
for j=1:numel(list)
    r=list{j};row=table(r.iteration,r.kpoint,string(r.mode),string(r.reason),r.accepted, ...
        r.allocation_ready,r.physical_bands,r.cgtol,'VariableNames', ...
        {'iteration','kpoint','mode','reason','accepted','allocation_ready','physical_bands','cgtol'});
    for f=1:numel(fields),row.(fields{f})=r.(fields{f});end
    row.refinements=r.refinements;row.allocation_seconds=r.allocation_seconds;row.candidate_seconds=r.candidate_seconds;
    row.failed_gates=string(strjoin(r.failed_gates,';'));d=r.diagnostics;
    row.counts="";row.raw_counts="";row.irrep_dimensions="";
    row.full_checks_performed=false;row.worst_check_performed=false;
    row.rank_checked=false;row.rank_confident=false;row.requested_tolerance_pass=false;
    row.proposed_physical_bands=NaN;row.raw_physical_bands=NaN;row.representative_bands=NaN;
    for name={'subspace_error','worst_subspace_error','retained_min_weight','discarded_max_weight', ...
            'rank_gap','discarded_weight','pw_residual','full_residual','orthogonality'}
        row.(name{1})=NaN;if isstruct(d)&&isfield(d,name{1}),row.(name{1})=d.(name{1});end
    end
    if isstruct(d)&&isfield(d,'counts')
        row.counts=string(mat2str(d.counts));row.raw_counts=string(mat2str(d.raw_counts));
        if isfield(d,'irrep_dimensions'),row.irrep_dimensions=string(mat2str(d.irrep_dimensions));end
        row.rank_checked=true;row.rank_confident=d.rank_confident;
        row.proposed_physical_bands=d.physical_count;row.raw_physical_bands=d.raw_physical_count;
        row.representative_bands=d.representative_count;row.worst_check_performed=d.worst_check_performed;
        if isfield(d,'requested_tolerance_pass'),row.requested_tolerance_pass=d.requested_tolerance_pass;end
    end
    if isstruct(d)&&isfield(d,'full_checks_performed'),row.full_checks_performed=d.full_checks_performed;end
    row.pw_notcnv=NaN;row.spw_notcnv=NaN;
    if isstruct(r.pw_solver_status),row.pw_notcnv=r.pw_solver_status.notcnv;end
    if isstruct(r.spw_solver_status),row.spw_notcnv=r.spw_solver_status.notcnv;end
    rows=[rows;row]; %#ok<AGROW>
end
rows=sortrows(rows,{'iteration','kpoint'});
for f=1:numel(fields),summary.(fields{f})=sum(rows.(fields{f}));end
summary.allocation_seconds=sum(rows.allocation_seconds);summary.candidate_seconds=sum(rows.candidate_seconds);
summary.candidate_checks=sum(rows.full_checks_performed & rows.mode=="PW");
parts=cellfun(@(f)summary.(f),fields);
summary.other_seconds=summary.total_wall_seconds-summary.basis_seconds-sum(parts);
assert(summary.other_seconds>=-1e-6,'SPW:B:Timing','Overlapping timing categories.');
disp(summary);if nargin>1&&~isempty(csv_path),writetable(rows,csv_path);end
end
