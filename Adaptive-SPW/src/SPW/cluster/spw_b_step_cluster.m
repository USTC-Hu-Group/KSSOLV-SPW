function [x,e,s,pw,spw,H,r] = spw_b_step_cluster(mol,H,x,prec,B,s,pw,spw,cfg,t,ik,target,audit) %#ok<INUSD>
% Timed method: ordinary eigensolves, allocation, seed hand-off and reconstruction.
r=spw_b_profile_record(t,ik);r.cgtol=pw.cgtol;
if s.active(ik)
    r.mode='SPW';if isnan(s.first_spw(ik)),s.first_spw(ik)=t;end
    [s.Y{ik},e,blocks,spw,r.spw_kernel,r.spw_seconds,r.spw_solver_status]= ...
        spw_b_update_spw(mol,H{ik},s.Y{ik},s.prec{ik},spw);
    r.kernel=r.spw_kernel;H.eband_spw{ik}=blocks;
    timer=tic;x=wfcY2X(s.Y{ik});r.reconstruction_seconds=toc(timer);
    r.spw_attempts={struct('cgtol',spw.cgtol,'seconds',r.spw_seconds, ...
        'kernel',{r.spw_kernel},'status',r.spw_solver_status,'diagnostics',[])};
    s.age(ik)=s.age(ik)+1;s.ever_active(ik)=true;r.reason='persistent_spw';
    % Ordinary Davidson's own convergence/retries are retained. No independent
    % full-H residual gate, extra refinements or unrestricted PW fallback.
    assert(r.spw_solver_status.converged,'SPW:BLean:Solver', ...
        'SPW Davidson reached its retry limit at iteration %d k=%d.',t,ik);
else
    [x,e,pw,r.pw_kernel,r.pw_seconds,r.pw_solver_status]=spw_b_update_pw(mol,H{ik},x,prec,pw);
    r.kernel=r.pw_kernel;
    if ~s.disabled(ik)&&cfg.enable_switch
        timer=tic;[candidate,blocks,d]=spw_b_project_cluster(B,H{ik},x,e,cfg);
        r.projection_seconds=toc(timer);r.allocation_seconds=d.rank_seconds;
        eligible=d.physical_count==target&&r.pw_solver_status.converged&&t>=cfg.min_iteration;
        [s.counts{ik},s.stable(ik)]=spw_b_cluster_stability(s.counts{ik},s.stable(ik),d.counts,eligible);
        d.stable_steps=s.stable(ik);failed={};
        r.allocation_ready=d.physical_count==target;
        if r.allocation_ready&&isnan(s.first_allocation(ik)),s.first_allocation(ik)=t;end
        if ~r.allocation_ready,failed{end+1}='independent_band_count_mismatch';end
        if s.stable(ik)<cfg.stable_steps,failed{end+1}='unstable_counts';end
        if t<cfg.min_iteration,failed{end+1}='before_min_iteration';end
        if ~r.pw_solver_status.converged,failed{end+1}='pw_solver_retry_limit';end
        if isempty(failed)
            timer=tic;s.Y{ik}=candidate;s.prec{ik}=[];H.eband_spw{ik}=blocks;
            % No duplicate Ritz step here: the first SPW Davidson call computes
            % H*Y and diagonalizes its initial subspace (lrot=false for t>=2).
            r.switch_seconds=toc(timer);r.accepted=true;s.active(ik)=true;s.age(ik)=0;
            if isnan(s.accepted_after(ik)),s.accepted_after(ik)=t;end
            r.reason='independent_allocation_ready';
        else,r.reason=strjoin(failed,';');end
        r.failed_gates=failed;r.diagnostics=d;
        spw_b_cluster_print(d,sprintf('B-CLUSTER step=%d k=%d stable=%d/%d',t,ik,s.stable(ik),cfg.stable_steps));
        fprintf('B-cluster k=%d step=%d independent counts=%s physical=%d target=%d reps=%d: %s\n', ...
            ik,t,mat2str(d.counts),d.physical_count,target,d.representative_count,r.reason);
        fprintf('B-cluster projection: weight_cutoff=%.6g diagnostic=%d clusters=%d max_size=%d singleton_norms=%d screened=%d eig=%d diagnostic_eig=%d min_kept_weight=%.6g max_dropped_weight=%.6g dropped_bound=%.6g dropped_weight=%.6g QR_removed=%d\n', ...
            d.projection_weight_tolerance,d.projection_diagnostics,d.cluster_count,d.max_cluster_size, ...
            d.singleton_evaluations,d.screened_cluster_count,d.construction_eigensolves,d.diagnostic_eigensolves, ...
            d.cluster_retained_min_weight,d.cluster_discarded_max_weight, ...
            d.cluster_discarded_max_weight_upper_bound,d.cluster_discarded_weight,d.qr_removed_count);
    else,r.reason='disabled_or_no_reduction';end
end
r.physical_bands=numel(e);
assert(r.physical_bands==target,'SPW:BLean:Bands','Unexpected physical band count after solve.');
end
