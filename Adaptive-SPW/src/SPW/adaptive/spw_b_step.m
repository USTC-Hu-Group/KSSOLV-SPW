function [x,e,s,pw,spw,H,r] = spw_b_step(mol,H,x,prec,B,s,pw,spw,cfg,t,ik,target,audit)
% Screen allocation/seed quality, then validate solved SPW states before charge.
r=spw_b_profile_record(t,ik);r.cgtol=pw.cgtol;
allow_return=strcmp(cfg.return_policy,'audited');
refresh=allow_return&&s.active(ik)&&s.age(ik)>=cfg.refresh_interval;
needs_audit=allow_return&&audit&&~s.audit_done(ik);
if refresh||needs_audit
    timer=tic;fresh=genX0(mol,repmat(target,mol.nkpts,1));x=fresh{ik};
    r.restart_seconds=toc(timer);s.active(ik)=false;s.stable(ik)=0;
    if needs_audit,r.reason='final_unrestricted_audit';s.audit_done(ik)=true;
    else,r.reason='periodic_unrestricted_refresh';end
end
if s.active(ik)
    r.mode='SPW';if isnan(s.first_spw(ik)),s.first_spw(ik)=t;end
    % Reuse the same irrep spaces and H; tighten only if the achieved residual fails.
    requested_cgtol=spw.cgtol;
    for attempt=0:cfg.spw_refinements
        [s.Y{ik},e,blocks,spw,kernel,seconds,status]= ...
            spw_b_update_spw(mol,H{ik},s.Y{ik},s.prec{ik},spw);
        r.spw_seconds=r.spw_seconds+seconds;
        r.spw_kernel=kernel;r.spw_solver_status=status;r.kernel=kernel;
        H.eband_spw{ik}=blocks;
        timer=tic;x=wfcY2X(s.Y{ik});r.reconstruction_seconds=r.reconstruction_seconds+toc(timer);
        timer=tic;d=spw_b_residual(H{ik},x,e);r.validation_seconds=r.validation_seconds+toc(timer);
        d.full_residual=d.max_residual;d.full_checks_performed=true;r.diagnostics=d;
        r.spw_attempts{end+1}=struct('cgtol',spw.cgtol,'seconds',seconds,'kernel',{kernel}, ...
            'status',status,'diagnostics',d);
        failed={};
        if ~status.converged,failed{end+1}='spw_solver_retry_limit';end
        if ~isfinite(d.max_residual)||d.max_residual>cfg.post_spw_residual_tolerance,failed{end+1}='full_residual';end
        if ~isfinite(d.orthogonality)||d.orthogonality>cfg.orthogonality_tolerance,failed{end+1}='orthogonality';end
        if isempty(failed)||ismember('orthogonality',failed)||~isfinite(d.max_residual),break;end
        spw.cgtol=spw.cgtol*.1;
    end
    spw.cgtol=requested_cgtol;r.refinements=numel(r.spw_attempts)-1;
    s.age(ik)=s.age(ik)+1;s.ever_active(ik)=true;
    if ~isempty(failed)
        if ~allow_return
            error('SPW:B:SPWValidation','SPW output failed at step %d k=%d after %d refinements: %s. No PW recovery in stay_spw mode.', ...
                t,ik,r.refinements,strjoin(failed,';'));
        end
        s.active(ik)=false;s.disabled(ik)=true;r.failed_gates=failed;
        timer=tic;fresh=genX0(mol,repmat(target,mol.nkpts,1));x=fresh{ik};
        r.restart_seconds=r.restart_seconds+toc(timer);r.mode='SPW+PW';
        r.reason=['residual_or_orthogonality_fallback;' strjoin(failed,';')];
        [x,e,pw,r.pw_kernel,r.pw_seconds,r.pw_solver_status]=spw_b_update_pw(mol,H{ik},x,prec,pw);
        r.kernel=r.pw_kernel;
    end
else
    [x,e,pw,r.pw_kernel,r.pw_seconds,r.pw_solver_status]=spw_b_update_pw(mol,H{ik},x,prec,pw);
    r.kernel=r.pw_kernel;
    if ~s.disabled(ik)&&~audit
        H.eband{ik}=e;
        timer=tic;[candidate,blocks,d]=spw_b_project(B,H{ik},x,cfg,false);
        r.projection_seconds=toc(timer);r.allocation_seconds=d.rank_seconds;
        if isequal(s.counts{ik},d.counts),s.stable(ik)=s.stable(ik)+1;else,s.stable(ik)=1;end
        s.counts{ik}=d.counts;d.stable_steps=s.stable(ik);
        failed={};
        if ~d.allocation_feasible,failed{end+1}='allocation_infeasible';end
        if d.physical_count~=target,failed{end+1}='band_count_mismatch';end
        if ~d.rank_confident,failed{end+1}='ambiguous_rank';end
        if ~isfinite(d.subspace_error)||d.subspace_error>cfg.subspace_tolerance,failed{end+1}='subspace_loss';end
        if d.worst_check_performed && (~isfinite(d.worst_subspace_error)||d.worst_subspace_error>cfg.worst_subspace_tolerance),failed{end+1}='worst_subspace_loss';end
        if ~isfinite(d.input_orthogonality)||d.input_orthogonality>cfg.orthogonality_tolerance,failed{end+1}='input_orthogonality';end
        if ~isfinite(d.basis_error)||d.basis_error>cfg.basis_tolerance,failed{end+1}='basis_incomplete';end
        r.allocation_ready=isempty(failed);
        if r.allocation_ready&&isnan(s.first_allocation(ik)),s.first_allocation(ik)=t;end
        if s.stable(ik)<cfg.stable_steps,failed{end+1}='unstable_counts';end
        d.requested_tolerance_pass=pw.cgtol<=cfg.max_cgtol;
        if cfg.require_requested_tolerance&&~d.requested_tolerance_pass,failed{end+1}='loose_eigensolver_tolerance';end
        if t<cfg.min_iteration,failed{end+1}='before_min_iteration';end
        if ~r.pw_solver_status.converged,failed{end+1}='pw_solver_retry_limit';end
        if isempty(failed)
            timer=tic;pd=spw_b_residual(H{ik},x,e);r.validation_seconds=r.validation_seconds+toc(timer);
            d.pw_residual=pd.max_residual;
            if ~isfinite(pd.max_residual)||(strcmp(cfg.switch_policy,'strict')&&pd.max_residual>cfg.pw_residual_tolerance)
                failed{end+1}='pw_residual';
            end
            if isempty(failed)
                timer=tic;[candidate,blocks,d]=spw_b_prepare(B,H{ik},candidate,x,d);
                r.projection_seconds=r.projection_seconds+toc(timer);r.candidate_seconds=d.candidate_seconds;
                if ~isfinite(d.orthogonality)||d.orthogonality>cfg.orthogonality_tolerance,failed{end+1}='orthogonality';end
                if ~isfinite(d.full_residual)||d.full_residual>cfg.candidate_residual_tolerance,failed{end+1}='candidate_full_residual';end
            end
        end
        if isempty(failed)
            if cfg.enable_switch
                timer=tic;s.Y{ik}=candidate;s.prec{ik}=genHprecSpw(H,B,ik);H.eband_spw{ik}=blocks;
                r.switch_seconds=toc(timer);r.accepted=true;s.active(ik)=true;s.age(ik)=0;
                if isnan(s.accepted_after(ik)),s.accepted_after(ik)=t;end
                reason='ready';
            else,reason='monitor_only';end
        else,reason=strjoin(failed,';');end
        r.failed_gates=failed;r.diagnostics=d;
        if isempty(r.reason),r.reason=reason;else,r.reason=[r.reason ';' reason];end
        fprintf('B k=%d step=%d counts=%s physical=%d raw=%d representatives=%d loss=%.2e worst=%.2e: %s\n', ...
            ik,t,mat2str(d.counts),d.physical_count,d.raw_physical_count,d.representative_count, ...
            d.subspace_error,d.worst_subspace_error,reason);
    elseif isempty(r.reason),r.reason='disabled_or_no_reduction';end
end
r.physical_bands=numel(e);
end
