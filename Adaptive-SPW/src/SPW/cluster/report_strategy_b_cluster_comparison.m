function result = report_strategy_b_cluster_comparison(cry,opt,completed_runs,cfg)
% Shared accuracy/timing exports for script and callable two-target workflows.
% completed_runs{rep,1} is PW; {rep,2} is B. No SCF calls occur here.
energy_per_atom_tolerance_Ha=1e-6; % Benchmark agreement, not an SCF stopping tolerance.
nbnd0=cry.nbnd;bpolicy=completed_runs{1,2}.info.adaptive_options;
assert(isequal(size(completed_runs),[cfg.Repetitions 2]),'SPW:Benchmark:Report','Expected one PW/B pair per repetition.');
run_rows=struct([]);accuracy_rows=struct([]);eig_rows=struct([]);history_rows=struct([]);kernel_rows=struct([]);
info_store=cell(cfg.Repetitions,2);rho_store=cell(cfg.Repetitions,2);wavefunctions=cell(cfg.Repetitions,2);
for rep=1:cfg.Repetitions
    checks=cell(1,2);eigvals=cell(1,2);
    for target=1:2
        label='PW';if target==2,label='B';end
        packet=completed_runs{rep,target};out=packet.crystal;info=packet.info;
        assert(out.nbnd==nbnd0&&all(packet.physical_bands==nbnd0),'SPW:Benchmark:Bands','The normal band count changed.');
        checks{target}=packet.checks;info_store{rep,target}=info;rho_store{rep,target}=packet.rho;
        eigvals{target}=packet.eigenvalues;
        if cfg.SaveWavefunctions,wavefunctions{rep,target}=packet.wavefunctions;end
        row=struct('repetition',rep,'driver',string(label),'converged',info.converge,'scf_steps',info.scfiter, ...
            'normal_bands',nbnd0,'total_wall_seconds',info.t_total_wall, ...
            'postrun_validation_seconds',postrun_seconds(packet), ...
            'driver_plus_postrun_seconds',info.t_total_wall+postrun_seconds(packet), ...
            'implementation',string(implementation(info)),'scf_seconds',info.t_scf, ...
            'basis_seconds',info.t_basis,'pw_eigensolver_seconds',sum(info.t_direig(:)), ...
            'spw_eigensolver_seconds',sum_field(info,'t_spweig'),'allocation_seconds',0,'candidate_seconds',0, ...
            'projection_seconds',0,'switch_seconds',0,'reconstruction_seconds',sum_field(info,'t_y2x'), ...
            'validation_seconds',0,'restart_seconds',0,'refinements',0,'first_spw',"",'activated_kpoints',0);
        row.monitoring_basis_seconds=0;row.monitoring_scf_seconds=0;row.monitoring_seconds=0;
        if isfield(info,'projection_monitor')
            row.monitoring_basis_seconds=info.projection_monitor.basis_seconds;
            row.monitoring_scf_seconds=info.projection_monitor.scf_seconds;
            row.monitoring_seconds=info.projection_monitor.total_seconds;
        end
        row.benchmark_wall_seconds=info.t_total_wall-row.monitoring_seconds;
        row.benchmark_scf_seconds=info.t_scf-row.monitoring_scf_seconds;
        assert(row.benchmark_wall_seconds>=0&&row.benchmark_scf_seconds>=0,'SPW:PWMonitor:Timing','Invalid observer subtraction.');
        if target==2
            assert(~info.final_pw_audit,'SPW:Benchmark:Return','Unexpected PW audit.');
            if strcmp(implementation(info),'lean')
                [summary,~]=spw_b_cluster_profile_report(info,fullfile(cfg.OutputDir,sprintf('b_steps_r%d.csv',rep)));
            else
                [summary,~]=spw_b_profile_report(info,fullfile(cfg.OutputDir,sprintf('b_steps_r%d.csv',rep)));
            end
            for name={'allocation_seconds','candidate_seconds','projection_seconds','switch_seconds','reconstruction_seconds','validation_seconds','restart_seconds'}
                row.(name{1})=summary.(name{1});
            end
            rec=info.profile_b.records;row.first_spw=string(mat2str(info.activation_iteration(:).'));
            row.activated_kpoints=sum(isfinite(info.activation_iteration));
            row.refinements=sum(cellfun(@(r)r.refinements,rec(:)));
            for k=1:out.nkpts
                first=info.activation_iteration(k);if isnan(first),continue;end
                for t=first:info.scfiter
                    rr=rec{t,k};assert(strcmp(rr.mode,'SPW')&&rr.pw_seconds==0&&rr.restart_seconds==0, ...
                        'SPW:Benchmark:Return','PW solve/restart occurred after SPW activation.');
                end
            end
            kernel_rows=append_b_kernels(kernel_rows,info,rep);
        else
            for t=1:size(info.prof_history,1)
                for k=1:size(info.prof_history,2)
                    kernel_rows=append_kernel(kernel_rows,info.prof_history{t,k},rep,'PW','PW',t,k,1,NaN);
                end
            end
        end
        run_rows=append(run_rows,row);
        for t=1:info.scfiter
            hr=struct('repetition',rep,'driver',string(label),'iteration',t,'energy_Ha',info.Etotvec(t), ...
                'scf_error',info.SCFerrvec(t));history_rows=append(history_rows,hr);
        end
        clear packet
    end
    ref=info_store{rep,1};b=info_store{rep,2};delta=[];
    for k=1:cry.nkpts
        dk=eigvals{2}{k}-eigvals{1}{k};delta=[delta;dk]; %#ok<AGROW>
        er=struct('repetition',rep,'kpoint',k,'bands',numel(dk),'max_abs_Ha',max(abs(dk)), ...
            'mean_abs_Ha',mean(abs(dk)),'rmse_Ha',sqrt(mean(dk.^2)),'bias_Ha',mean(dk));eig_rows=append(eig_rows,er);
    end
    r0=charge_component(rho_store{rep,1});rb=charge_component(rho_store{rep,2});dv=rb(:)-r0(:);
    ar=struct('repetition',rep,'both_converged',ref.converge&&b.converge, ...
        'energy_difference_Ha',b.Etot-ref.Etot,'abs_energy_per_atom_Ha',abs(b.Etot-ref.Etot)/sum(cry.natoms), ...
        'eigenvalue_max_abs_Ha',max(abs(delta)),'eigenvalue_mean_abs_Ha',mean(abs(delta)), ...
        'eigenvalue_rmse_Ha',sqrt(mean(delta.^2)),'eigenvalue_bias_Ha',mean(delta), ...
        'density_relative_L2',norm(dv)/max(norm(r0(:)),eps),'density_max_abs',max(abs(dv)), ...
        'density_rmse',sqrt(mean(abs(dv).^2)),'pw_electrons',checks{1}.electrons,'b_electrons',checks{2}.electrons, ...
        'pw_occupied_residual_Ha',checks{1}.occupied_residual,'b_occupied_residual_Ha',checks{2}.occupied_residual, ...
        'pw_gram_error',checks{1}.gram_error,'b_gram_error',checks{2}.gram_error, ...
        'pw_norm_error',checks{1}.norm_error,'b_norm_error',checks{2}.norm_error, ...
        'pw_max_residual_Ha',checks{1}.max_residual,'b_max_residual_Ha',checks{2}.max_residual, ...
        'pw_density_electrons',checks{1}.density_electrons,'b_density_electrons',checks{2}.density_electrons);
    ar.energy_per_atom_tolerance_Ha=energy_per_atom_tolerance_Ha;
    ar.energy_per_atom_pass=ar.abs_energy_per_atom_Ha<energy_per_atom_tolerance_Ha;
    ar.reference_accuracy_pass=ar.both_converged&&ar.energy_per_atom_pass&&ar.density_relative_L2<3e-4;
    % Full-space residuals are reported above as diagnostics only.
    ar.residual_used_for_acceptance=false;
    ar.postrun_checks_pass=true;
    for j=1:2
        ck=checks{j};vals=[ck.electrons,ck.density_electrons,ck.gram_error,ck.norm_error];
        ar.postrun_checks_pass=ar.postrun_checks_pass&&all(isfinite(vals))&& ...
            abs(ck.electrons-cry.nel)<=1e-8*max(1,cry.nel)&& ...
            abs(ck.density_electrons-cry.nel)<=1e-8*max(1,cry.nel)&& ...
            ck.gram_error<=1e-8&&ck.norm_error<=1e-8;
    end
    if strcmp(implementation(b),'lean')
        ar.reference_accuracy_pass=ar.reference_accuracy_pass&&ar.postrun_checks_pass;
    end
    accuracy_rows=append(accuracy_rows,ar);
    % Persist each completed pair, including unconverged cases for diagnosis.
    result=struct('configuration',cfg,'crystal',cry,'options',opt,'b_policy',bpolicy, ...
        'info_store',{info_store},'rho_store',{rho_store},'runs',struct2table(run_rows), ...
        'accuracy',struct2table(accuracy_rows),'eigenvalues_per_k',struct2table(eig_rows), ...
        'scf_history',struct2table(history_rows),'kernels',struct2table(kernel_rows));
    result.scf_history=add_davidson_times(result.scf_history,result.kernels);
    result.davidson_step_comparison=compare_davidson_steps(result.scf_history);
    save(fullfile(cfg.OutputDir,'results.mat'),'result','-v7.3');
    rhofile=fullfile(cfg.OutputDir,'rho_data.mat');
    if isfile(rhofile),save(rhofile,'rho_store','-append');else,save(rhofile,'rho_store','-v7.3');end
    if cfg.SaveWavefunctions,save(fullfile(cfg.OutputDir,'wavefunctions.mat'),'wavefunctions','-v7.3');end
    writetable(result.runs,fullfile(cfg.OutputDir,'comparison.csv'));
    writetable(result.accuracy,fullfile(cfg.OutputDir,'accuracy.csv'));
    writetable(result.eigenvalues_per_k,fullfile(cfg.OutputDir,'eigenvalues_per_k.csv'));
    writetable(result.scf_history,fullfile(cfg.OutputDir,'scf_history.csv'));
    writetable(result.davidson_step_comparison,fullfile(cfg.OutputDir,'davidson_step_comparison.csv'));
    writetable(result.kernels,fullfile(cfg.OutputDir,'kernel_profile.csv'));
    fprintf('\nAccuracy comparison, repetition %d:\n',rep);disp(struct2table(ar));
end
result.kernel_totals=kernel_totals(result.kernels);
result.median_wall_time_ratio=median(result.runs.total_wall_seconds(result.runs.driver=="PW"))/ ...
    median(result.runs.total_wall_seconds(result.runs.driver=="B"));
result.comparison_valid=all(result.accuracy.reference_accuracy_pass)&& ...
    all(result.runs.activated_kpoints(result.runs.driver=="B")>0);
result.median_wall_speedup=NaN;
if result.comparison_valid,result.median_wall_speedup=result.median_wall_time_ratio;end
result.median_benchmark_wall_time_ratio=median(result.runs.benchmark_wall_seconds(result.runs.driver=="PW"))/ ...
    median(result.runs.benchmark_wall_seconds(result.runs.driver=="B"));
result.median_benchmark_wall_speedup=NaN;
if result.comparison_valid,result.median_benchmark_wall_speedup=result.median_benchmark_wall_time_ratio;end
writetable(result.kernel_totals,fullfile(cfg.OutputDir,'kernel_totals.csv'));
save(fullfile(cfg.OutputDir,'results.mat'),'result','-v7.3');
fprintf('\nTIME/SCF REPORT\n');disp(result.runs);fprintf('Measured median total-wall PW/B ratio = %.4f; validated comparison = %d\n', ...
    result.median_wall_time_ratio,result.comparison_valid);
fprintf('\nDAVIDSON KERNEL TOTALS (nested within eigensolver wall time, all refinement attempts)\n');disp(result.kernel_totals);
fprintf('\nDAVIDSON TIME BY SCF STEP (sum over all k points, irrep blocks and attempts)\n');
fprintf('PW/B pairs use the same iteration index; their SCF states/tolerances may differ.\n');
disp(result.davidson_step_comparison(:,{'repetition','iteration','pw_davidson_seconds', ...
    'b_davidson_seconds','b_solver_mode','pw_over_b_ratio'}));
fprintf('These kernel times exclude projection/allocation and other outer SCF work.\n');
fprintf('PW/B ratio excluding PW-only monitor = %.4f; validated comparison = %d\n', ...
    result.median_benchmark_wall_time_ratio,result.comparison_valid);
fprintf('benchmark_wall_seconds excludes only the independent PW observer; all real Strategy B costs remain included.\n');
fprintf('Results retained in %s\n',cfg.OutputDir);
end

function rows=append(rows,row)
if isempty(rows),rows=row;else,rows(end+1)=row;end
end

function r=charge_component(rho)
if iscell(rho),r=rho{1};else,r=rho;end
end

function rows=append_b_kernels(rows,info,rep)
rec=info.profile_b.records;
for t=1:size(rec,1)
    for k=1:size(rec,2)
        rr=rec{t,k};rows=append_kernel(rows,rr.pw_kernel,rep,'B','PW',t,k,1,rr.cgtol);
        for a=1:numel(rr.spw_attempts)
            ss=rr.spw_attempts{a};rows=append_kernel(rows,ss.kernel,rep,'B','SPW',t,k,a,ss.cgtol);
        end
    end
end
end

function rows=append_kernel(rows,item,rep,driver,mode,t,k,attempt,cgtol)
if isempty(item),return;end
if isstruct(item),blocks={item};else,blocks=item;end
for a=1:numel(blocks)
    pd=blocks{a};if isempty(pd),continue;end
    irrep=0;if strcmp(mode,'SPW'),irrep=a;end
    row=struct('repetition',rep,'driver',string(driver),'mode',string(mode),'iteration',t,'kpoint',k, ...
        'irrep',irrep,'attempt',attempt,'requested_cgtol',cgtol);
    for name={'t_total','t_hpsi','t_proj','t_eig','t_upd','n_hpsi_ops','n_restarts','dav_iter'}
        fn=name{1};row.(fn)=0;if isfield(pd,fn),row.(fn)=pd.(fn);end
    end
    rows=append(rows,row);
end
end

function totals=kernel_totals(kernels)
rows=struct([]);groups=unique(kernels(:,{'repetition','driver','mode'}),'rows');
for j=1:height(groups)
    ids=kernels.repetition==groups.repetition(j)&kernels.driver==groups.driver(j)&kernels.mode==groups.mode(j);
    row=table2struct(groups(j,:));
    for name={'t_total','t_hpsi','t_proj','t_eig','t_upd','n_hpsi_ops','n_restarts','dav_iter'}
        row.(name{1})=sum(kernels.(name{1})(ids));
    end
    rows=append(rows,row);
end
totals=struct2table(rows);
end

function value=sum_field(info,name)
value=0;if isfield(info,name),value=sum(info.(name)(:));end
end

function value=implementation(info)
value='PW';if isfield(info,'profile_b'),value='baseline';end
if isfield(info,'implementation'),value=info.implementation;end
end

function seconds=postrun_seconds(packet)
seconds=NaN;if isfield(packet,'postrun_validation_seconds'),seconds=packet.postrun_validation_seconds;end
end

function history=add_davidson_times(history,kernels)
% Pure Davidson kernels: include every k, irrep and refinement attempt once.
n=height(history);history.davidson_seconds=NaN(n,1);
history.pw_davidson_seconds=NaN(n,1);history.spw_davidson_seconds=NaN(n,1);
history.davidson_cumulative_seconds=NaN(n,1);history.solver_mode=strings(n,1);
for j=1:n
    ids=kernels.repetition==history.repetition(j)&kernels.driver==history.driver(j)& ...
        kernels.iteration==history.iteration(j);
    history.solver_mode(j)="unrecorded";
    if ~any(ids),continue;end
    history.pw_davidson_seconds(j)=sum(kernels.t_total(ids&kernels.mode=="PW"));
    history.spw_davidson_seconds(j)=sum(kernels.t_total(ids&kernels.mode=="SPW"));
    history.davidson_seconds(j)=sum(kernels.t_total(ids));
    modes=unique(kernels.mode(ids));
    if numel(modes)==1,history.solver_mode(j)=modes;else,history.solver_mode(j)="mixed";end
end
for j=1:n
    ids=history.repetition==history.repetition(j)&history.driver==history.driver(j)& ...
        history.iteration<=history.iteration(j);
    history.davidson_cumulative_seconds(j)=sum(history.davidson_seconds(ids));
end
end

function comparison=compare_davidson_steps(history)
% Missing iterations stay NaN when the runs converge in different step counts.
keys=unique(history(:,{'repetition','iteration'}),'rows');rows=struct([]);
for j=1:height(keys)
    row=table2struct(keys(j,:));
    row.pw_davidson_seconds=NaN;row.b_davidson_seconds=NaN;
    row.b_pw_davidson_seconds=NaN;row.b_spw_davidson_seconds=NaN;
    row.pw_cumulative_davidson_seconds=NaN;row.b_cumulative_davidson_seconds=NaN;
    row.b_solver_mode="absent";row.pw_over_b_ratio=NaN;
    ids=history.repetition==row.repetition&history.iteration==row.iteration;
    pw=history(ids&history.driver=="PW",:);b=history(ids&history.driver=="B",:);
    if ~isempty(pw)
        row.pw_davidson_seconds=pw.davidson_seconds;
        row.pw_cumulative_davidson_seconds=pw.davidson_cumulative_seconds;
    end
    if ~isempty(b)
        row.b_davidson_seconds=b.davidson_seconds;
        row.b_pw_davidson_seconds=b.pw_davidson_seconds;
        row.b_spw_davidson_seconds=b.spw_davidson_seconds;
        row.b_cumulative_davidson_seconds=b.davidson_cumulative_seconds;
        row.b_solver_mode=b.solver_mode;
    end
    if isfinite(row.pw_davidson_seconds)&&isfinite(row.b_davidson_seconds)&&row.b_davidson_seconds>0
        row.pw_over_b_ratio=row.pw_davidson_seconds/row.b_davidson_seconds;
    end
    rows=append(rows,row);
end
comparison=struct2table(rows);
end
