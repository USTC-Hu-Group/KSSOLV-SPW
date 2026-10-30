function state = spw_b_init(nk,nsteps,basis,cfg)
state.active=false(nk,1); state.disabled=false(nk,1);
state.ever_active=false(nk,1); state.audit_done=false(nk,1);
state.first_allocation=nan(nk,1); state.first_spw=nan(nk,1); state.accepted_after=nan(nk,1);
state.age=zeros(nk,1); state.stable=zeros(nk,1);
state.counts=cell(nk,1); state.Y=cell(nk,1); state.prec=cell(nk,1);
state.profile=struct('schema_version',2,'strategy','B', ...
    'records',{cell(nsteps,nk)},'iteration_seconds',zeros(nsteps,1));
assert(all(cfg.enabled_kpoints<=nk),'SPW:B:Options','enabled_kpoints exceeds the k mesh.');
for ik=1:nk
    % A single 1D sector offers no block reduction.
    nonempty=cellfun(@(m)~isempty(m),basis{ik}.gmat(:,1));
    state.disabled(ik)=sum(nonempty)==1 && max(basis{ik}.dim(nonempty))==1;
    if ~isempty(cfg.enabled_kpoints) && ~ismember(ik,cfg.enabled_kpoints)
        state.disabled(ik)=true;
    end
end
end
