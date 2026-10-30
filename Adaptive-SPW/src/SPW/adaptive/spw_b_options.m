function cfg = spw_b_options(options,nspin)
% B-only research policy. Residual bounds are in Hartree, rank weights dimensionless.
% Scalar defaults to early seed acceptance; strict/SOC retains the old bounds.
if nargin<2,nspin=[];end
cfg=struct('return_policy','stay_spw','switch_policy','strict','spw_refinements',0,'enable_switch',true,'stable_steps',2,'rank_policy','adaptive', ...
    'rank_tolerance',1e-2,'retained_weight_min',0.9,'discarded_weight_max',0.1, ...
    'rank_gap_ratio',10,'max_cgtol',1e-4,'require_requested_tolerance',false, ...
    'subspace_tolerance',1e-2,'worst_subspace_tolerance',1e-2, ...
    'orthogonality_tolerance',1e-8,'basis_tolerance',1e-8, ...
    'pw_residual_tolerance',5e-3,'candidate_residual_tolerance',5e-3, ...
    'post_spw_residual_tolerance',5e-3,'final_residual_tolerance',2e-4, ...
    'refresh_interval',3,'min_iteration',1,'enabled_kpoints',[]);
if isequal(nspin,1),cfg.stable_steps=1;end
incoming=struct;
if isfield(options,'strategy_b'),incoming=options.strategy_b;end
assert(isstruct(incoming)&&isscalar(incoming),'SPW:B:Options','strategy_b must be a scalar struct.');
if isequal(nspin,1),cfg.switch_policy='scalar_early';end
if isfield(incoming,'switch_policy'),cfg.switch_policy=incoming.switch_policy;end
cfg.switch_policy=validatestring(cfg.switch_policy,{'strict','scalar_early'});
if strcmp(cfg.switch_policy,'scalar_early')
    assert(isequal(nspin,1),'SPW:B:Options','scalar_early requires nspin=1.');
    cfg.min_iteration=2;cfg.spw_refinements=2;
    cfg.retained_weight_min=.95;cfg.discarded_weight_max=.05;cfg.rank_gap_ratio=20;
    cfg.subspace_tolerance=.10;cfg.worst_subspace_tolerance=.15;
    cfg.candidate_residual_tolerance=.02;
end
if ~isempty(fieldnames(incoming))
    names=fieldnames(incoming);
    for j=1:numel(names)
        assert(isfield(cfg,names{j}),'SPW:B:Options','Unknown B option: %s',names{j});
        cfg.(names{j})=incoming.(names{j});
    end
end
cfg.switch_policy=validatestring(cfg.switch_policy,{'strict','scalar_early'});
validateattributes(cfg.spw_refinements,{'numeric'},{'scalar','integer','nonnegative','finite','<=',4});
cfg.return_policy=validatestring(cfg.return_policy,{'stay_spw','audited'});
cfg.rank_policy=validatestring(cfg.rank_policy,{'adaptive','fixed'});
for name={'enable_switch','require_requested_tolerance'}
    validateattributes(cfg.(name{1}),{'logical','numeric'},{'scalar','binary'});
end
for name={'stable_steps','refresh_interval','min_iteration'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive','finite'});
end
for name={'rank_tolerance','max_cgtol','subspace_tolerance','worst_subspace_tolerance', ...
        'orthogonality_tolerance','basis_tolerance','pw_residual_tolerance', ...
        'candidate_residual_tolerance','post_spw_residual_tolerance','final_residual_tolerance','rank_gap_ratio'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','positive','finite'});
end
validateattributes(cfg.retained_weight_min,{'numeric'},{'scalar','>',0,'<=',1,'finite'});
validateattributes(cfg.discarded_weight_max,{'numeric'},{'scalar','>=',0,'<',1,'finite'});
assert(cfg.discarded_weight_max<cfg.retained_weight_min,'SPW:B:Options','Rank confidence bounds overlap.');
if ~isempty(cfg.enabled_kpoints)
    validateattributes(cfg.enabled_kpoints,{'numeric'},{'vector','integer','positive','finite'});
end
end
