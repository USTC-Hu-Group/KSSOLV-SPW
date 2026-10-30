function cfg = spw_b_lean_options(options,nspin)
% Scalar lean projection. Weight means SQUARED raw cluster singular value.
% The legacy norm option is accepted and converted once, before projection.
assert(nspin==1,'SPW:BLean:Scope','Lean B supports scalar nspin=1 only.');
cfg=struct('return_policy','stay_spw','rank_policy','energy_clusters', ...
    'enable_switch',true,'stable_steps',1,'min_iteration',2,'enabled_kpoints',[], ...
    'projection_weight_tolerance',.01,'projection_norm_tolerance',.1, ...
    'projection_diagnostics',false,'projection_weight_scan',[.01 .05 .1 .25 .5 .75 .9], ...
    'energy_cluster_tolerance',1e-3,'independence_tolerance',.2);
incoming=struct;
if isfield(options,'strategy_b_lean')
    incoming=options.strategy_b_lean;
    assert(isstruct(incoming)&&isscalar(incoming),'SPW:BLean:Options','strategy_b_lean must be a scalar struct.');
    names=fieldnames(incoming);
    for j=1:numel(names)
        assert(isfield(cfg,names{j}),'SPW:BLean:Options','Unknown lean option: %s',names{j});
        cfg.(names{j})=incoming.(names{j});
    end
end
for name={'projection_weight_tolerance','projection_norm_tolerance','independence_tolerance'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','real','>',0,'<',1,'finite'});
end
has_weight=isfield(incoming,'projection_weight_tolerance');has_norm=isfield(incoming,'projection_norm_tolerance');
if has_weight&&has_norm
    assert(abs(cfg.projection_weight_tolerance-cfg.projection_norm_tolerance^2)<= ...
        32*eps(max(cfg.projection_weight_tolerance,cfg.projection_norm_tolerance^2)), ...
        'SPW:BLean:Options','Conflicting weight and legacy norm cutoffs: weight must equal norm squared.');
elseif has_norm,cfg.projection_weight_tolerance=cfg.projection_norm_tolerance^2;
end
cfg.projection_norm_tolerance=sqrt(cfg.projection_weight_tolerance);
assert(strcmp(cfg.return_policy,'stay_spw')&&strcmp(cfg.rank_policy,'energy_clusters'), ...
    'SPW:BLean:Options','Lean B uses persistent SPW and energy-cluster allocation.');
for name={'enable_switch','projection_diagnostics'}
    validateattributes(cfg.(name{1}),{'logical','numeric'},{'scalar','binary'});
end
for name={'stable_steps','min_iteration'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive','finite'});
end
validateattributes(cfg.energy_cluster_tolerance,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(cfg.projection_weight_scan,{'numeric'},{'vector','real','nonempty','>',0,'<',1,'finite'});
cfg.projection_weight_scan=unique([cfg.projection_weight_scan(:).' cfg.projection_weight_tolerance]);
if ~isempty(cfg.enabled_kpoints)
    validateattributes(cfg.enabled_kpoints,{'numeric'},{'vector','integer','positive','finite'});
end
end
