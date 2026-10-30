function cfg=spw_b_cluster_options(options,nspin)
% Isolated experiment; ordinary lean options are still parsed by their owner.
if ~isfield(options,'strategy_b_lean'),options.strategy_b_lean=struct;end
if ~isfield(options.strategy_b_lean,'stable_steps'),options.strategy_b_lean.stable_steps=2;end
cfg=spw_b_lean_options(options,nspin);
assert(cfg.stable_steps>=2,'SPW:BCluster:Stability','This experiment requires at least two consecutive eligible allocations.');
extra=struct('adjacent_gap_tolerance',1e-5,'max_cluster_size',12, ...
    'repair_neighbors',true,'repair_gap_tolerance',1e-4, ...
    'repair_overlap_tolerance',.1,'repair_ambiguity_window',[.1 .9]);
if isfield(options,'strategy_b_cluster')
    incoming=options.strategy_b_cluster;
    assert(isstruct(incoming)&&isscalar(incoming),'SPW:BCluster:Options','strategy_b_cluster must be scalar struct.');
    for name=fieldnames(incoming)'
        assert(isfield(extra,name{1}),'SPW:BCluster:Options','Unknown cluster option: %s',name{1});
        extra.(name{1})=incoming.(name{1});
    end
end
for name={'adjacent_gap_tolerance','repair_gap_tolerance'}
    validateattributes(extra.(name{1}),{'numeric'},{'real','scalar','positive','finite'});
end
validateattributes(extra.max_cluster_size,{'numeric'},{'scalar','integer','>=',2,'finite'});
validateattributes(extra.repair_neighbors,{'logical','numeric'},{'scalar','binary'});
validateattributes(extra.repair_overlap_tolerance,{'numeric'},{'scalar','real','>',0,'<',1,'finite'});
validateattributes(extra.repair_ambiguity_window,{'numeric'},{'vector','numel',2,'real','>',0,'<',1,'finite'});
assert(extra.repair_ambiguity_window(1)<extra.repair_ambiguity_window(2));
assert(extra.repair_gap_tolerance>=extra.adjacent_gap_tolerance);
for name=fieldnames(extra)',cfg.(name{1})=extra.(name{1});end
cfg.energy_cluster_tolerance=cfg.adjacent_gap_tolerance; % Metadata only: no span test.
end
