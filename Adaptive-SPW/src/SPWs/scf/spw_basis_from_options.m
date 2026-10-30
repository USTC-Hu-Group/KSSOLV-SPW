function basis = spw_basis_from_options(cry,options,symmetry)
% Choose the scalar BCS or optional scalar on-the-fly backend.
assert(cry.nspin==1 && ~cry.lspinorb,'SPWs:ScalarOnly', ...
    'This public SPW implementation supports scalar nspin=1 without SOC.');
args = {};
if isfield(options,'spw_options')
    assert(iscell(options.spw_options),'SPWs:Options','spw_options must be a cell array.');
    args = options.spw_options;
elseif isa(symmetry,'Sym') && ~isempty(symmetry.bilbao)
    args = symmetry.bilbao;
end
basis = SpwprecSet(cry,args{:});
end
