% BCS-only example. Python is used for structural symmetry, not irreps.
repo_root=fileparts(fileparts(mfilename('fullpath')));
addpath(repo_root);KSSOLV_startup;
cfg=struct;
cfg.structure_file=fullfile(fileparts(repo_root),'Shared','structure','si2_primitive_bcs_setup.m');
cfg.space_group=227;
cfg.P=0.5*[0 1 1;1 0 1;1 1 0];
cfg.p=-[1 1 1]/8; % For atoms at 0 and 1/4; centred +/-1/8 instead needs p=0.
cfg.python_executable=''; % Configure MATLAB pyenv beforehand, or put its Python path here.
cfg.threads=2; % Set for your HPC allocation.
cfg.cutoff=30; % Single cutoff for both PW and adaptive SPW; no pilot.
cfg.extra_bands=0; % Additional empty bands per k point, used by BOTH PW and adaptive SPW.
result=run_adaptive_spw_bcs(cfg);
