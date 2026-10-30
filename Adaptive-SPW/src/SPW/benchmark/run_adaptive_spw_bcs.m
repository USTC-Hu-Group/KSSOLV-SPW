function result=run_adaptive_spw_bcs(cfg)
strategy='B';
% Run the HPC cluster PW observer and adaptive B with stored BCS tables.
root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
addpath(root);KSSOLV_startup;kssolvpptype('default');
if ~isempty(cfg.python_executable),pyenv('Version',cfg.python_executable);end
maxNumCompThreads(cfg.threads);
if ~isfield(cfg,'extra_bands'),cfg.extra_bands=0;end
validateattributes(cfg.extra_bands,{'numeric'}, ...
 {'scalar','real','finite','integer','nonnegative'},mfilename,'cfg.extra_bands');
cfg.extra_bands=double(cfg.extra_bands);
% Declare script outputs so MATLAB does not bind atomlist to a toolbox constructor.
C=[];atomlist=[];xyzlist=[];
run(cfg.structure_file);
cry=Crystal('supercell',C,'atomlist',atomlist,'xyzlist',xyzlist, ...
 'ecut',cfg.cutoff,'autokpts',[1 1 1 0 0 0], ...
 'name',['BCS-' strategy],'temperature',0,'nspin',1,'lspinorb',false,'domag',false);
% Scalar, nonmagnetic, zero-temperature band target, shared by both runs.
occupied_bands=ceil(cry.nel/2);
cry.nbnd=occupied_bands+cfg.extra_bands;cry.abnd=true;
S=Sym(cry);S=Sbilbaoinfo(S,cfg.space_group,cfg.P,cfg.p);cry=genIBZ(cry,S);
opt=setksopt;opt.verbose=0;opt.eigmethod='davidson_qe';opt.diag_profile=1;
opt.mixdim=8;opt.maxscfiter=45;opt.maxcgiter=15;
opt.force=0;opt.symcharge=1;opt.scftol=1e-8;opt.cgtol=1e-2;
opt.coarse=0;opt.usespw=0;opt.test_proj=0;opt.cbreak=0;
opt.spw_options={cfg.space_group,cfg.P,cfg.p};
opt.strategy_b=struct('return_policy','stay_spw');
opt.strategy_b_lean=struct('enable_switch',true,'min_iteration',2,'stable_steps',2, ...
 'projection_weight_tolerance',.01,'projection_diagnostics',false);
opt.strategy_b_cluster=struct('adjacent_gap_tolerance',1e-5,'max_cluster_size',12, ...
 'repair_neighbors',true,'repair_gap_tolerance',1e-4,'repair_overlap_tolerance',.1);
labels={'PW','B'};seed=101;
keep_rho_data=false;
if isfield(cfg,'keep_rho_data'),keep_rho_data=cfg.keep_rho_data;end
folder=fullfile(root,'results',['bcs_' strategy '_' datestr(now,'yyyymmdd_HHMMSSFFF')]);mkdir(folder);
diary(fullfile(folder,'benchmark.log'));
try
 fprintf('----------------------options----------------------\n');
 fprintf('eig_method: %s.\n',opt.eigmethod);
 fprintf('Energy cutoff: %.6g Ha (PW and SPW).\n',cry.ecut);
 fprintf('Bands per k point: occupied=%d extra=%d total=%d (PW and SPW).\n', ...
  occupied_bands,cfg.extra_bands,cry.nbnd);
 fprintf('scftol: %.2e; cgtol: %.2e; maxcgiter: %d.\n', ...
  opt.scftol,opt.cgtol,opt.maxcgiter);
 packets=cell(1,2);
 for j=1:2
  input=cry;input.spw_nband=[];runopt=opt;
  runopt.usespw=double(j==2);
  rng(seed,'twister');
  fprintf('==============Part%d. coarse = %d, strategy B = %d=============\n', ...
   j,runopt.coarse,runopt.usespw);
  if strcmp(labels{j},'B')
   [mol,H,X,info]=scf_spw_strategy_b_cluster(input,runopt,S);
  else
   [mol,H,X,info]=scf_pw_strategy_b_cluster(input,runopt,S);
  end
  packets{j}=capture_strategy_b_run(mol,H,X,info,false);
  clear H X info
 end
 report_cfg=struct('Seed',seed,'Repetitions',1,'WarmupPairs',0, ...
  'OutputDir',folder,'SaveWavefunctions',false,'Implementation','lean', ...
  'coarse_control',[0 0],'spw_control',[0 1],'Threads',cfg.threads, ...
  'OccupiedBands',occupied_bands,'ExtraBands',cfg.extra_bands);
 fprintf('==============Accuracy and Time Report=============\n');
 report_opt=opt;report_opt.coarse=0;report_opt.usespw=0;
 result=report_strategy_b_cluster_comparison(cry,report_opt,packets,report_cfg);
 result.strategy=strategy;result.settings=cfg;result.output_folder=folder;
 save(fullfile(folder,'results.mat'),'result','-v7.3');
 fprintf('PW projection observer and adjacent-gap two-step Strategy B: see benchmark_wall_seconds for monitor-excluded timing.\n');
 rhofile=fullfile(folder,'rho_data.mat');
 if ~keep_rho_data && isfile(rhofile)
  delete(rhofile);
  fprintf('Removed duplicate rho_data.mat; densities remain in results.mat.\n');
 end
 diary off;
catch ex,diary off;rethrow(ex);end
end
