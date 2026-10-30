function result = benchmark_strategy_b(cry,opt,S,varargin)
% Reusable two-condition benchmark for an already constructed Crystal/Sym.
% All output/report work is outside measured driver wall time.
root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
p=inputParser;addParameter(p,'Seed',101);addParameter(p,'Repetitions',1);
addParameter(p,'WarmupPairs',0);addParameter(p,'OutputDir','');
addParameter(p,'Implementation','baseline');addParameter(p,'SaveWavefunctions',false);parse(p,varargin{:});cfg=p.Results;
cfg.Implementation=validatestring(cfg.Implementation,{'baseline','lean'});
bdriver=@scf_spw_strategy_b;pwdriver=@scf_spw_strategy_a;
if strcmp(cfg.Implementation,'lean'),bdriver=@scf_spw_strategy_b_lean;pwdriver=@scf_pw_strategy_b_lean;end
validateattributes(cfg.Seed,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(cfg.Repetitions,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.WarmupPairs,{'numeric'},{'scalar','integer','nonnegative'});
opt.coarse=0;opt.usespw=0;opt.test_proj=0;opt.cbreak=0;opt.diag_profile=1;
for cache={'h_diag','s_diag'},if isfield(opt,cache{1}),opt=rmfield(opt,cache{1});end,end
cry.spw_nband=[];nbnd0=cry.nbnd;
if ~isfield(opt,'strategy_b'),opt.strategy_b=struct;end
bopt=opt;bopt.strategy_b.return_policy='stay_spw';bopt.strategy_b.enable_switch=true;
if strcmp(cfg.Implementation,'lean'),spw_b_lean_options(bopt,cry.nspin);else,spw_b_options(bopt,cry.nspin);end
if isempty(cfg.OutputDir),cfg.OutputDir=fullfile(root,'results',['B_comparison_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);end
if ~isfolder(cfg.OutputDir),mkdir(cfg.OutputDir);end
assert(~isfile(fullfile(cfg.OutputDir,'results.mat')),'SPW:Benchmark:Output','Choose a new OutputDir to preserve earlier results.');
diary(fullfile(cfg.OutputDir,'benchmark.log'));cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
fprintf('TWO TARGETS: full PW and persistent Strategy B, nbnd=%d, ecut=%.3f Ha, nk=%d\n',nbnd0,cry.ecut,cry.nkpts);
fprintf('SCF tol=%.2e, initial cgtol=%.2e, fixed=%d, repeats=%d, warmup pairs=%d\n', ...
    opt.scftol,opt.cgtol,opt.fixcgtol,cfg.Repetitions,cfg.WarmupPairs);
fprintf('Identical input X0/rho0 and RNG seed for each pair. No extra bands or pilot.\n');
for w=1:cfg.WarmupPairs
    rng(cfg.Seed,'twister');[~,~,~,~]=pwdriver(cry,opt,S);
    rng(cfg.Seed,'twister');[~,~,~,~]=bdriver(cry,bopt,S);
end
completed_runs=cell(cfg.Repetitions,2);
for rep=1:cfg.Repetitions
    order=[1 2];if mod(rep,2)==0,order=[2 1];end
    for target=order
        rng(cfg.Seed,'twister');label='PW';if target==2,label='B';end
        fprintf('\n========== repetition %d, target %s ==========%s',rep,label,newline);
        if target==1,[out,H,X,info]=pwdriver(cry,opt,S);
        else,[out,H,X,info]=bdriver(cry,bopt,S);end
        completed_runs{rep,target}=capture_strategy_b_run(out,H,X,info,cfg.SaveWavefunctions);
        clear H X
    end
end
result=report_strategy_b_comparison(cry,opt,completed_runs,cfg);
end
