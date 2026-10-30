% Original pilot-SPW benchmark workflow and console report.
repo_root=fileparts(fileparts(mfilename('fullpath')));
addpath(repo_root);KSSOLV_startup;kssolvpptype('default');
maxNumCompThreads(2); % Edit for HPC.
% pyenv('Version','/path/to/python'); % Structural symmetry only.
structure_file=fullfile(fileparts(repo_root),'Shared','structure','si2_primitive_bcs_setup.m');
energycutoff=30;energycutoff_coarse=5;autokpts=[1 1 1 0 0 0];
P=0.5*[0 1 1;1 0 1;1 1 0];p=-[1 1 1]/8;space_group=227;
keep_rho_data=false;
dateStr=datestr(now,'yyyymmdd_HHMMSSFFF');
folder_path=fullfile(fileparts(repo_root),'results',['Pilot-SPW_' dateStr]);mkdir(folder_path);
rhofile_path=fullfile(folder_path,'rho_data.mat');m=matfile(rhofile_path,'Writable',true);
log_file=fullfile(folder_path,sprintf('matlab_accuracy_davidson_qe_%s.log',dateStr));diary(log_file);
try
 run(structure_file);
 cry=Crystal('supercell',C,'atomlist',atomlist,'xyzlist',xyzlist,'ecut',energycutoff, ...
  'ecut_coarse',energycutoff_coarse,'name','C','autokpts',autokpts,'temperature',0);
 fprintf('Energy Cut-off is set to %.2f Ha.\n',cry.ecut);
 fprintf('Coarse Grid Energy Cut-off is set to %.2f Ha.\n',cry.ecut_coarse);
 opt=setksopt;opt.mixdim=8;opt.maxscfiter=45;opt.maxcgiter=15;opt.maxcgiter_c=opt.maxcgiter;
 opt.force=0;opt.symcharge=1;S=Sym(cry);S=Sbilbaoinfo(S,space_group,P,p);cry=genIBZ(cry,S);
 info_store=cell(3,1);rho_store=cell(3,1);ev_store=cell(3,1);nbnd0=cry.nbnd;
 coarse_control=[0 1 1];spw_control=[0 0 1];
 opt.test_proj=1;opt.eigmethod='davidson_qe';opt.scftol=1e-8;opt.cgtol=1e-2;
 opt.scftol_coarse=1e-3;opt.cgtol_c=opt.cgtol;opt.diag_profile=1;opt_report(opt);
 rng(101,'twister');
 for istep=1:3
  opt.coarse=coarse_control(istep);opt.usespw=spw_control(istep);
  fprintf('==============Part%d. coarse = %d, spw = %d=============\n',istep,opt.coarse,opt.usespw);
  if istep==1,cry.nbnd=nbnd0;else,cry.nbnd=ceil(1.10*nbnd0);end
  [~,H,X,info]=scf_spw_2gc_initAll_1(cry,opt,S);
  info_store{istep}=info;rho_store{istep}=H.rho;ev_store{istep}=H.eband;
  m.(sprintf('rho_%d',istep))=H.rho;clear H X info;
 end
 fprintf('==============Accuracy Report=============\n');
 eigval_err_report(cry,info_store);rho_err_report(cry,m);
 if opt.diag_profile
  fprintf('Standard SCF.\n');analyze_diag_profile(info_store{1}.prof_history);
  fprintf('Standard SCF with extra band.\n');analyze_diag_profile(info_store{2}.prof_history);
  fprintf('SPW SCF with extra band.\n');analyze_diag_profile(info_store{3}.prof_history);
 end
 save(fullfile(folder_path,'results.mat'),'info_store','rho_store','ev_store','opt','cry','structure_file','P','p','-v7');
 clear m;if ~keep_rho_data,delete(rhofile_path);end
 diary off;
catch ex,clear m;diary off;rethrow(ex);end
