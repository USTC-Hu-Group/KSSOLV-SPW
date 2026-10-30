function [mol,H,X,info] = scf_spw_strategy_b(mol,options,varargin)
% Strategy B: experimental per-k activation within one fine-grid SCF.
% Derived from the supplied SCF loop; Strategy A and original numerical kernels remain unchanged.
if nargin<2, options=setksopt; end
driver_start=tic;
cfg=spw_b_options(options,mol.nspin);
assert(isa(mol,'Crystal') && mol.nspin==1 && ~mol.lspinorb && ~mol.domag, ...
    'SPW:B:Scope','B supports nonmagnetic scalar crystals without SOC.');
assert(~options.ishybrid && mol.temperature==0 && options.symcharge==1, ...
    'SPW:B:Scope','B currently requires pure DFT, zero temperature and symcharge=1.');
assert(~options.coarse,'SPW:B:NoPilot','Strategy B must use coarse=0.');
assert(strcmpi(options.eigmethod,'davidson_qe'),'SPW:B:Solver', ...
    'This first Strategy B implementation supports davidson_qe only.');
options.usespw=0; options.test_proj=0; options.cbreak=0;
% Drop caller caches: they may belong to another basis or a previous run.
for cache_name={'h_diag','s_diag'}
    if isfield(options,cache_name{1}), options=rmfield(options,cache_name{1}); end
end

    % SCF Self Consistent Field iteration, both for semiconductor and metal.
    %    [mol,H,X,info] = SCF(mol,options) adopts Self Consistent Field (SCF)
    %    iteration to find the ground state minimum total energy and the
    %    corresponding wave functions. mol is a Molecule object and options is
    %    the options for running the SCF. Please read setksopt for detailed
    %    information about options. SCF returns the molecule mol with/without
    %    force, the Hamiltonian H, the wave functions X, and the information
    %    for each iteration in info.

    %This file is a merged version of the old scf, scf4m and scf4c.

    global t_spw_forward;
    global t_spw_backward;
    t_spw_forward = 0;
    t_spw_backward = 0;


    fprintf('Total Number of Bands: %03d.\n',mol.nbnd);

    if (nargin < 2)
        options = setksopt();
    end

    S = [];

    isSym = cellfun(@(x) isa(x,'Sym'),varargin);

    if isfield(options,'symcharge') && options.symcharge ==1
        fprintf('Use Symmetrized Charge Densify.\n')
        idxSym = find(isSym,1);
        if ~isempty(idxSym)
            S = varargin{idxSym};
        else
            S = Sym(mol);
        end
    end

    basis_start=tic;
    smat_cell=spw_basis_from_options(mol,options,S);
    basis_seconds=toc(basis_start);
    scfstart  = tic;

    % Initialize input variables
    global verbose;
    verbose=options.verbose;
    force      = options.force;
    maxscfiter = options.maxscfiter;
    scftol     = options.scftol;
    what2mix   = options.what2mix;
    mixtype    = options.mixtype;
    mixdim     = options.mixdim;
    betamix    = options.betamix;
    brank      = options.brank;
    X          = options.X0;
    rho        = options.rho0;

    iscryst    = isa(mol,'Crystal');
    ishybrid   = options.ishybrid;
    nspin      = mol.nspin;
    domag      = mol.domag;
    smear      = mol.smear;
    Tbeta      = mol.temperature*8.6173324e-5/13.6;
    %Tbeta      = 315774.67 / mol.temperature;
    %options.cgtol = 1e-9;
    %options.cgtol = 1e-2;
    %The original value of cgtol is 1e-2, it seems not correct, and the final result is wrong.
    %Anyway, 1e-9 is safe.

    % Initialize Hamiltonian, Wavefun, and Preconditioners
    [mol,H,X,Hprec,nocc]=iterinit(mol,rho,X);
    nXcols=ncols(X); ev=zeros(sumel(nXcols),1);
    % calculate Ewald and Ealphat
    Eewald     = getEewald(mol);
    Ealphat    = getEalphat(mol);

    vion       = H.vion;
    vext       = H.vext;
    if nspin==4 && options.symcharge==1
        H.vtot = sympotential(mol,H.vtot,S);
    end
    vtot       = H.vtot;
    rho        = H.rho;

    % Initialize output variables
    Etotvec    = zeros(maxscfiter,1);
    scferr     = zeros(maxscfiter,1);
    dfmat      = [];
    dvmat      = [];
    cdfmat     = [];

    nkpts=mol.nkpts; wks=mol.wks;
    info.t_direig=[]; info.t_spweig=[]; info.t_y2x=0;
    state=spw_b_init(nkpts,maxscfiter,smat_cell,cfg);
    pw_options=options; spw_options=options; spw_options.spwdavidprec=0;
    spw_options.h_diag=cell(nkpts,numel(smat_cell{1}.dim));
    spw_options.s_diag=cell(nkpts,numel(smat_cell{1}.dim));
    final_audit=false; final_residuals=[];density_checks=cell(maxscfiter,1);
    if ishybrid
        Vexx       = options.vexx;
        H.vexx     = Vexx;
    end

    vhart = getVhart(mol,rho);
    Ecoul_old = getEcoul(mol,rho,vhart);

    scf_prof_history = cell(maxscfiter, nkpts);
    info.converge=false; info.stop_reason='max_iterations';
    fprintf('Beging SCF calculation for %s...\n',mol.name);
    for iterscf = 1:maxscfiter

        fprintf('SCF iter %3d:\n', iterscf);
        options.iterscf = iterscf;
        step_start=tic;

        rhoin  = rho;
        vtotin = vtot;

        first = (iterscf == 1);
        if first&&isfield(options,'ev0')
            H.eband = options.ev0;
        end
        pw_options.cgtol=options.cgtol; pw_options.iterscf=iterscf;
        spw_options.cgtol=options.cgtol; spw_options.iterscf=iterscf;
        idx=0;
        for ik=1:nkpts
            ids=idx+(1:nXcols(ik)); idx=ids(end);
            [x,e,state,pw_options,spw_options,H,rec]=spw_b_step( ...
                mol,H,X{ik},Hprec{ik},smat_cell{ik},state, ...
                pw_options,spw_options,cfg,iterscf,ik,nXcols(ik),final_audit);
            X{ik}=x; ev(ids)=e; H.eband{ik}=e;
            state.profile.records{iterscf,ik}=rec;
            scf_prof_history{iterscf,ik}=rec.kernel;
            info.t_direig(end+1)=rec.pw_seconds;
            info.t_spweig(end+1)=rec.spw_seconds;
            info.t_y2x=info.t_y2x+rec.reconstruction_seconds;
        end

        % Acceptance at t stores only the next seed. Charge uses the states
        % solved at t, reconstructed and checked, with fresh occupations.
        [rho,X,occ,mol.efermi,dc]=spw_b_density(mol,X,ev,S,cfg);
        dc.sources=cellfun(@(r)r.mode,state.profile.records(iterscf,:),'UniformOutput',false);
        density_checks{iterscf}=dc;info.occ=occ;

        H.rho = rho;

        if strcmpi(what2mix,'rho')
            if nspin == 1
                %rhoerr = norm(rho(:)-rhoin(:))/norm(rhoin(:));
                rhoerr = 2*rhoerr_qe(mol,rho,rhoin);
            else
                rhoerr = 2*rhoerr_qe(mol,rho,rhoin);
            end
            scferr(iterscf) = rhoerr;
            fprintf('Rel Rho Err     = %20.3e\n',rhoerr);

            [rho,dfmat,dvmat,cdfmat] =...
                potmixing(mol,rhoin,rho,iterscf,mixtype,...
                betamix, dfmat, dvmat, cdfmat, mixdim, brank);
        end

        if nspin == 1
            Entropy = getEntropy(ev,mol.efermi,Tbeta,smear)*Tbeta*2;
        else
            Entropy = getEntropy(ev,mol.efermi,Tbeta,smear)*Tbeta;
        end

        if iscryst
            if nspin == 4
                Entropy = 0; first = 0;
                for ik = 1:nkpts
                    ids = first+(1:nXcols(ik)); first = ids(end);
                    Entropy = Entropy+wks(ik)*getEntropy(ev(ids),mol.efermi,Tbeta,smear)*Tbeta;
                end
            else
                Entropy = Entropy/nkpts;
            end
        end
        ev_raw = ev;
        % Kinetic energy and some additional energy terms
        if iscryst
            idx = 0;
            for ik = 1:nkpts*(mol.lsda+1)
                idx = idx(end) + (1:nXcols(ik));
                % the weight is multiplied after calculation of Entropy
                ev(idx) = ev(idx)*wks(ik);
            end
        end

        if nspin == 1
            Ekin = 2*sum(ev.*occ);
        else
            Ekin = sum(ev.*occ);
        end

        % ionic and external potential energy was included in Ekin
        % along with incorrect Ecoul and Exc. Need to correct them
        % later;
        ev = ev_raw; % Report physical, unweighted eigenvalues.
        Ecor = getEcor(mol, rho, vtot, vion, vext);

        % Compute Hartree and exchange correlation energy and potential
        % using the new charge density; update the total potential
        [vhart,vxc,uxc2,rho,uxcsr]=getVhxc(mol,rho);

        % Update total potential
        vtot = getVtot(mol, vion, vext, vhart, vxc);
        if nspin==4 && options.symcharge==1
            vtot = sympotential(mol,vtot,S);
        end
        if strcmpi(what2mix,'pot')
            if nspin == 1
                %vtoterr = norm(vtot(:)-vtotin(:))/norm(vtotin(:));
                vtoterr = rhoerr_qe(mol,vtot,vtotin);
            elseif nspin == 2||nspin == 4
                vtoterr = rhoerr_qe(mol,vtot,vtotin);
            end
            scferr(iterscf) = vtoterr;
            fprintf('Rel Vtot Err    = %20.3e\n',vtoterr);

            [vtot,dfmat,dvmat,cdfmat] = ...
                potmixing(mol,vtotin,vtot,iterscf,mixtype,...
                betamix,dfmat,dvmat,cdfmat,mixdim,brank);
        end
        H.vtot = vtot;

        % Calculate the potential energy based on the new potential
        Ecoul = getEcoul(mol,rho,vhart);
        Exc   = getExc(mol,rho,uxc2,uxcsr);
        Etot  =  Entropy + Ekin + Eewald + Ealphat + Ecor + Ecoul + Exc;

        if ishybrid
        % Exchange energy is double counted in Ekin, need correction.
            Exx  = getExx(X,Vexx,mol);
            if nspin == 2 || nspin == 4
                Exx = Exx/2;
            end
        Etot = Etot - Exx;
        end
        Etotvec(iterscf) = Etot;

        % Convergence check
        fprintf('Total Energy    = %20.13e\n', Etot);
        [cvg,resfro] = reportconverge(H,X,iterscf,maxscfiter, ...
            scferr(iterscf),scftol,verbose);
        if cvg && any(state.ever_active) && (final_audit || strcmp(cfg.return_policy,'stay_spw'))
            final_residuals=cell(nkpts,1); residual_ok=true;
            for audit_k=1:nkpts
                check_start=tic;
                fd=spw_b_residual(H{audit_k},X{audit_k},H.eband{audit_k});
                final_residuals{audit_k}=fd;
                ar=state.profile.records{iterscf,audit_k};
                ar.validation_seconds=ar.validation_seconds+toc(check_start);
                state.profile.records{iterscf,audit_k}=ar;
                residual_ok=residual_ok && all(isfinite([fd.occupied_residual,fd.max_residual,fd.orthogonality])) && ...
                    fd.occupied_residual<=cfg.final_residual_tolerance && ...
                    fd.max_residual<=cfg.pw_residual_tolerance && fd.orthogonality<=cfg.orthogonality_tolerance && ...
                    ((strcmp(ar.mode,'SPW')&&ar.spw_solver_status.converged)|| ...
                     (~strcmp(ar.mode,'SPW')&&ar.pw_solver_status.converged));
            end
            if ~residual_ok
                cvg=false; info.stop_reason='final_residual_not_converged';
                fprintf('B: density converged; continue current solver until achieved residuals pass.\n');
            end
        end
        state.profile.iteration_seconds(iterscf)=toc(step_start);
        % Only the opt-in audited policy schedules an unrestricted PW solve.
        % stay_spw validates current states and continues their SPW history.
        if cvg && any(state.ever_active) && ~final_audit && strcmp(cfg.return_policy,'audited')
            final_audit=true; state.active(:)=false; state.disabled(:)=true;
            cvg=false;
            fprintf('B: schedule unrestricted PW convergence audit.\n');
        end
        if cvg
            info.converge = true;
            info.stop_reason = 'scf_converged';
            info.scfiter = iterscf;
            info.prof_history = scf_prof_history(1:iterscf,:);
            break;
        end
        deltaE = abs(Ecoul - Ecoul_old);
        Ecoul_old = Ecoul;
        if ~options.fixcgtol
            if 0
                options.cgtol = min(options.cgtol,0.01*deltaE/max(1.0,nocc));
                options.cgtol = max(options.cgtol,1e-9);
            else
                if 0
                 new_cgtol = 0.01 * scferr(iterscf) / max(1.0, nocc);
                 new_cgtol = min(new_cgtol, 1e-2);
                 options.cgtol = max(new_cgtol, 1e-9);
                else
                    options.cgtol = min(options.cgtol, 0.1*scferr(iterscf)/max(1,mol.nel));
                    options.cgtol = max(options.cgtol, 1e-10);
                end

            end
        end
         fprintf('cgtol is set to %.2e\n',options.cgtol);
    end

    info.prof_history = scf_prof_history(1:iterscf,:);
    info.scfiter = iterscf;
    info.strategy='B'; info.adaptive_options=cfg;
    info.allocation_iteration=state.first_allocation;
    info.activation_iteration=state.first_spw;
    info.accepted_after_iteration=state.accepted_after;
    info.profile_b=state.profile;
    info.profile_b.records=state.profile.records(1:iterscf,:);
    info.profile_b.iteration_seconds=state.profile.iteration_seconds(1:iterscf);
    info.profile_b.basis_seconds=basis_seconds;
    info.final_pw_audit=final_audit && info.converge;
    info.final_residual_check=any(state.ever_active) && info.converge && ~isempty(final_residuals);
    info.final_residuals=final_residuals;
    info.density_checks=density_checks(1:iterscf);


    if (nspin == 4 && ~domag) || nspin == 1
        H.dv = vtot - vtotin;
    else
        H.dv = rho_mix(mol,-1,vtot,vtotin); % V(out)- V(in) used to correct the forces
    end

    if iscryst
        X = assignoccs(X,occ);
    else
        if nspin == 1||nspin == 4
            X.occ = occ;
        elseif nspin == 2
            X{1}.occ = occ(1:mol.nbnd);
            X{2}.occ = occ(mol.nbnd+1:end);
        end
    end

    if force
        mol.xyzforce = getFtot(mol,H,X,rho);
        info.Force = mol.xyzforce;
    end

    %{
    if iscryst
        info.Eigvals = reshape(ev,mol.nbnd,mol.nkpts*(mol.lsda+1));
        options.ev0 = H.eband;
    else
        info.Eigvals = ev;
        info.rho=rho;
        options.ev0 = ev;
    end
    %}
    if iscryst
        info.Eigvals = cell(nkpts,1);
        startIdx = 1;
        for i = 1:nkpts
            len = nXcols(i);
            info.Eigvals{i} = sort(ev(startIdx : startIdx + len - 1));
            startIdx = startIdx + len;
        end
            options.ev0 = H.eband;
    else
        info.Eigvals = ev;
        info.rho=rho;
        options.ev0 = ev;
    end


    if domag
        Mag = calmag(mol,rho);
    end

    info.Etotvec = Etotvec(1:iterscf);
    info.SCFerrvec = scferr(1:iterscf);
    info.Etot = Etot;
    info.Eentropy = Entropy;
    info.Efree = Etotvec(end) - Tbeta*Entropy;
    info.Eoneelectron = Ekin+Ecor;
    info.Ehart = Ecoul;
    info.Exc = Exc;
    info.Eewald = Eewald;
    info.Efermi = mol.efermi;
    if domag
        info.Mag = Mag;
    end

    timetot = toc(scfstart);
    info.t_scf = timetot; info.t_basis = basis_seconds;
    if options.test_proj
        fprintf('Total projection check time = %.3f s\n',sum(info.t_proj_check(:)));
    end
    fprintf('Etot            = %20.13e\n', Etot);
    fprintf('Entropy         = %20.13e\n', Entropy);
    fprintf('Ekin            = %20.13e\n', Ekin);
    fprintf('Eewald          = %20.13e\n', Eewald);
    fprintf('Ealphat         = %20.13e\n', Ealphat);
    fprintf('Ecor            = %20.13e\n', Ecor);
    fprintf('Ehart           = %20.13e\n', Ecoul);
    fprintf('Exc             = %20.13e\n', Exc);

    if mol.abnd
        %ha2ev = 4.3597447222071e-18/1.602176634e-19;
        %nocc_max = find(occ>eps,1,'last');
        fprintf('Efermi         = %20.13e\n',mol.efermi);
     %   fprintf('HO energy       = %20.13e\n',ev(nocc_max));
    %    fprintf('LO energy       = %20.13e\n',ev(nocc_max+1));
    end

    if force
        fprintf('----------------Forces for atoms----------------\n');
        force = mol.xyzforce;
        for it = 1:numel(mol.alist)
            fprintf('%5s : [%20.13e %20.13e %20.13e]\n',mol.atoms(mol.alist(it)).symbol,...
                force(it,1),force(it,2),force(it,3));
        end
    end

    if domag
        fprintf('----------------Magnetization----------------\n');
        if mol.lsda
            fprintf('Magtot          = %20.13e\n', Mag.totmag);
            fprintf('Magabs         = %20.13e\n', Mag.absmag);
        elseif mol.noncolin
            fprintf('Magabs          = %20.13e\n', Mag.absmag);
            fprintf('Magtot          = [%20.13e %20.13e %20.13e]\n', Mag.mx, Mag.my, Mag.mz);
        end
    end

    fprintf('--------------------------------------\n');
    fprintf('Total time used = %20.3e\n', timetot);
    fprintf('||HX-XD||_F     = %20.3e\n', resfro);

    fprintf('Etot(Ry)        = %20.13e\n', Etot*2);
    fprintf('Entropy(Ry)     = %20.13e\n', Entropy*2);
    fprintf('Eoneelectron(Ry)= %20.13e\n', (Ekin+Ecor)*2);
    fprintf('Ehart(Ry)       = %20.13e\n', Ecoul*2);
    fprintf('Exc(Ry)         = %20.13e\n', Exc*2);
    fprintf('Eewald(Ry)      = %20.13e\n', Eewald*2);

    if iscryst % sort the H.eband and X.psi
        for ik = 1:mol.nkpts
            [H.eband{ik},sort_idx] = sort(H.eband{ik});
            X{ik}.psi = X{ik}.psi(:,sort_idx);
            X{ik}.occ = X{ik}.occ(sort_idx);
        end
    else
        [H.eband,sort_idx] = sort(H.eband);
        X.psi = X.psi(:,sort_idx);
    end

    if iscryst
        final_occs=cellfun(@(v)v.occ(:),X.wavefuncell,'UniformOutput',false);
        info.occ=vertcat(final_occs{:});
    end
    % t_transform_total = t_spw_forward + t_spw_backward;
    fprintf('  │   ├─ Forward Transform (S*Y)     :  %10.4f s  [!!!]\n', t_spw_forward);
    fprintf('  │   ├─ Backward Transform (S''*HX)   :  %10.4f s  [!!!]\n', t_spw_backward);
    info.t_total_wall=toc(driver_start);
    info.profile_b.total_wall_seconds=info.t_total_wall;
end
