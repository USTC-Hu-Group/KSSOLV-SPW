function [X, e, LVEC, RVEC, prof_data] = cgdiagg_qe_matlab_profile(H, X, prec, tol, maxter, btype)
% -------------------------------------------------------------------------
% 带 Profiler 的 Band-by-band CG 对角化算法
% 完美兼容 analyze_davidson_profile 的解析格式
% -------------------------------------------------------------------------

t_total_start = tic;

% ==== [探查器: 初始化] ====
prof_data = struct('t_total', 0, 't_hpsi', 0, 't_proj', 0, 't_eig', 0, ...
                   't_upd', 0, 'n_hpsi_ops', 0, 'n_restarts', 0, ...
                   'restart_dims', [], 'dav_iter', 0);
% ==========================

ncol = ncols(X);

if nargin < 6 || isempty(btype)
    btype = ones(ncol, 1);
end

empty_ethr = max(tol * 5.0, 1e-5);
e = zeros(ncol, 1);
LVEC = zeros(maxter, ncol);
RVEC = zeros(maxter, ncol);
avg_iter = 0;

for m = 1:ncol
    if btype(m) == 1
        ethr_m = tol;
    else
        ethr_m = empty_ethr;
    end
    
    % ==== [探查器: 初始投影与正交化] ====
    t0 = tic;
    psi_m = X(:, m);
    if m > 1
        psi_prev = X(:, 1:m-1);
        lagrange = psi_prev' * psi_m;
        psi_m = psi_m - psi_prev * lagrange;
    end
    psi_norm = norm(psi_m);
    psi_m = psi_m / psi_norm;
    prof_data.t_proj = prof_data.t_proj + toc(t0);
    
    % ==== [探查器: H*psi 作用] ====
    t0 = tic;
    hpsi_m = H * psi_m;
    prof_data.t_hpsi = prof_data.t_hpsi + toc(t0);
    prof_data.n_hpsi_ops = prof_data.n_hpsi_ops + 1;
    
    % ==== [探查器: 初始能量投影] ====
    t0 = tic;
    e(m) = real(psi_m' * hpsi_m);
    prof_data.t_proj = prof_data.t_proj + toc(t0);
    
    for iter = 1:maxter
        
        % ==== [探查器: 残差更新] ====
        t0 = tic;
        R = hpsi_m - psi_m * e(m);
        resnrm = norm(R);
        prof_data.t_upd = prof_data.t_upd + toc(t0);
        
        RVEC(iter, m) = resnrm;
        LVEC(iter, m) = e(m);
        
        if resnrm < ethr_m
            break;
        end
        
        % ==== [探查器: 预条件与 CG 方向更新] ====
        t0 = tic;
        g = prec .* R;
        if m > 1
            lagrange = psi_prev' * g;
            g = g - psi_prev * lagrange;
        end
        gg = real(R' * g);
        if iter == 1
            cg = g;
            gg0 = gg;
        else
            gg1 = real(R_old' * g);
            gamma = max(0, (gg - gg1) / gg0);
            gg0 = gg;
            cg = g + cg * gamma;
        end
        R_old = R;
        cg_proj = psi_m' * cg;
        cg = cg - psi_m * cg_proj;
        cg0 = norm(cg);
        cg = cg / cg0;
        prof_data.t_upd = prof_data.t_upd + toc(t0);
        
        % ==== [探查器: H*cg 作用] ====
        t0 = tic;
        hcg = H * cg;
        prof_data.t_hpsi = prof_data.t_hpsi + toc(t0);
        prof_data.n_hpsi_ops = prof_data.n_hpsi_ops + 1;
        
        % ==== [探查器: 2x2 极小化投影] ====
        t0 = tic;
        a0 = 2.0 * real(psi_m' * hcg);
        b0 = real(cg' * hcg);
        prof_data.t_proj = prof_data.t_proj + toc(t0);
        
        % ==== [探查器: 2x2 对角化求解] ====
        t0 = tic;
        e0 = e(m);
        theta = 0.5 * atan(a0 / (e0 - b0));
        cost = cos(theta);
        sint = sin(theta);
        cos2t = cos(2*theta);
        sin2t = sin(2*theta);
        es1 = 0.5 * (  (e0 - b0)*cos2t + a0*sin2t + e0 + b0 );
        es2 = 0.5 * ( -(e0 - b0)*cos2t - a0*sin2t + e0 + b0 );
        if es2 < es1
            theta = theta + 0.5 * pi;
            cost = cos(theta);
            sint = sin(theta);
            e(m) = es2;
        else
            e(m) = es1;
        end
        prof_data.t_eig = prof_data.t_eig + toc(t0);
        
        % ==== [探查器: 波函数及梯度更新] ====
        t0 = tic;
        psi_m  = psi_m * cost + cg * sint;
        hpsi_m = hpsi_m * cost + hcg * sint;
        prof_data.t_upd = prof_data.t_upd + toc(t0);
    end
    
    avg_iter = avg_iter + iter;
    prof_data.dav_iter = prof_data.dav_iter + iter;
    
    % ==== [探查器: 保存结果及能级排序] ====
    t0 = tic;
    X(:, m) = psi_m;
    if m > 1 && e(m) < e(m-1) - 2.0 * ethr_m
        e0_val = e(m);
        ppsi_val = X(:, m);
        idx = m;
        while idx > 1 && e0_val < e(idx-1)
            e(idx) = e(idx-1);
            X(:, idx) = X(:, idx-1);
            idx = idx - 1;
        end
        e(idx) = e0_val;
        X(:, idx) = ppsi_val;
    end
    prof_data.t_upd = prof_data.t_upd + toc(t0);
end

avg_iter = avg_iter / ncol;
fprintf('cgiter = %2d \n', round(avg_iter));

prof_data.t_total = toc(t_total_start);
end