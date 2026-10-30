function [X, e, LVEC, RVEC] = cgdiagg_qe_matlab(H, X, prec, tol, maxter, btype)
% -------------------------------------------------------------------------
% 完整复刻 Quantum ESPRESSO (ccgdiagg / rcgdiagg) 的 Band-by-band CG 对角化算法
% 专为重载的 Wavefun 和 Ham 类设计
% -------------------------------------------------------------------------

ncol = ncols(X);                %% [重载: ncols.m] 获取带数

if nargin < 6 || isempty(btype)
    btype = ones(ncol, 1);
end

empty_ethr = max(tol * 5.0, 1e-5);
e = zeros(ncol, 1);
LVEC = zeros(maxter, ncol);
RVEC = zeros(maxter, ncol);
avg_iter = 0;

% 逐条带 (Band-by-band) 进行计算
for m = 1:ncol
    
    if btype(m) == 1
        ethr_m = tol;
    else
        ethr_m = empty_ethr;
    end
    
    % 取出第 m 条带
    psi_m = X(:, m);            %% [重载: subsref.m]
    
    % 与已收敛的低能态正交化
    if m > 1
        psi_prev = X(:, 1:m-1);                  %% [重载: subsref.m]
        lagrange = psi_prev' * psi_m;            %% [重载: ctranspose.m, mtimes.m]
        psi_m = psi_m - psi_prev * lagrange;     %% [重载: mtimes.m, minus.m]
    end
    
    % 归一化初始波函数
    psi_norm = norm(psi_m);     %% [重载: norm.m]
    psi_m = psi_m / psi_norm;   %% [重载: mrdivide.m]
    
    % 计算初始梯度与本征值 (hpsi = H|psi>)
    hpsi_m = H * psi_m;         %% [重载: mtimes.m] 计算 Ham * Wavefun
    e(m) = real(psi_m' * hpsi_m); %% [重载: ctranspose.m, mtimes.m]
    
    % ---------------------------------------------------------------------
    % 单波函数内层迭代
    % ---------------------------------------------------------------------
    for iter = 1:maxter
        
        % 残差向量 |R> = H|psi> - e|psi>
        R = hpsi_m - psi_m * e(m);   %% [重载: mtimes.m, minus.m]
        resnrm = norm(R);            %% [重载: norm.m]
        
        RVEC(iter, m) = resnrm;
        LVEC(iter, m) = e(m);
        
        % 能量/残差收敛判定
        if resnrm < ethr_m
            break;
        end
        
        % 施加预条件子 P |R>
        g = prec .* R;               %% [重载: times.m]
        
        % 将梯度与低能态正交化
        if m > 1
            lagrange = psi_prev' * g;        %% [重载: ctranspose.m, mtimes.m]
            g = g - psi_prev * lagrange;     %% [重载: mtimes.m, minus.m]
        end
        
        % Polak-Ribiere 公式更新共轭方向
        gg = real(R' * g);                   %% [重载: ctranspose.m, mtimes.m]
        
        if iter == 1
            cg = g;
            gg0 = gg;
        else
            gg1 = real(R_old' * g);          %% [重载: ctranspose.m, mtimes.m]
            gamma = max(0, (gg - gg1) / gg0);
            gg0 = gg;
            cg = g + cg * gamma;             %% [重载: mtimes.m, plus.m]
        end
        R_old = R;
        
        % 确保共轭方向 |cg> 与当前态 |psi_m> 正交
        cg_proj = psi_m' * cg;               %% [重载: ctranspose.m, mtimes.m]
        cg = cg - psi_m * cg_proj;           %% [重载: mtimes.m, minus.m]
        
        cg0 = norm(cg);                      %% [重载: norm.m]
        cg = cg / cg0;                       %% [重载: mrdivide.m]
        
        % |hcg> = H|cg>
        hcg = H * cg;                        %% [重载: mtimes.m]
        
        % 2x2 Rayleigh-Ritz 极小化: <y(t)| H |y(t)>
        a0 = 2.0 * real(psi_m' * hcg);       %% [重载: ctranspose.m, mtimes.m]
        b0 = real(cg' * hcg);                %% [重载: ctranspose.m, mtimes.m]
        e0 = e(m);
        
        theta = 0.5 * atan(a0 / (e0 - b0));
        cost = cos(theta);
        sint = sin(theta);
        
        cos2t = cos(2*theta);
        sin2t = sin(2*theta);
        
        es1 = 0.5 * (  (e0 - b0)*cos2t + a0*sin2t + e0 + b0 );
        es2 = 0.5 * ( -(e0 - b0)*cos2t - a0*sin2t + e0 + b0 );
        
        % 选择能量极小解
        if es2 < es1
            theta = theta + 0.5 * pi;
            cost = cos(theta);
            sint = sin(theta);
            e(m) = es2;
        else
            e(m) = es1;
        end
        
        % 更新波函数及其梯度
        psi_m  = psi_m * cost + cg * sint;   %% [重载: mtimes.m, plus.m]
        hpsi_m = hpsi_m * cost + hcg * sint; %% [重载: mtimes.m, plus.m]
        
    end
    
    avg_iter = avg_iter + iter;
    
    % 将收敛的波函数写回总类中
    X(:, m) = psi_m;                    %% [重载: subsasgn.m]
    
    % ---------------------------------------------------------------------
    % QE 的能级重排逻辑 (Reorder Eigenvalues)
    % ---------------------------------------------------------------------
    if m > 1 && e(m) < e(m-1) - 2.0 * ethr_m
        e0_val = e(m);
        ppsi_val = X(:, m);             %% [重载: subsref.m]
        
        idx = m;
        while idx > 1 && e0_val < e(idx-1)
            e(idx) = e(idx-1);
            X(:, idx) = X(:, idx-1);    %% [重载: subsasgn.m, subsref.m]
            idx = idx - 1;
        end
        e(idx) = e0_val;
        X(:, idx) = ppsi_val;           %% [重载: subsasgn.m]
    end
    
end

avg_iter = avg_iter / ncol;
fprintf('cgiter = %2d \n', round(avg_iter));

end