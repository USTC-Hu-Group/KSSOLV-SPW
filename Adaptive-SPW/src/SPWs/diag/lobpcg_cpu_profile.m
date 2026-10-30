function [X,lambda,LVEC,RVEC,prof_data] = lobpcg_cpu_profile(H, X0, prec, tol, maxit, verbose)
% -------------------------------------------------------------------------
% 带 Profiler 的 LOBPCG 对角化算法
% 完美兼容 analyze_davidson_profile 的解析格式
% 已根据要求移除 Lock 收敛部分，简化求解逻辑
% -------------------------------------------------------------------------

t_total_start = tic;

% ==== [探查器: 初始化] ====
prof_data = struct('t_total', 0, 't_hpsi', 0, 't_proj', 0, 't_eig', 0, ...
                   't_upd', 0, 'n_hpsi_ops', 0, 'n_restarts', 0, ...
                   'restart_dims', [], 'dav_iter', 0);
% ==========================

if nargin < 6
    verbose = 0;
end

X      = [];
lambda = [];
LVEC   = [];
RVEC   = [];

% disp(tol)
ncol = ncols(X0);
if (ncol <=0)
   fprintf('lobpcg requires at least one initial wave function!\n');
   return;
end

% ==== [探查器: 初始正交化] ====
t0 = tic;
% try
%     X = X0/chol(X0'*X0);
% catch
%     [X,~] = qr(X0,0);
% end
[X,~] = qr(X0,0);
clear X0;
prof_data.t_proj = prof_data.t_proj + toc(t0);

% ==== [探查器: 初始 H*X] ====
t0 = tic;
HX = H*X;
prof_data.t_hpsi = prof_data.t_hpsi + toc(t0);
prof_data.n_hpsi_ops = prof_data.n_hpsi_ops + ncol;

P  = []; 
HP = []; 
nconv = 0;
iter = 1;
resnrm = ones(ncol,1);

while (iter <= maxit && nconv < ncol)
  
  % ==== [探查器: 投影构建 S] ====
  t0 = tic;
  S_mat = X'*HX;
  prof_data.t_proj = prof_data.t_proj + toc(t0);
  
  % ==== [探查器: 粗本征值求解] ====
  t0 = tic;
  lambda = eig(S_mat);
  lambda = sort(real(lambda)); 
  prof_data.t_eig = prof_data.t_eig + toc(t0);
  
  % ==== [探查器: 残差与收敛性判定] ====
  t0 = tic;
  R = HX - X*S_mat;
  for j = 1:ncol
     resnrm(j) = norm(R(:,j));
  end
  iconv = find(abs(resnrm)<=tol);
  nconv = length(iconv);
  prof_data.t_upd = prof_data.t_upd + toc(t0);
  
  if (nconv >= ncol) 
     break; 
  end 
  
  LVEC(iter,1:ncol) = lambda.';
  RVEC(iter,1:ncol) = abs(resnrm)';
  
  % ==== [探查器: 预条件] ====
  t0 = tic;
  W = R; 
  for j = 1:ncol
     W(:,j) = prec.*R(:,j);
  end
  prof_data.t_upd = prof_data.t_upd + toc(t0);
   
  % -------------------------------------------------------------
  % (已移除所有 nlock > 0 锁定逻辑，始终执行全量 LOBPCG 更新)
  % -------------------------------------------------------------
  
  % ==== [探查器: 预条件方向上的 H*W] ====
  t0 = tic;
  HW = H*W;
  prof_data.t_hpsi = prof_data.t_hpsi + toc(t0);
  prof_data.n_hpsi_ops = prof_data.n_hpsi_ops + ncol;
  
  % ==== [探查器: 子空间投影] ====
  t0 = tic;
  %{
  C  = W'*W; C = (C+C')/2;
  R_chol  = chol(C);
  W  = W/R_chol;  
  HW = HW/R_chol; 
  %}
  [W, R_qr] = qr(W, 0);  % W 直接变成正交基
  HW = HW / R_qr;

  Q  = [X W];
  HQ = [HX HW];
  if (iter > 1)
     Q  = [Q P];
     HQ = [HQ HP];
  end 
  
  T = Q'*(HQ); T = (T+T')/2;
  G = Q'*Q; G = (G+G')/2;
  condG = cond(G);
  prof_data.t_proj = prof_data.t_proj + toc(t0);

  if (condG > 1.0e12) 
     fprintf('cond(G) = %11.3e\n', condG);
     break;
  end
  
  % ==== [探查器: 稠密广义本征值求解] ====
  t0 = tic;
  [S_eig,D_eig] = eig(T, G,'chol');
  [~,id]= sort(real(diag(D_eig)));
  U = S_eig(:,id(1:ncol));
  prof_data.t_eig = prof_data.t_eig + toc(t0);
  
  % ==== [探查器: 波函数、方向与历史向量更新] ====
  t0 = tic;
  X = Q*U;
  HX = HQ*U; 
  if (iter > 1)
     set2 = ncol+1:2*ncol;
     set3 = 2*ncol+1:3*ncol; 
     P  = W*U(set2,:)  + P*U(set3,:);
     HP = HW*U(set2,:) + HP*U(set3,:);
    %{ 
     C = P'*P;
     C = (C + C')/2;
     R_chol = chol(C);
     P = P/R_chol;
     HP = HP/R_chol;
    %}
     [P, R_qr] = qr(P, 0);
     HP = HP / R_qr;     
  else
     P  = W;
     HP = HW;
  end
  prof_data.t_upd = prof_data.t_upd + toc(t0);
  
  iter = iter + 1;
end

prof_data.dav_iter = iter - 1;
fprintf('cgiter = %2d \n',iter - 1);

% ==== [探查器: 最终的投影与整理] ====
t0 = tic;
% S_mat = X'*HX; 
% S_mat = diag(real(diag(S_mat)));
prof_data.t_proj = prof_data.t_proj + toc(t0);

t0 = tic;
% [Q_eig,D_eig] = eig(S_mat);
% [lambda,id] = sort(real(diag(D_eig)));
prof_data.t_eig = prof_data.t_eig + toc(t0);

t0 = tic;
% X = X*Q_eig(:,id);
prof_data.t_upd = prof_data.t_upd + toc(t0);

prof_data.t_total = toc(t_total_start);

end