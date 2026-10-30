function [total_stats, step_stats, kpt_stats, irrep_stats_kpt] = analyze_diag_profile_k(prof_history)
% -------------------------------------------------------------------------
% 解析 Davidson 求解器的性能探查数据
% 自动兼容标准 SCF (struct 单元) 和 SPW-SCF (cell 单元)
% 支持 K点 (K-Point) 以及嵌套的不可约表示 (Irrep) 维度的独立物理统计
% -------------------------------------------------------------------------

    if ~iscell(prof_history)
        error('输入数据 info.prof_history 必须是 cell 数组。');
    end

    [nscfiter, nk] = size(prof_history);

    fields = {'t_total', 't_hpsi', 't_proj', 't_eig', 't_upd', ...
              'n_hpsi_ops', 'n_restarts', 'dav_iter'};

    % 1. 初始化【总决算】结构体
    total_stats = struct();
    for f = 1:length(fields)
        total_stats.(fields{f}) = 0;
    end
    total_stats.restart_dims = [];

    % 2. 初始化【每步 SCF 的演化】结构体数组
    empty_stat = total_stats;
    step_stats = repmat(empty_stat, nscfiter, 1);
    
    % 3. 初始化【各 K点】结构体数组为 nk x 1 列向量
    kpt_stats = repmat(empty_stat, nk, 1);

    % 4. [修复] 初始化【各 K点的各 Irrep】的 Cell 数组
    % irrep_stats_kpt{ik} 独立存储第 ik 个 K 点的 Irrep array，确保物理隔离
    irrep_stats_kpt = cell(nk, 1);
    for ik = 1:nk
        irrep_stats_kpt{ik} = repmat(empty_stat, 0, 1);
    end

    algo_type = 'Standard Global SCF';
    if ~isempty(prof_history) && iscell(prof_history{1,1})
        algo_type = 'SPW SCF (Irrep-Decoupled)';
    end

    % 开始遍历解析
    for iscf = 1:nscfiter
        for ik = 1:nk
            item = prof_history{iscf, ik};
            
            if isstruct(item)
                items_to_process = {item}; 
            elseif iscell(item)
                items_to_process = item;   
            else
                continue; 
            end

            % --- 遍历并累加最底层的 struct 单元 ---
            for idx = 1:length(items_to_process)
                pd = items_to_process{idx};
                if isempty(pd), continue; end

                % 动态扩容该 K 点的专属 Irrep 数组
                if length(irrep_stats_kpt{ik}) < idx
                    num_padding = idx - length(irrep_stats_kpt{ik});
                    irrep_stats_kpt{ik} = [irrep_stats_kpt{ik}; repmat(empty_stat, num_padding, 1)]; 
                end

                % 累加数值型统计量
                for f = 1:length(fields)
                    fn = fields{f};
                    if isfield(pd, fn)
                        total_stats.(fn) = total_stats.(fn) + pd.(fn);
                        step_stats(iscf).(fn) = step_stats(iscf).(fn) + pd.(fn);
                        kpt_stats(ik).(fn) = kpt_stats(ik).(fn) + pd.(fn);
                        
                        % 累加到独立 K 点的独立 Irrep 账单中
                        irrep_stats_kpt{ik}(idx).(fn) = irrep_stats_kpt{ik}(idx).(fn) + pd.(fn);
                    end
                end

                % 拼接重启维度数组
                if isfield(pd, 'restart_dims') && ~isempty(pd.restart_dims)
                    total_stats.restart_dims = [total_stats.restart_dims, pd.restart_dims];
                    step_stats(iscf).restart_dims = [step_stats(iscf).restart_dims, pd.restart_dims];
                    kpt_stats(ik).restart_dims = [kpt_stats(ik).restart_dims, pd.restart_dims];
                    
                    % 记录独立 K 点特定 Irrep 的重启维度
                    irrep_stats_kpt{ik}(idx).restart_dims = [irrep_stats_kpt{ik}(idx).restart_dims, pd.restart_dims];
                end
            end
        end
    end

    % ---------------------------------------------------------------------
    % 终端格式化输出
    % ---------------------------------------------------------------------
    fprintf('\n========================================================\n');
    fprintf('  Profiling Analysis \n');
    fprintf('  [%s]\n', algo_type);
    fprintf('========================================================\n');
    fprintf('SCF Iterations Evaluated : %d 步\n', nscfiter);
    fprintf('K-Points Evaluated       : %d 个\n', nk);
    fprintf('--------------------------------------------------------\n');
    fprintf('Total Diagonalization Time (t_total) : %10.4f s\n', total_stats.t_total);
    fprintf('  ├─ H*psi Time (t_hpsi)             : %10.4f s\n', total_stats.t_hpsi);
    fprintf('  ├─ Projection Time (t_proj)        : %10.4f s\n', total_stats.t_proj);
    fprintf('  ├─ Diagonalization Time (t_eig)    : %10.4f s\n', total_stats.t_eig);
    fprintf('  └─ Wavefun Update Time (t_upd)     : %10.4f s\n', total_stats.t_upd);
    
    overhead = total_stats.t_total - (total_stats.t_hpsi + total_stats.t_proj + total_stats.t_eig + total_stats.t_upd);
    fprintf('Framework Overhead (t_total - sum)   : %10.4f s\n', overhead);
    fprintf('--------------------------------------------------------\n');
    fprintf('Total Inner Iterations (dav_iter)    : %d 次\n', total_stats.dav_iter);
    fprintf('Total H*psi operations (n_hpsi_ops)  : %d 个单带向量\n', total_stats.n_hpsi_ops);
    fprintf('Total Subspace Restarts (n_restarts) : %d 次强制坍缩\n', total_stats.n_restarts);
    if total_stats.n_restarts > 0
        u_dims = unique(total_stats.restart_dims);
        dim_str = sprintf('%d, ', u_dims);
        fprintf('  └─ 触发 Restart 的整体维度边界 : [%s]\n', dim_str(1:end-2));
    end
    
    % =====================================================================
    % 嵌套切片分析报告：K 点 -> 不可约表示 (Irrep)
    % =====================================================================
    if nk > 0
        fprintf('\n====== Per-K-Point & Irrep Breakdown ======\n');
        for ik = 1:nk
            kstats = kpt_stats(ik);
            if kstats.dav_iter > 0 || kstats.t_total > 0
                fprintf(' [K-Point #%d] Total Evaluation\n', ik);
                fprintf('   ├─ Time  : %7.4f s (H*psi: %.4fs, proj: %.4fs, eig: %.4fs, upd: %.4fs)\n', ...
                    kstats.t_total, kstats.t_hpsi, kstats.t_proj, kstats.t_eig, kstats.t_upd);
                fprintf('   ├─ Ops   : %5d Iters, %5d H*psi ops\n', kstats.dav_iter, kstats.n_hpsi_ops);
                fprintf('   └─ Memory: %5d Restarts', kstats.n_restarts);
                if kstats.n_restarts > 0
                    u_dims = unique(kstats.restart_dims);
                    dim_str = sprintf('%d, ', u_dims);
                    fprintf(' (Hit limits at dim: [%s])\n', dim_str(1:end-2));
                else
                    fprintf(' (No memory limits hit)\n');
                end
                
                % 打印该 K 点下的 Irrep 分布
                curr_irrep_stats = irrep_stats_kpt{ik};
                if length(curr_irrep_stats) > 1
                    fprintf('   --- Irrep Sub-Blocks for K-Point #%d ---\n', ik);
                    for idx = 1:length(curr_irrep_stats)
                        istats = curr_irrep_stats(idx);
                        if istats.dav_iter > 0 || istats.t_total > 0
                            fprintf('      [Irrep #%d] Time: %6.4fs | Iters: %4d | H*psi: %4d', ...
                                idx, istats.t_total, istats.dav_iter, istats.n_hpsi_ops);
                            if istats.n_restarts > 0
                                u_dims = unique(istats.restart_dims);
                                dim_str = sprintf('%d, ', u_dims);
                                fprintf(' | Restarts: %d (dim: [%s])\n', istats.n_restarts, dim_str(1:end-2));
                            else
                                fprintf('\n');
                            end
                        end
                    end
                end
                fprintf(' ------------------------------------------------------\n');
            end
        end
    end
    fprintf('\n');
end