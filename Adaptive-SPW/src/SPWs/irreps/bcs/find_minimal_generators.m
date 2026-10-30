function [gen_cell, relations] = find_minimal_generators(R_cell)
% 输入: R_cell - 包含 3x3 矩阵的 cell 数组
% 输出: 
%   gen_cell - 最小生成元 cell (gen_cell{1} 为单位矩阵)
%   relations - 1xN 的 cell，记录每个矩阵的生成序列（除单位元外不含1）

    N = numel(R_cell);
    tol = 1e-6;
    
    % 预计算指纹以加速匹配
    all_traces = cellfun(@(x) trace(x), R_cell);
    all_dets = cellfun(@(x) det(x), R_cell);
    
    % --- 1. 确定单位矩阵并设为第一个生成元 ---
    is_identity = (abs(all_traces - 3) < tol) & (abs(all_dets - 1) < tol);
    id_idx = find(is_identity, 1);
    if isempty(id_idx)
        error('输入集合中未找到单位矩阵。');
    end
    
    % 初始化生成元集
    gen_cell = {R_cell{id_idx}}; % 第一个始终是单位矩阵
    
    % 初始化全集的生成关系
    relations = cell(N, 1);
    relations{id_idx} = 1; % 只有单位矩阵自身的关系保留 1
    
    % 记录当前已生成的矩阵索引
    known_indices = id_idx;

    % --- 2. 贪心搜索新的生成元 ---
    while numel(known_indices) < N
        missing = setdiff(1:N, known_indices);
        if isempty(missing), break; end
        
        % 发现一个新的非平凡生成元
        new_gen_idx_in_R = missing(1);
        gen_cell{end+1} = R_cell{new_gen_idx_in_R};
        
        current_gen_num = numel(gen_cell);
        % 新生成元本身的关系直接设为其编号 (例如 2, 3...)
        relations{new_gen_idx_in_R} = current_gen_num; 
        
        % 更新闭包
        new_this_round = new_gen_idx_in_R;
        while ~isempty(new_this_round)
            next_round = [];
            % 遍历这一轮新加入的矩阵
            for i = new_this_round(:).'
                % 遍历所有“非单位元”生成元 (从 2 开始)
                for g = 2:current_gen_num
                    % 计算乘法
                    test_mat = R_cell{i} * gen_cell{g};
                    
                    % 快速指纹匹配
                    t_tr = trace(test_mat);
                    t_det = det(test_mat);
                    candidates = find(abs(all_traces - t_tr) < tol & abs(all_dets - t_det) < tol);
                    
                    found_idx = [];
                    for k = candidates(:).'
                        if norm(R_cell{k} - test_mat, 'fro') < tol
                            found_idx = k;
                            break;
                        end
                    end
                    
                    % 如果找到了一个尚未记录关系的矩阵
                    if ~isempty(found_idx) && isempty(relations{found_idx})
                        % 核心逻辑：如果父节点是单位元([1])，新节点关系直接是 [g]
                        % 否则，新节点关系是 [父节点关系, g]
                        if isequal(relations{i}, 1)
                            relations{found_idx} = g;
                        else
                            relations{found_idx} = [relations{i}, g];
                        end
                        next_round(end+1) = found_idx;
                    end
                end
            end
            % 更新索引集
            known_indices = unique([known_indices, next_round, new_this_round]);
            new_this_round = unique(next_round);
        end
    end
    gen_cell = gen_cell';
end