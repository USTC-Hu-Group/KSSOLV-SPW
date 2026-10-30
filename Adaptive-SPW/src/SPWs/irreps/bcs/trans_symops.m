function Xtc_transform = trans_symops(Xtc, P, p)
    % Xtc: 输入的 4*4 对称操作 cell 数组
    % P: 3*3 转换矩阵 (新基矢在旧基下的表示)
    % p: 3*1 原点平移向量 (新原点在旧坐标系下的坐标)

    % --- 1. 定义坐标变换的增广矩阵 M ---
    % 这里的逻辑遵循：X_old = P * X_new + p
    if size(p,1) < 3
        p = p.';
    end
    M = [P, p; 0, 0, 0, 1];
    invM = inv(M);

    % --- 2. 执行相似变换：D' = M^-1 * D * M ---
    % 这一步同时完成了基底变换和原点平移
    Xtc_transform = cellfun(@(D) invM * D * M, Xtc, 'UniformOutput', false);

    % --- 3. 数值过滤与去重 (核心修改) ---
    Xtc_transform = filter_rot_trans(Xtc_transform);
end

function sym_out = filter_rot_trans(sym_input)
    % 容差设定
    tol = 1e-5;

    % 提取并清理旋转矩阵与平移向量
    cleaned_ops = cell(size(sym_input));
    for i = 1:length(sym_input)
        R = round(sym_input{i}(1:3, 1:3)); % 旋转部分必须是整数
        t = sym_input{i}(1:3, 4);
        
        % 平移部分取模 1，并处理浮点数边界问题
        t = mod(t, 1);
        t(abs(t) < tol) = 0;          % 处理接近 0 的数
        t(abs(t - 1) < tol) = 0;      % 处理接近 1 的数 (1.000 -> 0)
        
        cleaned_ops{i} = [R, t; 0, 0, 0, 1];
    end

    % --- 4. 去重处理 (处理 Supercell 重复问题) ---
    % 将 4*4 矩阵拉直为 1*16 向量以便比较
    num_ops = length(cleaned_ops);
    flat_ops = zeros(num_ops, 16);
    for i = 1:num_ops
        flat_ops(i, :) = reshape(cleaned_ops{i}, 1, 16);
    end

    % 使用 unique 寻找唯一行
    % 'rows' 按行比较，'stable' 保持原有顺序
    [~, ia, ~] = unique(round(flat_ops, 6), 'rows', 'stable');
    
    sym_out = cleaned_ops(ia);
end
%{ 
function Xtc_transform = trans_symops(Xtc,P,p)
% This transform the rotation and translation 4*4 matrix 
% form Conventional setting in Supercell to conventional Primitive cell.
% Although the origin shift exists, this code do not change the origin. 
Xtc_rot = cellfun(@(x) round(inv(P)*x(1:3,1:3)*P),Xtc(:,1),'UniformOutput',false);

Xtc_trans_mat = cell2mat(cellfun(@(x) transpose(inv(P)*x(1:3,4)),Xtc(:,1),'UniformOutput',false));
Xtc_trans_mat = round(Xtc_trans_mat, 4);
Xtc_trans_mat = mod(Xtc_trans_mat,1);
Xtc_trans = mat2cell(Xtc_trans_mat,ones(1,size(Xtc_trans_mat,1)),size(Xtc_trans_mat,2));

Xtc_transform = cellfun(@(A,B) [A,B';0,0,0,1],Xtc_rot,Xtc_trans,'UniformOutput',false);

translationp = [eye(3),p;0,0,0,1];
Xtc_transform = cellfun(@(x) inv(translationp)*x*translationp,Xtc_transform,'UniformOutput',false);
Xtc_transform = filter_rot_trans(Xtc_transform);
end

function sym_out = filter_rot_trans(sym_input)

sym_out_rot = cellfun(@(x) round(x(1:3,1:3)),sym_input,'UniformOutput',false);
sym_out_trans = cellfun(@(x) mod(x(1:3,4),1),sym_input,'UniformOutput',false);
sym_out_trans =  cellfun(@(x) (x .* (x >= 1e-3)), sym_out_trans, 'UniformOutput', false);
sym_out = cellfun(@(A,B) [A,B;0,0,0,1],sym_out_rot,sym_out_trans,'UniformOutput',false);

end
%}