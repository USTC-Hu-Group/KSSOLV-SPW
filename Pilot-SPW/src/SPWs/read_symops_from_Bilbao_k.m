function [Xgc,Xtc_k,Xrep] = read_symops_from_Bilbao_k(idx,kpt)
% [Xgc,Xtc,Xrep] = read_symops_from_Bilbao(idx)
% The input parameter idx is the number of the space group of the crystal.
% This function generates the symmetry operations form the IRREPs file in Bilbao. 
% The Xgc, Xtc are the generators and the full operators of the 
% little group. 
% Notice that for the translation part, I perform mod(1), line30 so the translation 
% vectors maybe different but physically equal to Bilbao.
% Xtc also contains the relation/path between opeartors and generators.
% Because the 4*4 format gives a direct way to compute sym_ops
% multiplication, I adapted the [Rotmat(3*3),transvec(3*1);0,0,0,1] format.
% The Xrep contains the Representation matrix of each Irrep and operator,
% which will be used in projection in SPWs method.
%----------------------------<Warning>-------------------------------%
% You should first transform the input structure (crystal) to standard
% setting so that the sym_ops can match. Use the link below:
%        https://cryst.ehu.es/cryst/cif2standard.html
%---------------------------------------------------------------------%

% created by Liangyu Wang, 2025, 
% University of Science and Technology of China

kpt(abs(kpt)< 1e-5) = 0;
fprintf('Symmetry Information: spgidx = %03d, kpt = %s\n',idx,mat2str(kpt,3));
filepath = transform_filename(idx,kpt);

% filepath = sprintf('./IRREPs from BCS/idx%d_[0,0,0].dat', idx);
fprintf('    Start reading <Sym_Ops> from Bilbao.\n')
[~, X_tot_k] = gen_irrep_rot_mat(filepath);

Xtc_k = cellfun(@(A,B) [A, B;0,0,0,1], X_tot_k(:,1), X_tot_k(:,2), 'UniformOutput', false);

% nsym_k = size(Xtc_k,1);
[~, genrelation] = find_minimal_generators(X_tot_k(:,1));

Xtc_k(:,2) = genrelation;
idx_gen = cellfun(@(x) isscalar(x), Xtc_k(:,2));
Xgc = Xtc_k(idx_gen,1);

fprintf('    Start reading <Irreps> from Bilbao.\n')
Xrep = process_irrep_file(filepath);

fprintf('    Number of generator %d, Number of Sym_ops_k %02d.\n',size(Xgc,1),size(Xtc_k,1));
fprintf('    Number of Irrep %02d.\n',size(Xrep,1));
end

function filepath = transform_filename(idx,kpt)
% fprintf('The Space Group Number is %d.\n',idx)
tolk = 1e-3;
k_strs = strings(1,3);
for kidx = 1:3
    k_frac = kpt(kidx);
    if abs(k_frac) < tolk
        k_strs(kidx) = "0";
    else
        [N, D] = rat(k_frac,tolk);
        if D == 1
            k_strs(kidx) = sprintf('%d',N);
        else
            k_strs(kidx) = sprintf('%d-%d',N,D);
        end
    end
end
k_path = join(k_strs,'_');
filename = sprintf('spg_%03d_k_%s.dat',idx,k_path);

% folder of this function
[folder, ~, ~] = fileparts(mfilename('fullpath'));

% filepath = fullfile(folder, 'IRREPs from BCS', sprintf('idx%d_[0,0,0].dat', idx));

filepath = fullfile(folder, 'IRREPs from BCS',filename);

end


function [X_gen, X_tot] = gen_irrep_rot_mat(filepath)
    % 解析给定文件，提取生成元矩阵和向量，以及小群矩阵和向量
    % 参数:
    %   filepath (string): 文件路径
    % 输出:
    %   X_gen_mat: 生成元矩阵的单元数组
    %   X_gen_vec: 生成元向量的单元数组
    %   X_tot_mat: 小群矩阵的单元数组
    %   X_tot_vec: 小群向量的单元数组
    
    % 打开文件并读取内容
    fileID = fopen(filepath, 'r');
    lines = textscan(fileID, '%s', 'Delimiter', '\n');
    fclose(fileID);
    lines = lines{1}; % 提取行数据为 cell 数组

    % 定义正则表达式
    pattern_generators = 'Number of generators\s*:\s*(\d+)';
    pattern_little_group = 'The little group of the k-vector has the following\s+(\d+)';
    % pattern_total_gamma = 'Number of elements\s*:\s*(\d+)';
    % 初始化变量
    generators_number = [];
    little_group_number = [];
    % total_gamma_number = []; 
    % 初始化结果



    % 遍历文件内容
    for i = 1:length(lines)
        line = lines{i};

        % 匹配生成元数据
        gen_match = regexp(line, pattern_generators, 'tokens');
        if ~isempty(gen_match)
            generators_number = str2double(gen_match{1}{1});
            X_gen_mat = cell(generators_number,1);
            X_gen_vec = cell(generators_number,1);
            idx1 = strsplit(strtrim(lines{i + 2}));
            cols = ceil(generators_number / length(idx1));
            istart = i + 2;
            iend = istart + 5 * cols - 1;
            data = lines(istart:iend);
            clean_data = data(~cellfun('isempty', strtrim(data)));
            result = cell(1, 4);
            for start = 1:4:length(clean_data)
                for j = 1:4
                    if start + j - 1 <= length(clean_data)
                        result{j} = [result{j}, ' ', clean_data{start + j - 1}];
                    end
                end
            end
            data0 = cellfun(@(x) strtrim(x), result, 'UniformOutput', false);
            indexes = strsplit(data0{1});
            nsym = length(indexes);
            matrix_data = data0(2:end);

            for sym_idx = 1:nsym
                matrix = [];
                for row = 1:length(matrix_data)
                    elements = strsplit(matrix_data{row});
                    start_idx = (sym_idx - 1) * 4 + 1;
                    end_idx = start_idx + 3;
                    matrix_row = elements(start_idx:end_idx);
                    matrix_row = cellfun(@(x) eval(x), matrix_row);
                    matrix = [matrix; matrix_row];
                end
                X_gen_mat{sym_idx} = matrix(:, 1:3);
                X_gen_vec{sym_idx} = matrix(:, 4);
            end
        end
        
        % 匹配gamma数据
        %{
        gen_match = regexp(line, pattern_total_gamma, 'tokens');
        if ~isempty(gen_match)
            generators_number0 = str2double(gen_match{1}{1});
            X_gen_mat0 = cell(generators_number0,1);
            X_gen_vec0 = cell(generators_number0,1);
            idx1 = strsplit(strtrim(lines{i + 2}));
            cols = ceil(generators_number0 / length(idx1));
            istart = i + 2;
            iend = istart + 5 * cols - 1;
            data = lines(istart:iend);
            clean_data = data(~cellfun('isempty', strtrim(data)));
            result = cell(1, 4);
            for start = 1:4:length(clean_data)
                for j = 1:4
                    if start + j - 1 <= length(clean_data)
                        result{j} = [result{j}, ' ', clean_data{start + j - 1}];
                    end
                end
            end
            data0 = cellfun(@(x) strtrim(x), result, 'UniformOutput', false);
            indexes = strsplit(data0{1});
            nsym = length(indexes);
            matrix_data = data0(2:end);

            for sym_idx = 1:nsym
                matrix = [];
                for row = 1:length(matrix_data)
                    elements = strsplit(matrix_data{row});
                    start_idx = (sym_idx - 1) * 4 + 1;
                    end_idx = start_idx + 3;
                    matrix_row = elements(start_idx:end_idx);
                    matrix_row = cellfun(@(x) eval(x), matrix_row);
                    matrix = [matrix; matrix_row];
                end
                X_gen_mat0{sym_idx} = matrix(:, 1:3);
                X_gen_vec0{sym_idx} = matrix(:, 4);
            end
        end
        %}
        % 匹配小群数据
        little_group_match = regexp(line, pattern_little_group, 'tokens');
        if ~isempty(little_group_match)
            little_group_number = str2double(little_group_match{1}{1});
            X_tot_mat = cell(little_group_number,1);
            X_tot_vec = cell(little_group_number,1);
            idx1 = strsplit(strtrim(lines{i + 3}));
            cols = ceil(little_group_number / length(idx1));
            istart = i + 3;
            iend = istart + 5 * cols - 1;
            data = lines(istart:iend);
            clean_data = data(~cellfun('isempty', strtrim(data)));
            result = cell(1, 4);
            for start = 1:4:length(clean_data)
                for j = 1:4
                    if start + j - 1 <= length(clean_data)
                        result{j} = [result{j}, ' ', clean_data{start + j - 1}];
                    end
                end
            end
            data0 = cellfun(@(x) strtrim(x), result, 'UniformOutput', false);
            indexes = strsplit(data0{1});
            nsym = length(indexes);
            matrix_data = data0(2:end);

            for sym_idx = 1:nsym
                matrix = [];
                for row = 1:length(matrix_data)
                    elements = strsplit(matrix_data{row});
                    start_idx = (sym_idx - 1) * 4 + 1;
                    end_idx = start_idx + 3;
                    matrix_row = elements(start_idx:end_idx);
                    matrix_row = cellfun(@(x) eval(x), matrix_row);
                    matrix = [matrix; matrix_row];
                end
                X_tot_mat{sym_idx} = matrix(:, 1:3);
                X_tot_vec{sym_idx} = matrix(:, 4);
            end
        end
    end
    X_gen = [X_gen_mat,X_gen_vec];
    X_tot = [X_tot_mat,X_tot_vec];
    % X_tot_gamma = [X_gen_mat0,X_gen_vec0];
end

%{
function results = generate_matrix_group_with_paths_shift(generators, max_size)
    if nargin < 2
        max_size = 48;
    end

    group = containers.Map('KeyType', 'char', 'ValueType', 'any');
    queue = {{eye(3), []}};  % 队列，元素是 {matrix, path}
    results = cell(max_size, 2);  % 初始化结果为 max_size x 2 的 cell 数组
    result_index = 1;  % 用来跟踪结果的当前索引

    % 查找生成元中是否存在 -eye(3)
    neg_eye = -eye(3);
    neg_eye_index = [];
    for i = 1:length(generators)
        if norm(generators{i} - neg_eye, 'fro') < 1e-10
            neg_eye_index = i;
            break;
        end
    end

    while ~isempty(queue) && length(group) < max_size
        current_item = queue{1};
        queue(1) = [];

        current_matrix = current_item{1};
        path = current_item{2};

        matrix_str = mat2str(current_matrix, 10); % 保留10位小数，避免浮点误差

        if ~isKey(group, matrix_str)
            group(matrix_str) = 1;
            results{result_index, 1} = current_matrix;
            results{result_index, 2} = path;
            result_index = result_index + 1;

            for i = 1:length(generators)
                new_matrix = current_matrix * generators{i};
                new_path = [path, i];
                queue{end+1} = {new_matrix, new_path};
            end
        end
    end

    % 如果存在 -eye(3) 生成元，调整路径顺序
    if ~isempty(neg_eye_index)
        for i = 1:result_index-1  % 仅调整已填充的部分
            path = results{i, 2};
            if any(path == neg_eye_index)
                % 把 neg_eye_index 移到路径最前面，其他顺序不变
                new_path = [neg_eye_index, path(path ~= neg_eye_index)];
                results{i, 2} = new_path;
            end
        end
    end

    % 仅保留已填充的部分
    results = results(1:result_index-1, :);
    results{1,2} = 1;
end
%}
function X = process_irrep_file(filepath)
    % 读取文件所有行
    fid = fopen(filepath, 'r');
    if fid == -1
        error('无法打开文件: %s', filepath);
    end
    lines = textscan(fid, '%s', 'Delimiter', '\n');
    fclose(fid);
    lines = lines{1};
    
    content = strjoin(lines, '\n');
    
    % 提取 nsym
    expr_nsym = 'The little group of the k-vector has the following\s+(\d+)';
    tokens = regexp(content, expr_nsym, 'tokens');
    if isempty(tokens)
        error('未能正确提取 nsym，请检查数据文件格式。');
    end
    nsym = str2double(tokens{1}{1});
    
    % 提取 nirep
    expr_nirep = 'has\s+(\d+)\s+allowed irreps';
    tokens = regexp(content, expr_nirep, 'tokens');
    if isempty(tokens)
        error('未能正确提取 nirep，请检查数据文件格式。');
    end
    nirep = str2double(tokens{1}{1});
    
    % 初始化输出cell
    X = cell(nirep, nsym);
    
    % Irrep匹配正则
    expr_irrep = 'Irrep\s+([A-Za-z0-9_\+\-]+)\s*,\s+dimension\s+(\d+)';
    
    iirep = 0;
    nlines = length(lines);
    
    for i = 1:nlines
        line = lines{i};
        tokens = regexp(line, expr_irrep, 'tokens');
        if ~isempty(tokens)
            iirep = iirep + 1;
            irrep_name = tokens{1}{1};
            ndim = str2double(tokens{1}{2});
            
            % 下一行是索引行，分割得到每组长度
            if i+1 > nlines
                error('文件格式错误，索引行缺失');
            end
            idx1 = strsplit(strtrim(lines{i+1}));
            len_idx1 = length(idx1);
            cols = ceil(nsym / len_idx1);
            
            istart = i + 1;
            iend = i + 1 + cols * (2 + ndim); % 1行索引 + ndim行矩阵数据，乘以cols组
            
            if iend > nlines
                iend = nlines;
            end
            
            data = lines(istart:iend);
            
            % 去除空行和首尾空白
            clean_data = {};
            for k = 1:length(data)
                s = strtrim(data{k});
                if ~isempty(s)
                    clean_data{end+1} = s; %#ok<AGROW>
                end
            end
            
            % 按组拼接数据，1+ndim行一组
            group_size = 1 + ndim;
            n_groups = floor(length(clean_data) / group_size);
            result = cell(group_size, n_groups);
            for g = 1:n_groups
                for r = 1:group_size
                    idx_line = (g-1)*group_size + r;
                    result{r, g} = clean_data{idx_line};
                end
            end
            
            % 拼接成完整字符串
            data0 = cell(group_size, 1);
            for r = 1:group_size
                data0{r} = strjoin(result(r,:), ' ');
            end
            
            % 第一行是索引
            indexes = strsplit(strtrim(data0{1}));
            matrix_data = data0(2:end);
            
            % 提取所有 (r, phi) 形式的字符串
            pattern_complex = '\(\s*([\d\.]+)\s*,\s*([\d\.]+)\s*\)';
            
            for idx_sym = 1:nsym
                matrix_entries = [];
                for row = 1:ndim
                    entries = regexp(matrix_data{row}, pattern_complex, 'tokens');
                    % entries是一个cell数组，每个元素是{r, phi}
                    for col = 1:ndim
                        pos = (idx_sym - 1)*ndim + col;
                        if pos > length(entries)
                            error('索引越界: idx=%d, col=%d, entries长度=%d', idx_sym, col, length(entries));
                        end
                        r = str2double(entries{pos}{1});
                        phi = str2double(entries{pos}{2});
                        cnum = r * exp(1i * pi * phi / 180);
                        tol = 1e-5;
                        real_part = real(cnum);
                        imag_part = imag(cnum);
                        if abs(real_part) < tol
                            real_part = 0;
                        end
                        if abs(imag_part) < tol
                            imag_part = 0;
                        end
                        matrix_entries(end+1) = complex(real_part, imag_part); %#ok<AGROW>
                    end
                end
                matrix = reshape(matrix_entries, ndim, ndim).';
                X{iirep, idx_sym} = matrix;
            end
        end
    end
end


