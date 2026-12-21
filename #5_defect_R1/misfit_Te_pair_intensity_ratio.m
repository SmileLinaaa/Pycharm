%% 11. 显示原子列强度
figure;
imagesc(ImageSum_R);
axis image;
axis off;
colormap(inferno);
hold on;
plot(pos_refined(:,1), pos_refined(:,2), 'or', 'Markersize', 4);
title('原子列位置和强度');

%% 22. 连续点击提取原子拟合强度（按 Enter 结束）
disp('请在图上点击多个点，按 Enter 结束');

dist_threshold_click = 5;   % 距离阈值

selected_intensities = [];   % 强度矩阵
selected_positions = [];     % 原子坐标矩阵

while true
    
    [x_click, y_click, button] = ginput(1);
    
    % 按 Enter 结束
    if isempty(button)
        break;
    end
    
    % 计算点击点到所有原子的距离
    distances = sqrt((pos_refined(:,1) - x_click).^2 + (pos_refined(:,2) - y_click).^2);
    [min_dist, idx] = min(distances);
    
    if min_dist < dist_threshold_click
        
        atom_pos = pos_refined(idx,:);
        atom_intensity = pos_intensity(idx);
        
        % 存储
        selected_intensities = [selected_intensities; atom_intensity];
        selected_positions = [selected_positions; atom_pos];
        
        % 图上标记
        plot(x_click, y_click, 'wx', 'MarkerSize', 10, 'LineWidth', 1.5);
        plot(atom_pos(1), atom_pos(2), 'go', 'MarkerSize', 10, 'LineWidth', 1.5);
        line([x_click atom_pos(1)], [y_click atom_pos(2)], 'Color', 'y', 'LineWidth', 1);
        
        fprintf('点击 (%.2f, %.2f) -> 原子 (%.2f, %.2f), 强度 = %.4f\n',...
            x_click, y_click, atom_pos(1), atom_pos(2), atom_intensity);
        
    else
        fprintf('点击点 (%.2f, %.2f) 附近没有原子\n', x_click, y_click);
    end
    
end

%% 23. 显示已经选中的点
if ~isempty(selected_positions)
    
    % 去重（防止同一个原子被重复点击）
    [selected_positions_unique, ia, ~] = unique(selected_positions, 'rows', 'stable');
    selected_intensities_unique = selected_intensities(ia);

    figure;
    imagesc(ImageSum_R);
    axis image;
    axis off;
    colormap(inferno);
    hold on;

    % 先显示所有原子位置（红圈）
    plot(pos_refined(:,1), pos_refined(:,2), 'or', 'Markersize', 4);

    % 再高亮显示已选中的点（绿色方框）
    plot(selected_positions_unique(:,1), selected_positions_unique(:,2), ...
        'gs', 'MarkerSize', 10, 'LineWidth', 1.8);

    % 给每个选中的点标号，并显示强度
%     for i = 1:size(selected_positions_unique, 1)
%         text(selected_positions_unique(i,1)+2, selected_positions_unique(i,2), ...
%             sprintf('%d: %.4f', i, selected_intensities_unique(i)), ...
%             'Color', 'w', 'FontSize', 10, 'FontWeight', 'bold');
%     end

    for i = 1:size(selected_positions_unique, 1)
        text(selected_positions_unique(i,1)+2, selected_positions_unique(i,2), ...
            sprintf('%d', i), ...
            'Color', 'w', 'FontSize', 10, 'FontWeight', 'bold');
    end

    title('已选中的原子点及其强度');

else
    disp('没有选中任何原子点');
end

%% save the mat file
mat_file_name=['X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\c03_n_t\#2_RF_intensity quantification\290 s_RP1 & RP2\#3_290 s_misfit intensity.mat'];  
%mat_file_name=[dm3_file_name(1:end-3) 'mat'];
save(mat_file_name);

%% 输出结果
disp('提取的强度矩阵 selected_intensities:');
disp(selected_intensities);

disp('对应原子坐标 selected_positions:');
disp(selected_positions);

% 合并结果矩阵
selected_matrix = [selected_positions selected_intensities];

disp('最终矩阵 selected_matrix = [x  y  intensity]');
disp(selected_matrix);


%% 2024.0717 调试完成，对所选原子列进行(i,j)命名，然后画强度和距离的热图
% 初始化保存平均值和方差的矩阵
mean_intensities = [];
std_intensities = [];
stderr_intensities = [];
line_data = {}; % 存储所有选择的折线数据，包括位置和强度

% 创建原子索引矩阵
index_matrix = zeros(size(ImageSum_R));

% 行索引
i_index = 1;

while true
    figure(fig); % 激活已有热图图像窗口
    hold on;

    % 标记已经选择过的点
    if ~isempty(line_data)
        % 提取所有已选择的点并绘制
        all_selected_positions = [];
        for i = 1:length(line_data)
            all_selected_positions = [all_selected_positions; line_data{i}.positions];
        end
        % 绘制已选择的点和其 (i,j) 标签
        for i = 1:length(line_data)
            for j = 1:size(line_data{i}.positions, 1)
                pos_i = line_data{i}.positions(j, 1);
                pos_j = line_data{i}.positions(j, 2);
                text(pos_j, pos_i - 5, sprintf('(%d,%d)', i, j), 'Color', 'w', 'FontSize', 8, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Rotation', 90);
            end
        end
        plot(all_selected_positions(:,1), all_selected_positions(:,2), 'sg', 'Markersize', 6, 'LineWidth', 1.5);
    end

    title('画一条折线以提取沿折线的原子 (按Enter键结束选择)');

    % 使用 improfile 获取折线上的点
    [x_line, y_line, intensities] = improfile;

    % 检查是否有点被选择
    if isempty(x_line)
        break;
    end

    % 获取折线的所有顶点坐标
    line_coords = [x_line, y_line];

    % 提取折线上的原子位置和强度
    line_positions = [];
    line_intensities = [];

    dist_threshold = 3; % 设置距离阈值，距离小于此阈值的点将被视为在折线上

    for i = 1:size(line_coords, 1)
        x = line_coords(i, 1);
        y = line_coords(i, 2);

        % 找到离折线当前点最近的原子点
        distances = sqrt((pos_refined(:,1) - x).^2 + (pos_refined(:,2) - y).^2);
        [min_dist, idx] = min(distances);

        if min_dist < dist_threshold
            % 检查当前点是否已在已选择的点中
            if is_point_selected(pos_refined(idx, :), line_data)
                continue; % 如果已经选择过，跳过这个点
            end

            line_positions = [line_positions; pos_refined(idx, :)];
            line_intensities = [line_intensities; pos_intensity(idx)];
        end
    end

    % 删除重复的点
    [line_positions, unique_idx] = unique(line_positions, 'rows', 'stable');
    line_intensities = line_intensities(unique_idx);

    % 显示提取的折线上的原子位置和强度
    disp('提取的折线上的原子位置：');
    disp(line_positions);
    disp('提取的折线上的原子强度：');
    disp(line_intensities);

    % 输出选中点的个数
    disp(['选中的点的个数: ', num2str(size(line_positions, 1))]);

    % 检查强度数据是否正常
    if isempty(line_intensities)
        disp('没有提取到有效的强度数据，请重新选择折线。');
        continue;
    end

    % 计算折线选中原子列强度的平均值、方差和标准误差
    mean_intensity = mean(line_intensities);
    std_intensity = std(line_intensities);
    stderr_intensity = std_intensity / sqrt(length(line_intensities));

    % 显示当前折线选择的平均值、方差和标准误差
    disp(['当前折线选择的原子列强度平均值: ', num2str(mean_intensity)]);
    disp(['当前折线选择的原子列强度方差: ', num2str(std_intensity)]);
    disp(['当前折线选择的原子列强度标准误差: ', num2str(stderr_intensity)]);

    % 确认当前选择
    choice = questdlg('确认当前选择吗？', '确认选择', '是', '否', '是');
    if strcmp(choice, '是')
        % 保存当前选择的折线数据
        line_data{i_index} = struct('positions', line_positions, 'intensities', line_intensities, 'mean', mean_intensity, 'std', std_intensity, 'stderr', stderr_intensity);
        mean_intensities = [mean_intensities; mean_intensity];
        std_intensities = [std_intensities; std_intensity];
        stderr_intensities = [stderr_intensities; stderr_intensity];
        
        % 标记选中的原子的 i 和 j
        for j_index = 1:size(line_positions, 1)
            % 获取当前原子在 line_data 中的索引
            atom_index = length(line_data); % 最后一个是当前新添加的折线
            % 添加 i 和 j 标签
            text(line_positions(j_index, 1), line_positions(j_index, 2), sprintf('(%d,%d)', i_index, j_index), 'Color', 'w', 'FontSize', 8);
        end
        
        % 更新索引矩阵
        for j_index = 1:size(line_positions, 1)
            idx = find(ismember(pos_refined, line_positions(j_index, :), 'rows'));
            % 将坐标转换为整数并确保在有效范围内
            x_idx = round(pos_refined(idx, 1));
            y_idx = round(pos_refined(idx, 2));
            if x_idx > 0 && x_idx <= size(index_matrix, 2) && y_idx > 0 && y_idx <= size(index_matrix, 1)
                index_matrix(y_idx, x_idx) = sub2ind(size(index_matrix), i_index, j_index);
            end
        end
        % 行索引递增
        i_index = i_index + 1;
    end

    % 标记已经选择过的点
    if ~isempty(line_data)
        % 提取所有已选择的点并绘制
        all_selected_positions = [];
        for i = 1:length(line_data)
            all_selected_positions = [all_selected_positions; line_data{i}.positions];
        end
        plot(all_selected_positions(:,1), all_selected_positions(:,2), 'sg', 'Markersize', 6, 'LineWidth', 1.5);
    end

    % 提示用户是否继续选择另一条折线
    choice = questdlg('是否继续选择另一条折线？', '继续选择', '是', '否', '删除上一条', '是');
    if strcmp(choice, '否')
        break;
    elseif strcmp(choice, '删除上一条') && ~isempty(line_data)
        % 删除上一次保存的折线数据
        line_data(end) = [];
        mean_intensities(end) = [];
        std_intensities(end) = [];
        stderr_intensities(end) = [];
        % 行索引递减
        i_index = i_index - 1;
    end
end

% 显示所有选择的折线上的原子列强度的平均值、方差和标准误差
disp('所有选择的折线上的原子列强度的平均值：');
disp(mean_intensities);
disp('所有选择的折线上的原子列强度的方差：');
disp(std_intensities);
disp('所有选择的折线上的原子列强度的标准误差：');
disp(stderr_intensities);


%% Intensity Line profile 校准x轴_多条线段
% 显示旋转并镜像处理后的图像
%figure;
%imagesc(rotated_ImageSum_R);
%axis image;
%axis off;
%colormap(inferno);
%hold on;

% 初始化一个数组以存储整体的强度轮廓数据
pixel_size_nm = 0.0242;
overall_intensity_profiles = [];  % 存储所有线段的强度轮廓
all_x_axis_nm = {};  % 存储所有线段的 x 轴
total_pixel_count = 0; % 记录总的像素数

% 设置偏移量
offset_increment = 50; % 每条线的偏移量（根据需要调整）

% 创建一个新图形用于绘制所有线段的强度轮廓
figure;
hold on;

% 遍历已选择的所有点并连接相邻的点
for i = 1:1 %for i = 1:length(line_data)
    line_intensity_profile = []; % 每条线段的强度轮廓

    for j = 1:size(line_data{i}.positions, 1) - 1
        % 获取相邻的两个点的坐标
        pos1 = line_data{i}.positions(j, :);
        pos2 = line_data{i}.positions(j + 1, :);
        
        % 在相邻的两个点之间绘制连接线
        %plot([pos1(2), pos2(2)], [pos1(1), pos2(1)], 'w-', 'LineWidth', 1);
        
        % 获取相邻两个点之间的强度轮廓
        [~, ~, line_intensity] = improfile(rotated_ImageSum_R, [pos1(2), pos2(2)], [pos1(1), pos2(1)]);
        
        % 将每段的强度轮廓拼接起来
        line_intensity_profile = [line_intensity_profile; line_intensity];

        % 计算当前段的像素数并累加
        pixel_distance = (sqrt((pos2(1) - pos1(1))^2 + (pos2(2) - pos1(2))^2));
        total_pixel_count = total_pixel_count + pixel_distance;
    end
    
    % 存储当前线段的强度轮廓
    overall_intensity_profiles{i} = line_intensity_profile;
    
    % 创建对应的距离轴，单位为纳米
    x_axis_nm = (0:length(line_intensity_profile)-1)' * pixel_size_nm;  % 使用每个像素的大小进行转换
    all_x_axis_nm{i} = x_axis_nm;  % 存储 x 轴数据
    
    %如果需要每条线单独画图就把这个注释取消
    %figure;
    %hold on;
    
    % 在同一图上绘制每条线段的强度轮廓
    plot(x_axis_nm, line_intensity_profile + offset_increment * (i - 1), 'LineWidth', 1.5, 'DisplayName', sprintf('Line %d', i));
end

title('Intensity Line Profile Along the Connected Points');
xlabel('Position along the entire line (nm)'); % x轴标签
ylabel('Intensity');
legend show; % 显示图例
grid on;

% 保存所有线段的强度轮廓数据
intensity_profiles = overall_intensity_profiles;


%% 初始化参数_paper
pixel_size_nm = 0.0242;
overall_intensity_profiles = {};  
all_x_axis_nm = {};  
total_pixel_count = 0; 
offset_increment = 50; 

% 设置不同i的延申参数
n_pixel_extend_pos1_values = [8, 8, 6, 8, 8];  % 示例：为i=1设置13，i=2设置10，i=3设置20
n_pixel_extend_pos2_values = [10, 7, 8, 10, 10];  % 示例：为i=1设置13，i=2设置15，i=3设置18

% 存储每个i对应的线段坐标
all_extended_lines_cell = cell(1, numel(line_data));

figure;
hold on;

for i = 1:numel(line_data)
    line_intensity_profile = [];
    current_lines = [];  % 当前i的所有延申线段坐标

    % 为当前i获取延申参数
    n_pixel_extend_pos1 = n_pixel_extend_pos1_values(i); 
    n_pixel_extend_pos2 = n_pixel_extend_pos2_values(i); 

    for j = 1:size(line_data{i}.positions, 1) - 1
        pos1 = line_data{i}.positions(j, :);     
        pos2 = line_data{i}.positions(j + 1, :); 

        direction_vec = pos2 - pos1;
        direction_unit = direction_vec / norm(direction_vec);

        new_start = pos1 - n_pixel_extend_pos1 * direction_unit;
        new_end   = pos2 + n_pixel_extend_pos2 * direction_unit;

        % 累计当前i的线段
        current_lines = [current_lines; new_start, new_end];

        % 提取强度轮廓
        [~, ~, extended_intensity] = improfile(rotated_ImageSum_R, ...
            [new_start(2), new_end(2)], [new_start(1), new_end(1)]);

        line_intensity_profile = [line_intensity_profile; extended_intensity];
    end

    % 存储当前i的延申线段
    all_extended_lines_cell{i} = current_lines;

    % 创建x轴并绘图
    x_axis_nm = (0:length(line_intensity_profile)-1)' * pixel_size_nm;
    all_x_axis_nm{i} = x_axis_nm;
    overall_intensity_profiles {i} = line_intensity_profile;

    plot(x_axis_nm, line_intensity_profile + offset_increment * (i - 1), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('Line %d', i));
end

legend show;
title('各段延申强度轮廓');
xlabel('位置 (nm)');
ylabel('强度');

%% 初始化参数_paper_smooth
pixel_size_nm = 0.0242;
overall_intensity_profiles = {};  
all_x_axis_nm = {};  
total_pixel_count = 0; 
offset_increment = 50; 

% 设置不同i的延申参数
n_pixel_extend_pos1_values = [6, 6, 6, 6, 6];  % 示例：为i=1设置13，i=2设置10，i=3设置20
n_pixel_extend_pos2_values = [11, 11, 11, 11, 11];  % 示例：为i=1设置13，i=2设置15，i=3设置18

% 存储每个i对应的线段坐标
all_extended_lines_cell = cell(1, numel(line_data));

figure;
hold on;

for i = 1:numel(line_data)
    line_intensity_profile = [];
    current_lines = [];  % 当前i的所有延申线段坐标

    % 为当前i获取延申参数
    n_pixel_extend_pos1 = n_pixel_extend_pos1_values(i); 
    n_pixel_extend_pos2 = n_pixel_extend_pos2_values(i); 

    for j = 1:size(line_data{i}.positions, 1) - 1
        pos1 = line_data{i}.positions(j, :);     
        pos2 = line_data{i}.positions(j + 1, :); 

        direction_vec = pos2 - pos1;
        direction_unit = direction_vec / norm(direction_vec);

        new_start = pos1 - n_pixel_extend_pos1 * direction_unit;
        new_end   = pos2 + n_pixel_extend_pos2 * direction_unit;

        % 累计当前i的线段
        current_lines = [current_lines; new_start, new_end];

        % 提取强度轮廓
        [~, ~, extended_intensity] = improfile(rotated_ImageSum_R, ...
            [new_start(2), new_end(2)], [new_start(1), new_end(1)]);

        % 对提取的强度轮廓进行平滑
        smoothed_intensity = smoothdata(extended_intensity, 'movmean', 7);  % 使用滑动均值平滑，窗口大小为7

        line_intensity_profile = [line_intensity_profile; smoothed_intensity];
    end

    % 存储当前i的延申线段
    all_extended_lines_cell{i} = current_lines;

    % 创建x轴并绘图
    x_axis_nm = (0:length(line_intensity_profile)-1)' * pixel_size_nm;
    all_x_axis_nm{i} = x_axis_nm;
    overall_intensity_profiles {i} = line_intensity_profile;

    plot(x_axis_nm, line_intensity_profile + offset_increment * (i - 1), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('Line %d', i));
end

legend show;
title('各段延申强度轮廓（平滑后）');
xlabel('位置 (nm)');
ylabel('强度');

%% 21. 在原图上用热图形式显示强度和延申线段
fig = figure;
imagesc(ImageSum_R);  % 或使用 rotated_ImageSum_R 根据你的实际
axis image;
axis off;
colormap(gray);
hold on;

% 设置 colormap 映射
colors = jet(255); 
color_indices = round(region_intensities); 
min_round_region_intensity = min(color_indices);
max_round_region_intensity = max(color_indices);

% 绘制每个原子点（带颜色）
for i = 1:size(region_positions, 1)
    plot(region_positions(i, 1), region_positions(i, 2), 'o', ...
        'MarkerSize', 6, ...
        'MarkerEdgeColor', colors(color_indices(i), :), ...
        'MarkerFaceColor', colors(color_indices(i), :));
end

% 在图上绘制每个i的延申线段
for i = 1:numel(all_extended_lines_cell)  % 遍历所有的 i
    current_lines = all_extended_lines_cell{i};  % 获取当前i的延申线段

    for k = 1:size(current_lines, 1)  % 遍历当前i的每条线段
        new_start = current_lines(k, 1:2);  % 获取起点
        new_end   = current_lines(k, 3:4);  % 获取终点

        % 绘制延申线段
        line([new_start(1), new_end(1)], [new_start(2), new_end(2)], ...
            'Color', 'r', 'LineWidth', 1.5);
    end
end

title('原图 + 热图 + 所有延申线段');

%% save the mat file
mat_file_name=['X:\a01_PhD_work\a01_Cr_BST\a04_version4\1.Figure_point to point\7.原图图像定量_最终版本\2.包含反应过程中 Cr column\2.RP2\1.20 s\1.part_region\#1.new_paper Fig. 4A_2024.1213_jet\#2.frame 2_region_intensity_heatmap_line profile_dislocation.mat'];  
%mat_file_name=[dm3_file_name(1:end-3) 'mat'];
save(mat_file_name);

%% 函数
%% 辅助函数：检查点是否已经被选中
function selected = is_point_selected(point, line_data)
    selected = false;
    for i = 1:length(line_data)
        if any(ismember(line_data{i}.positions, point, 'rows'))
            selected = true;
            break;
        end
    end
end

%% 
% 找到波峰和波谷的位置
function [peaks, valleys] = find_peaks_and_valleys(intensity_profile)
    % 使用 MATLAB 的 findpeaks 函数找到波峰
    [peaks, peak_loc] = findpeaks(intensity_profile);
    % 使用 findpeaks 找到波谷 (反向数据)
    [valleys, valley_loc] = findpeaks(-intensity_profile);
    valleys = -valleys;  % 恢复波谷的真实值
    
    % 返回波峰和波谷的索引
    peaks = peak_loc;
    valleys = valley_loc;
end