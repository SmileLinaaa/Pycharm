%%
clear
clc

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
    % 显示图像并让用户选择折线
    figure;
    imagesc(ImageSum_R);
    axis image;
    axis off;
    colormap(inferno);
    hold on;
    plot(pos_refined(:,1), pos_refined(:,2), 'or', 'Markersize', 4); % 显示现有的原子位置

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

%% 查看(i,j)
% 旋转图像数据（顺时针90度）并做镜像处理
rotated_ImageSum_R = rot90(ImageSum_R, 1); % 顺时针旋转90度
rotated_ImageSum_R = flipud(rotated_ImageSum_R); % 上下翻转镜像处理

% 显示旋转和镜像处理后的图像
figure;
imagesc(rotated_ImageSum_R);
axis image;
axis off;
colormap(inferno);

% 在图像中标记已选择的点和其 (i,j) 标签
hold on;
if ~isempty(line_data)
    for i = 1:length(line_data)
        for j = 1:size(line_data{i}.positions, 1)
            pos_i = line_data{i}.positions(j, 1);
            pos_j = line_data{i}.positions(j, 2);
            % 在 (i,j) 坐标下方显示标签
            text(pos_j, pos_i + 5, sprintf('(%d,%d)', i, j), 'Color', 'w', 'FontSize', 8, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Rotation', 90);
            % 标记选中的原子位置
            plot(pos_j, pos_i, 'sg', 'Markersize', 6, 'LineWidth', 1.5);
        end
    end
end
title('旋转并镜像处理后的图像及其选择的原子');

%% 在原图上用热图形式显示选中点的强度
disp('正在绘制选中原子的强度热图...');

% 1. 从之前保存的 line_data 中提取所有选中点的坐标和强度
all_selected_positions = [];
all_selected_intensities = [];

for i = 1:length(line_data)
    all_selected_positions = [all_selected_positions; line_data{i}.positions];
    all_selected_intensities = [all_selected_intensities; line_data{i}.intensities];
end

% 确保有数据可画
if ~isempty(all_selected_positions)
    % 2. 创建新图形并显示背景
    figure('Name', '选中原子强度热图');
    imagesc(ImageSum_R);
    axis image;
    axis off;
    colormap(gray); % 背景图用灰度显示，以便彩色热力点更明显突出
    hold on;

    % 3. 颜色映射设置 
    num_colors = 256;
    colors = jet(num_colors); % 生成 256 阶的 jet 色图 (也可以换成 inferno 等)

    % 获取强度的最大值和最小值，用于线性归一化
    min_intensity = min(all_selected_intensities);
    max_intensity = max(all_selected_intensities);

    disp(['选定原子最小强度: ', num2str(min_intensity)]);
    disp(['选定原子最大强度: ', num2str(max_intensity)]);

    % 4. 循环绘制每个点
    for k = 1:size(all_selected_positions, 1)
        % 将真实强度线性归一化到 [1, 256] 的颜色索引范围内，防止数组越界
        if max_intensity == min_intensity
            color_idx = round(num_colors / 2); % 如果所有点强度相同，给个中间颜色
        else
            % 归一化公式: (当前值 - 最小值) / (最大值 - 最小值)
            normalized_val = (all_selected_intensities(k) - min_intensity) / (max_intensity - min_intensity);
            color_idx = round(normalized_val * (num_colors - 1)) + 1;
        end
        
        % 确保索引在安全范围内
        color_idx = max(1, min(num_colors, color_idx));

        % 画出每个原子点，用映射到的颜色填充
        plot(all_selected_positions(k, 1), all_selected_positions(k, 2), 'o', ...
            'MarkerSize', 6.5, ...
            'MarkerEdgeColor', colors(color_idx, :), ... % 边缘颜色 (也可以改成 'k' 黑色描边以便更清晰)
            'MarkerFaceColor', colors(color_idx, :));    % 填充颜色
    end

    title('选中原子的强度热图分布');
    hold off;
else
    disp('没有提取到任何点，无法绘制热图。');
end

%% 在原图上用热图形式显示选中点的强度——固定范围
disp('正在绘制选中原子的强度热图...');

% 1. 从之前保存的 line_data 中提取所有选中点的坐标和强度
all_selected_positions = [];
all_selected_intensities = [];

for i = 1:length(line_data)
    all_selected_positions = [all_selected_positions; line_data{i}.positions];
    all_selected_intensities = [all_selected_intensities; line_data{i}.intensities];
end

% 确保有数据可画
if ~isempty(all_selected_positions)
    % 2. 创建新图形并显示背景
    figure('Name', '选中原子强度热图');
    imagesc(ImageSum_R);
    axis image;
    axis off;
    colormap(gray); % 背景图用灰度显示，以便彩色热力点更明显突出
    hold on;

    % 3. 颜色映射设置 
    num_colors = 256;
    colors = jet(num_colors); % 生成 256 阶的 jet 色图 (也可以换成 inferno 等)

    % 获取强度的最大值和最小值，用于线性归一化
    min_intensity = 138;
    max_intensity = 245;

    disp(['选定原子最小强度: ', num2str(min_intensity)]);
    disp(['选定原子最大强度: ', num2str(max_intensity)]);

    % 4. 循环绘制每个点
    for k = 1:size(all_selected_positions, 1)
        % 将真实强度线性归一化到 [1, 256] 的颜色索引范围内，防止数组越界
        if max_intensity == min_intensity
            color_idx = round(num_colors / 2); % 如果所有点强度相同，给个中间颜色
        else
            % 归一化公式: (当前值 - 最小值) / (最大值 - 最小值)
            normalized_val = (all_selected_intensities(k) - min_intensity) / (max_intensity - min_intensity);
            color_idx = round(normalized_val * (num_colors - 1)) + 1;
        end
        
        % 确保索引在安全范围内
        color_idx = max(1, min(num_colors, color_idx));

        % 画出每个原子点，用映射到的颜色填充
        plot(all_selected_positions(k, 1), all_selected_positions(k, 2), 'o', ...
            'MarkerSize', 6.5, ...
            'MarkerEdgeColor', colors(color_idx, :), ... % 边缘颜色 (也可以改成 'k' 黑色描边以便更清晰)
            'MarkerFaceColor', colors(color_idx, :));    % 填充颜色
    end

    title('选中原子的强度热图分布');
    hold off;
else
    disp('没有提取到任何点，无法绘制热图。');
end
%% save the mat file
mat_file_name=['X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\c03_n_t\#2_RF_intensity quantification\850 s_RP1\#4_850 s_interface intensity heatmap.mat'];  
%mat_file_name=[dm3_file_name(1:end-3) 'mat'];
save(mat_file_name);
%%  继续允许用户选择折线
while true
    % 显示图像并让用户选择折线
    figure;
    imagesc(ImageSum_R);
    axis image;
    %axis off;
    colormap(inferno);
    hold on;
    plot(pos_refined(:,1), pos_refined(:,2), 'or', 'Markersize', 4); % 显示现有的原子位置

    % 标记已经选择过的点
    if ~isempty(line_data)
        % 提取所有已选择的点并绘制
        all_selected_positions = [];
        for i = 1:length(line_data)
            all_selected_positions = [all_selected_positions; line_data{i}.positions];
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

    dist_threshold = 5; % 设置距离阈值，距离小于此阈值的点将被视为在折线上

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
        line_data{end+1} = struct('positions', line_positions, 'intensities', line_intensities, 'mean', mean_intensity, 'std', std_intensity, 'stderr', stderr_intensity);
        mean_intensities = [mean_intensities; mean_intensity];
        std_intensities = [std_intensities; std_intensity];
        stderr_intensities = [stderr_intensities; stderr_intensity];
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
    end
end

% 显示所有选择的折线上的原子列强度的平均值、方差和标准误差
disp('所有选择的折线上的原子列强度的平均值：');
disp(mean_intensities);
disp('所有选择的折线上的原子列强度的方差：');
disp(std_intensities);
disp('所有选择的折线上的原子列强度的标准误差：');
disp(stderr_intensities);

%% 删除之前选择的某一条线段并重新选择，替换原来的位置
while true
    % 关闭所有现有的figure窗口
    close all;

    % 显示图像并标记已经选择过的点及编号
    figure('Units', 'normalized', 'OuterPosition', [0 0 1 1]); % 全屏显示图像
    imagesc(ImageSum_R);
    axis image;
    axis off;
    colormap(inferno);
    hold on;
    plot(pos_refined(:,1), pos_refined(:,2), 'or', 'Markersize', 4); % 显示现有的原子位置

    % 标记已经选择过的点和线段编号
    if ~isempty(line_data)
        all_selected_positions = [];
        for i = 1:length(line_data)
            all_selected_positions = [all_selected_positions; line_data{i}.positions];
            % 在每条折线的第一个点处标记编号
            text(line_data{i}.positions(1,1), line_data{i}.positions(1,2), num2str(i), 'Color', 'yellow', 'FontSize', 12, 'FontWeight', 'bold');
        end
        plot(all_selected_positions(:,1), all_selected_positions(:,2), 'sg', 'Markersize', 6, 'LineWidth', 1.5);
    end

    % 提示用户输入要删除的线段编号
    line_idx_to_delete = inputdlg('请输入要删除的线段编号:', '删除线段', 1);
    if isempty(line_idx_to_delete)
        break; % 用户取消操作
    end
    line_idx_to_delete = str2double(line_idx_to_delete{1});
    if isnan(line_idx_to_delete) || line_idx_to_delete < 1 || line_idx_to_delete > length(line_data)
        disp('无效的线段编号，请重新输入。');
        continue;
    end

    % 删除指定的线段数据
    line_data(line_idx_to_delete) = [];
    mean_intensities(line_idx_to_delete) = [];
    std_intensities(line_idx_to_delete) = [];
    stderr_intensities(line_idx_to_delete) = [];

    % 清除当前图像并重新显示删除后的图像和剩余的线段编号
    clf; % 清除当前图像
    imagesc(ImageSum_R);
    axis image;
    axis off;
    colormap(inferno);
    hold on;
    plot(pos_refined(:,1), pos_refined(:,2), 'or', 'Markersize', 4); % 显示现有的原子位置

    % 标记剩余的已选择点和线段编号
    if ~isempty(line_data)
        all_selected_positions = [];
        for i = 1:length(line_data)
            all_selected_positions = [all_selected_positions; line_data{i}.positions];
            % 在每条折线的第一个点处标记编号
            text(line_data{i}.positions(1,1), line_data{i}.positions(1,2), num2str(i), 'Color', 'yellow', 'FontSize', 12, 'FontWeight', 'bold');
        end
        plot(all_selected_positions(:,1), all_selected_positions(:,2), 'sg', 'Markersize', 6, 'LineWidth', 1.5);
    end

    title('画一条新折线替代删除的线段 (按Enter键结束选择)');

    % 使用 improfile 获取新的折线上的点
    [x_line, y_line, intensities] = improfile;

    % 检查是否有点被选择
    if isempty(x_line)
        disp('没有选择到有效的点，请重新选择折线。');
        continue;
    end

    % 获取折线的所有顶点坐标
    line_coords = [x_line, y_line];

    % 提取折线上的原子位置和强度
    line_positions = [];
    line_intensities = [];

    dist_threshold = 5; % 设置距离阈值，距离小于此阈值的点将被视为在折线上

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

    % 检查强度数据是否正常
    if isempty(line_intensities)
        disp('没有提取到有效的强度数据，请重新选择折线。');
        continue;
    end

    % 计算折线选中原子列强度的平均值、方差和标准误差
    mean_intensity = mean(line_intensities);
    std_intensity = std(line_intensities);
    stderr_intensity = std_intensity / sqrt(length(line_intensities));

    % 显示当前新折线选择的平均值、方差和标准误差
    disp(['当前新折线选择的原子列强度平均值: ', num2str(mean_intensity)]);
    disp(['当前新折线选择的原子列强度方差: ', num2str(std_intensity)]);
    disp(['当前新折线选择的原子列强度标准误差: ', num2str(stderr_intensity)]);

    % 保存新选择的折线数据到删除位置
    line_data = [line_data(1:line_idx_to_delete-1), {struct('positions', line_positions, 'intensities', line_intensities, 'mean', mean_intensity, 'std', std_intensity, 'stderr', stderr_intensity)}, line_data(line_idx_to_delete:end)];
    mean_intensities = [mean_intensities(1:line_idx_to_delete-1); mean_intensity; mean_intensities(line_idx_to_delete:end)];
    std_intensities = [std_intensities(1:line_idx_to_delete-1); std_intensity; std_intensities(line_idx_to_delete:end)];
    stderr_intensities = [stderr_intensities(1:line_idx_to_delete-1); stderr_intensity; stderr_intensities(line_idx_to_delete:end)];

    % 标记已经选择过的点
    if ~isempty(line_data)
        % 提取所有已选择的点并绘制
        all_selected_positions = [];
        for i = 1:length(line_data)
            all_selected_positions = [all_selected_positions; line_data{i}.positions];
        end
        plot(all_selected_positions(:,1), all_selected_positions(:,2), 'sg', 'Markersize', 6, 'LineWidth', 1.5);
    end

    % 提示用户是否继续删除和选择另一条折线
    choice = questdlg('是否继续删除和选择另一条折线？', '继续操作', '是', '否', '否');
    if strcmp(choice, '否')
        break;
    end
end

% 显示所有选择的折线上的原子列强度的平均值、方差和标准误差
disp('所有选择的折线上的原子列强度的平均值：');
disp(mean_intensities);
disp('所有选择的折线上的原子列强度的方差：');
disp(std_intensities);
disp('所有选择的折线上的原子列强度的标准误差：');
disp(stderr_intensities);

%% 13. 放大后手动删除原子的位置和对应的强度
figure;
imagesc(ImageSum_R);
axis image;
% axis off;
colormap(inferno);
hold on;
plot(pos_refined(:, 1), pos_refined(:, 2), 'ob', 'Markersize', 4);
title('点击放大区域，按Enter键结束删除');

while true
    % 用户点击放大区域
    [x_click, y_click, button] = ginput(1);

    if isempty(button)  % 按下 Enter 键结束
        break;
    end

    % 定义放大区域范围
    sub_range = 30;
    x_min = max(1, round(x_click) - sub_range);
    x_max = min(size(ImageSum_R, 2), round(x_click) + sub_range);
    y_min = max(1, round(y_click) - sub_range);
    y_max = min(size(ImageSum_R, 1), round(y_click) + sub_range);

    % 提取子图像
    sub_image = ImageSum_R(y_min:y_max, x_min:x_max);

    % 显示子图像
    figure;
    imagesc(sub_image);
    axis image;
    axis off;
    colormap(inferno);
    hold on;
    title('点击要删除的点（放大视图）');

    % 在子图中显示已有点
    in_range_idx = find(pos_refined(:, 1) >= x_min & pos_refined(:, 1) <= x_max ...
                      & pos_refined(:, 2) >= y_min & pos_refined(:, 2) <= y_max);
    if ~isempty(in_range_idx)
        plot(pos_refined(in_range_idx,1) - x_min + 1, ...
             pos_refined(in_range_idx,2) - y_min + 1, 'ob', 'Markersize', 4);
    end

    % 用户点击要删除的点
    [x_del_sub, y_del_sub, button2] = ginput(1);
    if isempty(button2)
        close;
        continue;
    end

    % 将点击位置转换为原图坐标
    x_del = x_del_sub + x_min - 1;
    y_del = y_del_sub + y_min - 1;

    % 找到距离该点最近的原子位置索引
    distances = sqrt((pos_refined(:,1) - x_del).^2 + (pos_refined(:,2) - y_del).^2);
    [~, idx_to_delete] = min(distances);

    % 删除该点
    pos_refined(idx_to_delete, :) = [];
    pos_intensity(idx_to_delete) = [];

    % 关闭子图窗口
    close;
end

% 最终显示更新后的原子位置
figure;
imagesc(ImageSum_R);
axis image;
axis off;
colormap(inferno);
hold on;
plot(pos_refined(:,1), pos_refined(:,2), 'ob', 'Markersize', 4);
title('删除后的精细原子位置');

% 显示剩余强度
disp('更新后的原子列强度：');
disp(pos_intensity);

%% new_2024.1128_强原子 返回精确pos_refined 根据 Gaussian 的峰值
% 初始显示原始图像
figure;
imagesc(ImageSum_R);
axis image;
% axis off;
colormap(inferno);
hold on;
plot(pos_refined(:, 1), pos_refined(:, 2), 'ob', 'Markersize', 4);
title('点击放大图像，按Enter键结束选择');

% 定义优化选项
options = optimset('Display', 'off'); % 关闭优化过程中的输出显示

while true
    
    % 用户点击放大区域
    [x_click, y_click, button] = ginput(1);
    
    if isempty(button) % 检查是否按下Enter键
        break;
    end
    
    % 定义放大区域的大小
    sub_range = 10; % 放大区域大小
    % 计算子图像的范围
    x_min = max(1, round(x_click) - sub_range);
    x_max = min(size(ImageSum_R, 2), round(x_click) + sub_range);
    y_min = max(1, round(y_click) - sub_range);
    y_max = min(size(ImageSum_R, 1), round(y_click) + sub_range);
    
    % 提取子图像
    sub_image = ImageSum_R(y_min:y_max, x_min:x_max);
    
    % 在子图像上显示
    figure;
    imagesc(sub_image);
    axis image;
    axis off;
    colormap(inferno);
    hold on;
    title('点击添加新的点');
    
    % 显示放大区域内的已有点的标记
    in_range_idx = find(pos_refined(:, 1) >= x_min & pos_refined(:, 1) <= x_max ...
                      & pos_refined(:, 2) >= y_min & pos_refined(:, 2) <= y_max);
    if ~isempty(in_range_idx)
        plot(pos_refined(in_range_idx, 1) - x_min + 1, pos_refined(in_range_idx, 2) - y_min + 1, 'or', 'Markersize', 4);
    end
    
    % 提示用户在子图像中添加原子位置
    [x_new, y_new] = ginput(1); % 添加一个点
    % 转换回原始图像坐标
    x_new = x_new + x_min - 1;
    y_new = y_new + y_min - 1;
    
    pos_ginput = [x_new, y_new];
    
    % 获取新点周围的图像数据
    range = 2; % 半径范围 半径可以是1.5
    x_min_fit = max(1, round(x_new) - range);
    x_max_fit = min(size(ImageSum_R, 2), round(x_new) + range);
    y_min_fit = max(1, round(y_new) - range);
    y_max_fit = min(size(ImageSum_R, 1), round(y_new) + range);
    sub_image_fit = ImageSum_R(y_min_fit:y_max_fit, x_min_fit:x_max_fit);
    
    % 构建坐标网格
    [X, Y] = meshgrid(x_min_fit:x_max_fit, y_min_fit:y_max_fit);
    
    % 将网格矩阵转换为向量
    X = X(:);
    Y = Y(:);
    sub_image_fit = sub_image_fit(:);
    
    % 定义高斯拟合函数
    gauss2d = @(p, xy) p(1) * exp(-((xy(:, 1) - p(2)).^2 + (xy(:, 2) - p(3)).^2) / (2 * p(4)^2)) + p(5);
    
    % 初始猜测参数 [强度, x位置, y位置, sigma, 背景]
    initial_guess = [max(sub_image_fit), x_new, y_new, 1, min(sub_image_fit)];
    
    % 添加上下限约束
    lower_bounds = [0, x_min_fit, y_min_fit, 0.1, 0];
    upper_bounds = [max(sub_image_fit) * 2, x_max_fit, y_max_fit, 1, max(sub_image_fit)];
    
    % 执行非线性最小二乘拟合
    fit_params = lsqcurvefit(gauss2d, initial_guess, [X, Y], sub_image_fit, lower_bounds, upper_bounds, options);
    
    % 更新点的位置为高斯拟合得到的中心点
    x_gauss = fit_params(2);
    y_gauss = fit_params(3);
    
    % 将新的点位置和强度更新到pos_refined和pos_intensity中
    pos_new = [x_gauss, y_gauss];
    pos_refined = [pos_refined; pos_new];
    
    % 计算新添加点的强度
    intensity_new = fit_params(1) + fit_params(5);
    pos_intensity = [pos_intensity; intensity_new];
    
    % 关闭放大图像窗口
    close;
end

% 重新显示所有的点，包括手动添加的点
figure;
imagesc(ImageSum_R);
axis image;
axis off;
colormap(inferno);
hold on;
plot(pos_refined(:, 1), pos_refined(:, 2), 'ob', 'Markersize', 4);

% 绘制最新用户点击的点
plot(pos_ginput(1), pos_ginput(2), 'ob', 'Markersize', 4);

% 绘制高斯拟合得到的点
plot(pos_new(1), pos_new(2), 'or', 'Markersize', 4);

title('所有的点，包括手动添加的点');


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
% jet colormap to RGB function
function rgb = jet2rgb(val)
    cmap = jet(256); % 获取 jet colormap
    idx = round(val * 255) + 1; % 根据输入值计算索引
    rgb = cmap(idx, :); % 获取对应的 RGB 值
end

%%
% 定义计算高度的函数
function h = calculate_height(p1, p2, p3)
    % p1, p2, p3 为三角形的三个点，计算以 p2-p3 为底边的高
    base = norm(p2 - p3); % 底边
    area = abs(det([p2 - p1; p3 - p1])) / 2; % 使用叉积公式计算三角形面积
    h = 2 * area / base; % 高
end

% 定义计算夹角的函数
function alpha = calculate_angle(p1, p2, p3)
    % p1, p2, p3 为三角形的三个顶点，计算以 p2 为顶点的夹角
    v1 = p1 - p2;
    v2 = p3 - p2;
    cos_theta = dot(v1, v2) / (norm(v1) * norm(v2)); % 余弦定理
    alpha = acos(cos_theta); % 计算角度
end