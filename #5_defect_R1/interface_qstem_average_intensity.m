clc;
clear;
close all;

%% =========================
% 1. 输入图像路径
%% =========================
% 请将此处替换为您要处理的单张图像路径
imagePath = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\b05_interface\#2_11x10_simulation_25mrad\test_4TDS\showimage.tif'; 

%% =========================
% 2. 定义多条线段参数 (支持任意数量的线)
% 格式：[起点X, 起点Y, 长度L, 角度R(度), 线宽W]
% 每行代表一条线，您可以随意添加、删除行
%% =========================
lines_params = [
    1347,  4907, 4763, 0, 30;   % 第1条线 (原第一套数据)
    1347,  4712, 4763, 0, 30;   % 第2条线 (原第二套数据)
    1347,  4543, 4763, 0, 30;   % 第3条线 (原第一套数据 6,7列)
    1347,  4346, 4763, 0, 30    % 第4条线 (原第二套数据 6,7列)
    1347,  4173, 4763, 0, 30
    1347,  3978, 4763, 0, 30
    1347,  3806, 4763, 0, 30
    1347,  3602, 4763, 0, 30
    1347,  3433, 4763, 0, 30
    1347,  3239, 4763, 0, 30

    1347,  3060, 4763, 0, 30
    1347,  2954, 4763, 0, 30
    1347,  2835, 4763, 0, 30
    1347,  2722, 4763, 0, 30
    1347,  2618, 4763, 0, 30
    1347,  2493, 4763, 0, 30
    1347,  2392, 4763, 0, 30

    1347,  2245, 4763, 0, 30
    1347,  2142, 4763, 0, 30
    1347,  2029, 4763, 0, 30
    1347,  1907, 4763, 0, 30
    1347,  1800, 4763, 0, 30
    
    1347,  1656, 4763, 0, 30
    1347,  1555, 4763, 0, 30
    1347,  1436, 4763, 0, 30
    1347,  1324, 4763, 0, 30
    1347,  1211, 4763, 0, 30
    1347,  1088, 4763, 0, 30
    1347,  991, 4763, 0, 30

    1347,  844, 4763, 0, 30
    1347,  740, 4763, 0, 30
    1347,  624, 4763, 0, 30
    1347,  505, 4763, 0, 30
    1347,  402, 4763, 0, 30
];

numLines = size(lines_params, 1);
fprintf('共定义了 %d 条线段。\n', numLines);

%% =========================
% 3. 峰提取参数（用于寻找原子柱）
%% =========================
minPeakDist = 120;     % 峰之间最小距离（pixel）
minPeakProm = 5;       % 最小峰突出度（过滤噪点）

% ========== 新增这行 ==========
edgeMargin  = 40;      % 边缘排除余量（pixel）。距离起点或终点小于此距离的峰将被剔除

%% =========================
% 4. 读取并预处理图像
%% =========================
if ~isfile(imagePath)
    error('未找到图像文件: %s\n请检查路径是否正确。', imagePath);
end

img = imread(imagePath);
if ndims(img) == 3
    img = rgb2gray(img);
end
img = double(img);
[imgHeight, imgWidth] = size(img);

%% =========================
% 5. 预分配结果存储空间
%% =========================
% 使用 cell 数组存储每条线的 profile 和 peak 数据，因为长度可能不同
allProfiles  = cell(numLines, 1);
allDistances = cell(numLines, 1);
allPeakVals  = cell(numLines, 1);
allPeakLocs  = cell(numLines, 1);

% 统计结果数组
peakMean  = zeros(numLines, 1); % 峰值平均强度
peakVar   = zeros(numLines, 1); % 峰值方差
peakStd   = zeros(numLines, 1); % 峰值标准差
peakCount = zeros(numLines, 1); % 找到的峰(原子)数量

lineMean  = zeros(numLines, 1); % 整条线的平均强度(含背景)

%% =========================
% 6. 核心循环：处理每一条线
%% =========================
% 准备一个图窗用于显示带框的原图
figImg = figure('Name', 'Image with Line Scans', 'Color', 'w', 'Position', [100, 100, 800, 800]);
imagesc(img); colormap(gray); axis image; hold on;
colorOrder = lines(numLines); % 为每条线分配不同颜色

for i = 1:numLines
    % 解析当前线段参数
    x1 = lines_params(i, 1);
    y1 = lines_params(i, 2);
    L  = lines_params(i, 3);
    R  = lines_params(i, 4);
    W  = lines_params(i, 5);
    
    % 根据角度计算终点 (沿用原代码的Y方向翻转逻辑)
    x2 = x1 + L * cosd(R);
    y2 = y1 - L * sind(R);
    
    nSamples = round(L) + 1;
    nWidthSamples = round(W) + 1;
    distanceAxis = linspace(0, L, nSamples).';
    
    % 检查是否越界并警告
    if any([x1, x2] < 1) || any([x1, x2] > imgWidth) || any([y1, y2] < 1) || any([y1, y2] > imgHeight)
        warning('第 %d 条线超出图像边界，边缘处数据可能为 NaN。', i);
    end
    
    % 提取带宽度的线强度剖面 (调用末尾的局部函数)
    profile = getWideLineProfile(img, x1, y1, x2, y2, W, nSamples, nWidthSamples);
    
% 寻找峰值 (原子柱)
    [pks, locs] = findpeaks(profile, distanceAxis, ...
        'MinPeakDistance', minPeakDist, ...
        'MinPeakProminence', minPeakProm);
    
    % ========== 新增逻辑：剔除边缘假峰 ==========
    % 只保留那些距离起点大于 edgeMargin，且距离终点 (L) 大于 edgeMargin 的峰
    validIdx = (locs > edgeMargin) & (locs < (L - edgeMargin));
    pks  = pks(validIdx);
    locs = locs(validIdx);
    % ===========================================
    
    % 存储数据
    allProfiles{i}  = profile(:);
    allDistances{i} = distanceAxis(:);
    allPeakVals{i}  = pks(:);
    allPeakLocs{i}  = locs(:);
    
    % ==============================================
    % ★ 计算统计学参数 (平均值和方差) ★
    % ==============================================
    peakCount(i) = numel(pks);
    if peakCount(i) > 0
        peakMean(i) = mean(pks);       % 峰强度的平均值
        peakVar(i)  = var(pks);        % 峰强度的方差
        peakStd(i)  = std(pks);        % 峰强度的标准差
    else
        peakMean(i) = NaN; peakVar(i) = NaN; peakStd(i) = NaN;
    end
    
    lineMean(i) = mean(profile, 'omitnan'); % 整条取样线的平均强度
    
    % --- 在原图上画出提取框 ---
    [rectX, rectY] = getProfileRectangle(x1, y1, x2, y2, W);
    c = colorOrder(i, :);
    
    % 画中心线、起点、终点
    plot([x1 x2], [y1 y2], '-', 'Color', c, 'LineWidth', 1.5);
    plot(x1, y1, 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 6);
    text(x1, y1-20, sprintf('L%d', i), 'Color', c, 'FontSize', 12, 'FontWeight', 'bold'); % 标号
    
    % 画线宽矩形框
    patch(rectX, rectY, c, 'FaceAlpha', 0.15, 'EdgeColor', c, 'LineWidth', 1);
end
title('Image with Overlaid Integration Boxes');
hold off;

%% =========================
% 7. 打印统计结果到控制台，并导出 CSV 表格
%% =========================
% 创建 MATLAB 数据表 (Table) 以便直观查看和保存
Line_ID = (1:numLines)';
resultsTable = table(Line_ID, peakCount, peakMean, peakVar, peakStd, lineMean, ...
    'VariableNames', {'Line_Index', 'Num_Atoms', 'Peak_Mean', 'Peak_Variance', 'Peak_StdDev', 'TotalLine_Mean'});

disp('---------------------------------------------------------');
disp('                    强度线扫统计结果                      ');
disp('---------------------------------------------------------');
disp(resultsTable);

% 导出为 CSV
outCsvName = 'LineScans_Statistics.csv';
writetable(resultsTable, outCsvName);
fprintf('\n统计结果已保存至: %s\n', fullfile(pwd, outCsvName));

%% =========================
% 8. 可视化：所有线扫强度曲线对比
%% =========================
figProfiles = figure('Name', 'Intensity Line Profiles', 'Color', 'w', 'Position', [150, 150, 1000, 600]);
hold on;
for i = 1:2
    c = colorOrder(i, :);
    
    % 画线扫曲线
    plot(allDistances{i}, allProfiles{i}, '-', 'Color', c, 'LineWidth', 1.5, 'DisplayName', sprintf('Line %d', i));
    
    % 在曲线上标出找的峰
    plot(allPeakLocs{i}, allPeakVals{i}, 'v', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 6, 'HandleVisibility', 'off');
    
    % 画出该线的平均峰值水平线 (虚线)
    if ~isnan(peakMean(i))
        yline(peakMean(i), '--', 'Color', c, 'LineWidth', 1, 'HandleVisibility', 'off');
    end
end
xlabel('Distance (pixels)', 'FontSize', 12);
ylabel('Intensity', 'FontSize', 12);
title('Intensity Profiles & Identified Peaks', 'FontSize', 14);
legend('Location', 'best');
grid on;
box on;
hold off;

%% =========================
% 9. 可视化：每条线的原子峰平均值及误差条 (标准差)
%% =========================
figStats = figure('Name', 'Peak Statistics', 'Color', 'w', 'Position', [200, 200, 800, 500]);
errorbar(Line_ID, peakMean, peakStd, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'auto');
set(gca, 'XTick', Line_ID);
xlabel('Line Index', 'FontSize', 12);
ylabel('Average Peak Intensity', 'FontSize', 12);
title('Average Atomic Column Intensity with Error Bars (StdDev)', 'FontSize', 14);
grid on;
box on;

%% =========================
% 10. 汇总所有峰强度到一个矩阵并导出
%% =========================
% 1. 找出所有线中包含的最多峰的数量，用来确定矩阵的行数
maxNumPeaks = max(peakCount);

% 2. 预分配一个全为 NaN (空值) 的矩阵
% 行数 = 最多原子数，列数 = 线段数量
peakIntensityMatrix = nan(maxNumPeaks, numLines);

% 3. 循环把每条线提取出来的峰强度，填入矩阵对应的列中
for i = 1:numLines
    nPk = peakCount(i); % 当前线找出来的峰的数量
    if nPk > 0
        % 把当前线的峰值按列依次填入，多出来的行保持为 NaN
        peakIntensityMatrix(1:nPk, i) = allPeakVals{i}; 
    end
end

% 4. 打印矩阵看一下结果
disp('---------------------------------------------------------');
disp('           所有线段的峰强度矩阵 (空缺处为 NaN)             ');
disp('       (每一列代表一条线，每一行代表第几个原子峰)             ');
disp('---------------------------------------------------------');
disp(peakIntensityMatrix);

% 5. 将该矩阵保存为单独的 CSV 表格，极其方便直接拖入 Origin 或 Excel
outIntensityCsvName = 'All_Peak_Intensities_Matrix.csv';
writematrix(peakIntensityMatrix, outIntensityCsvName);
fprintf('\n★ 所有峰的强度矩阵已成功保存至: %s\n', fullfile(pwd, outIntensityCsvName));

%% 11. save the mat file
%mat_file_name=['X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\c03_n_t\#2_RF_intensity quantification\340 s_RP2 & RP1\#1_340 s_find position & intensity_MATLAB Gaussian_polish_adjust_sigma_output.mat'];
mat_file_name=[imagePath(1:end-3) 'mat'];
save(mat_file_name);
%% ============================================================
% 局部函数1：提取带宽线剖面（沿垂直方向平均）
%% ============================================================
function profile = getWideLineProfile(img, x1, y1, x2, y2, width, nSamples, nWidthSamples)
    dx = x2 - x1;
    dy = y2 - y1;
    len = hypot(dx, dy);

    nx = -dy / len;
    ny =  dx / len;

    offsets = linspace(-width/2, width/2, nWidthSamples);
    profMat = nan(nWidthSamples, nSamples);

    for i = 1:nWidthSamples
        ox = offsets(i) * nx;
        oy = offsets(i) * ny;

        xs = linspace(x1 + ox, x2 + ox, nSamples);
        ys = linspace(y1 + oy, y2 + oy, nSamples);

        profMat(i, :) = interp2(img, xs, ys, 'linear', NaN);
    end
    profile = mean(profMat, 1, 'omitnan');
end

%% ============================================================
% 局部函数2：生成线宽对应的矩形框（用于在图上画框）
%% ============================================================
function [rectX, rectY] = getProfileRectangle(x1, y1, x2, y2, width)
    dx = x2 - x1;
    dy = y2 - y1;
    len = hypot(dx, dy);

    nx = -dy / len;
    ny =  dx / len;

    ox = (width/2) * nx;
    oy = (width/2) * ny;

    p1 = [x1 + ox, y1 + oy];
    p2 = [x2 + ox, y2 + oy];
    p3 = [x2 - ox, y2 - oy];
    p4 = [x1 - ox, y1 - oy];

    rectX = [p1(1), p2(1), p3(1), p4(1)];
    rectY = [p1(2), p2(2), p3(2), p4(2)];
end