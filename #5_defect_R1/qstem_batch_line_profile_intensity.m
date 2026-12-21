clc;
clear;
close all;

%% =========================
% 1. 根目录（递归搜索所有子文件夹中的 showimage.tif / showimage.tiff）
%% =========================
rootDir = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#6_R2_2026.0702\#2_Response_point_to_point\#1_qstem\e01_220 nm\#3_第2套数据';

%% =========================
% 2. 线段参数（来自QSTEM截图）_第一套数据
%% =========================
x1 = 648;          % 起点 X
y1 = 1144;         % 起点 Y
L  = 1431.71;      % 长度
R  = -54.32;       % QSTEM中的角度（degree）
W  = 30;           % 线宽（像素）

% ===== 关键修正：不是旋转90°，而是Y方向翻转 =====
x2 = x1 + L * cosd(R);
y2 = y1 - L * sind(R);

% 采样点数
nSamples = round(L) + 1;

% 垂直于线方向的采样条数（带宽平均）
nWidthSamples = round(W) + 1;

%% =========================
% 2. 线段参数（来自QSTEM截图）_第二套数据
%% =========================
x1 = 1005;          % 起点 X
y1 = 1144;         % 起点 Y
L  = 1431.71;      % 长度
R  = -54.32;       % QSTEM中的角度（degree）
W  = 30;           % 线宽（像素）

% ===== 关键修正：不是旋转90°，而是Y方向翻转 =====
x2 = x1 + L * cosd(R);
y2 = y1 - L * sind(R);

% 采样点数
nSamples = round(L) + 1;

% 垂直于线方向的采样条数（带宽平均）
nWidthSamples = round(W) + 1;

%% =========================
% 2. 线段参数（来自QSTEM截图）_第一套数据—_6 7 列
%% =========================
x1 = 1237;          % 起点 X
y1 = 1979;         % 起点 Y
L  = 396.618;      % 长度
R  = -52.58;       % QSTEM中的角度（degree）
W  = 30;           % 线宽（像素）

% ===== 关键修正：不是旋转90°，而是Y方向翻转 =====
x2 = x1 + L * cosd(R);
y2 = y1 - L * sind(R);

% 采样点数
nSamples = round(L) + 1;

% 垂直于线方向的采样条数（带宽平均）
nWidthSamples = round(W) + 1;

%% =========================
% 2. 线段参数（来自QSTEM截图）_第二套数据—_6 7 列
%% =========================
x1 = 1586;          % 起点 X
y1 = 1984;         % 起点 Y
L  = 396.618;      % 长度
R  = -52.58;       % QSTEM中的角度（degree）
W  = 30;           % 线宽（像素）

% ===== 关键修正：不是旋转90°，而是Y方向翻转 =====
x2 = x1 + L * cosd(R);
y2 = y1 - L * sind(R);

% 采样点数
nSamples = round(L) + 1;

% 垂直于线方向的采样条数（带宽平均）
nWidthSamples = round(W) + 1;

%% =========================
% 3. 峰提取参数（可根据实际情况调整）
%% =========================
minPeakDist = 120;     % 峰之间最小距离（pixel）
minPeakProm = 5;      % 最小峰突出度

%% =========================
% 4. 搜索所有 showimage.tif / showimage.tiff
%% =========================
files1 = dir(fullfile(rootDir, '**', 'showimage.tif'));
files2 = dir(fullfile(rootDir, '**', 'showimage.tiff'));
files = [files1; files2];

if isempty(files)
    error('在路径下没有找到任何 showimage.tif / showimage.tiff 文件。');
end

fprintf('共找到 %d 个 showimage 文件。\n', numel(files));

%% =========================
% 5. 距离坐标（列向量）
%% =========================
distanceAxis = linspace(0, L, nSamples).';

%% =========================
% 6. 预分配
%% =========================
nFiles = numel(files);

allProfiles = nan(nFiles, nSamples);   % 每行一个profile
filePaths    = strings(nFiles, 1);

% 峰位置、峰强度用cell保存（因为每张图峰数可能不同）
allPeakLocs = cell(nFiles, 1);
allPeakVals = cell(nFiles, 1);

%% =========================
% 7. 先检查第一张图的线位置
%% =========================
firstFile = fullfile(files(1).folder, files(1).name);
img0 = imread(firstFile);

if ndims(img0) == 3
    img0 = rgb2gray(img0);
end
img0 = double(img0);

[rectX0, rectY0] = getProfileRectangle(x1, y1, x2, y2, W);

figure('Color','w');
imagesc(img0);
colormap(gray);
axis image;
hold on;

plot([x1 x2], [y1 y2], 'r-', 'LineWidth', 2);
plot(x1, y1, 'go', 'MarkerSize', 8, 'LineWidth', 1.5);
plot(x2, y2, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
patch(rectX0, rectY0, 'y', 'FaceAlpha', 0.2, 'EdgeColor', 'y', 'LineWidth', 1.2);

title(sprintf('Check first image: %s', files(1).name), 'Interpreter', 'none');

%% =========================
% 8. 批量处理
%% =========================
for k = 1:nFiles
    filePath = fullfile(files(k).folder, files(k).name);
    filePaths(k) = string(filePath);

    fprintf('(%d/%d) 处理: %s\n', k, nFiles, filePath);

    % 读图
    img = imread(filePath);

    % 如果是RGB，转灰度
    if ndims(img) == 3
        img = rgb2gray(img);
    end

    % 转double
    img = double(img);

    % 检查线是否超出范围
    [h, w] = size(img);
    if any([x1, x2] < 1) || any([x1, x2] > w) || any([y1, y2] < 1) || any([y1, y2] > h)
        warning('文件 %s 的线段可能超出图像范围，结果中边界处可能出现 NaN。', files(k).name);
    end

    % 提取带宽 line profile
    profile = getWideLineProfile(img, x1, y1, x2, y2, W, nSamples, nWidthSamples);
    allProfiles(k, :) = profile(:).';

    % ===== 提取峰位置和峰强度 =====
    [pks, locs] = findpeaks(profile, distanceAxis, ...
        'MinPeakDistance', minPeakDist, ...
        'MinPeakProminence', minPeakProm);

    allPeakLocs{k} = locs(:);   % 列向量
    allPeakVals{k} = pks(:);    % 列向量

    % ===== 保存带线段检查图 =====
    [rectX, rectY] = getProfileRectangle(x1, y1, x2, y2, W);

    fig = figure('Visible', 'off', 'Color', 'w');
    imagesc(img);
    colormap(gray);
    axis image;
    hold on;

    % 主线
    plot([x1 x2], [y1 y2], 'r-', 'LineWidth', 2);

    % 起点和终点
    plot(x1, y1, 'go', 'MarkerSize', 8, 'LineWidth', 1.5);
    plot(x2, y2, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);

    % 宽度框
    patch(rectX, rectY, 'y', ...
        'FaceAlpha', 0.20, ...
        'EdgeColor', 'y', ...
        'LineWidth', 1.2);

    title(sprintf('Line check: %s', files(k).name), 'Interpreter', 'none');

    % 保存到当前showimage.tif所在文件夹
    [~, name, ~] = fileparts(files(k).name);
    outImgPath = fullfile(files(k).folder, [name, '_linecheck.png']);

    exportgraphics(fig, outImgPath, 'Resolution', 200);
    close(fig);
end

%% =========================
% 9. 输出所有 line profile 的 XY 总矩阵
% 格式：
% [x1 y1 blank x2 y2 blank x3 y3 ...]
%% =========================
nColsXY = nFiles * 3 - 1;
combinedXYMatrix = nan(nSamples, nColsXY);

for k = 1:nFiles
    colStart = (k-1) * 3 + 1;
    combinedXYMatrix(:, colStart)     = distanceAxis;         % X列
    combinedXYMatrix(:, colStart + 1) = allProfiles(k, :).';  % Y列
    % colStart+2 空列
end

outXYCsv = fullfile(rootDir, 'batch_line_profiles_xy_combined.csv');
writematrix(combinedXYMatrix, outXYCsv);

fprintf('已输出 line profile XY 总矩阵：\n%s\n', outXYCsv);

%% =========================
% 10. 输出峰位置 + 峰强度总矩阵
% 格式：
% [PeakX_1 PeakY_1 blank PeakX_2 PeakY_2 blank ...]
%% =========================
maxNumPeaks = max(cellfun(@numel, allPeakVals));
nColsPeakXY = nFiles * 3 - 1;
peakXYMatrix = nan(maxNumPeaks, nColsPeakXY);

for k = 1:nFiles
    colStart = (k-1) * 3 + 1;
    nPk = numel(allPeakVals{k});

    peakXYMatrix(1:nPk, colStart)     = allPeakLocs{k};   % 峰位置
    peakXYMatrix(1:nPk, colStart + 1) = allPeakVals{k};   % 峰强度
    % 空列保留NaN
end

outPeakXYCsv = fullfile(rootDir, 'batch_peak_positions_intensities.csv');
writematrix(peakXYMatrix, outPeakXYCsv);

fprintf('已输出峰位置+峰强度矩阵：\n%s\n', outPeakXYCsv);

%% =========================
% 11. 输出只有峰强度的总矩阵
% 格式：
% [I_1 blank I_2 blank I_3 ...]
%% =========================
nColsPeakI = nFiles * 2 - 1;
peakIMatrix = nan(maxNumPeaks, nColsPeakI);

for k = 1:nFiles
    colStart = (k-1) * 2 + 1;
    nPk = numel(allPeakVals{k});

    peakIMatrix(1:nPk, colStart) = allPeakVals{k};
    % 空列保留NaN
end

outPeakICsv = fullfile(rootDir, 'batch_peak_intensities_only.csv');
writematrix(peakIMatrix, outPeakICsv);

fprintf('已输出仅峰强度矩阵：\n%s\n', outPeakICsv);

%% =========================
% 12. 可视化：前几条line profile
%% =========================
figure('Color', 'w');
hold on;
nShow = min(10, size(allProfiles,1));
for i = 1:nShow
    plot(distanceAxis, allProfiles(i,:), 'LineWidth', 1);
end
xlabel('Distance (pixel)');
ylabel('Intensity');
title(sprintf('First %d line profiles', nShow));
box on;

%% =========================
% 图1：所有 line profile 叠加图
%% =========================
figure('Color','w');
hold on;

colors = lines(nFiles);   % 自动生成不同颜色

for k = 1:nFiles
    plot(distanceAxis, allProfiles(k,:), ...
        'Color', colors(k,:), ...
        'LineWidth', 1.5);
end

xlabel('Distance (pixel)');
ylabel('Intensity');
title('All line profiles');
box on;

%% =========================
% 图2：所有峰点叠加图
%% =========================
figure('Color','w');
hold on;

markers = {'o','s','d','^','v','>','<','p','h','x','+'};

for k = 1:nFiles
    mk = markers{mod(k-1,length(markers))+1};

    plot(allPeakLocs{k}, allPeakVals{k}, ...
        mk, ...
        'Color', colors(k,:), ...
        'MarkerSize', 8, ...
        'LineWidth', 1.5);
end

xlabel('Distance (pixel)');
ylabel('Peak Intensity');
title('All detected peaks from all line profiles');
box on;

%% =========================
% 图3：按峰序号展示所有峰强度分布
%% =========================
figure('Color','w');
hold on;

for k = 1:nFiles
    nPk = numel(allPeakVals{k});
    mk = markers{mod(k-1,length(markers))+1};

    plot(1:nPk, allPeakVals{k}, ...
        ['-' mk], ...
        'Color', colors(k,:), ...
        'MarkerSize', 7, ...
        'LineWidth', 1.2);
end

xlabel('Peak index');
ylabel('Peak Intensity');
title('Peak intensity distribution of all line profiles');
box on;


%% =========================
% 21. 计算第6个峰 / 第7个峰 的比值
%% =========================
ratio_6_over_7 = nan(nFiles, 1);

for k = 1:nFiles
    if numel(allPeakVals{k}) >= 7
        ratio_6_over_7(k) = allPeakVals{k}(6) / allPeakVals{k}(7);
    else
        warning('第 %d 个文件峰数少于7，结果记为 NaN。', k);
    end
end

%% =========================
% 22. 保存比值矩阵
%% =========================
ratioMatrix = ratio_6_over_7;   % 列向量

outRatioCsv = fullfile(rootDir, 'ratio_peak6_over_peak7.csv');
writematrix(ratioMatrix, outRatioCsv);

fprintf('已输出第6峰/第7峰比值矩阵：\n%s\n', outRatioCsv);

%% =========================
% 23. 画图：第6峰/第7峰比值
%% =========================
figure('Color','w');
plot(1:nFiles, ratio_6_over_7, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 7);
xlabel('Profile index');
ylabel('Peak 6 / Peak 7');
title('Ratio of 6th peak to 7th peak');
box on;
%% =========================
% 13. 可视化：平均 profile
%% =========================
meanProfile = mean(allProfiles, 1, 'omitnan');

figure('Color', 'w');
plot(distanceAxis, meanProfile, 'k-', 'LineWidth', 2);
xlabel('Distance (pixel)');
ylabel('Mean Intensity');
title('Mean line profile of all images');
box on;

%% =========================
% 14. 可选：平均profile的峰
%% =========================
[meanPks, meanLocs] = findpeaks(meanProfile, distanceAxis, ...
    'MinPeakDistance', minPeakDist, ...
    'MinPeakProminence', minPeakProm);

meanPeakMatrix = nan(numel(meanPks), 2);
meanPeakMatrix(:,1) = meanLocs(:);
meanPeakMatrix(:,2) = meanPks(:);

outMeanPeakCsv = fullfile(rootDir, 'mean_profile_peak_positions_intensities.csv');
writematrix(meanPeakMatrix, outMeanPeakCsv);

fprintf('已输出平均profile峰位置+峰强度：\n%s\n', outMeanPeakCsv);

%% ============================================================
% 局部函数1：提取带宽线剖面（沿垂直方向平均）
%% ============================================================
function profile = getWideLineProfile(img, x1, y1, x2, y2, width, nSamples, nWidthSamples)
    % 线方向向量
    dx = x2 - x1;
    dy = y2 - y1;
    len = hypot(dx, dy);

    % 单位法向量（垂直于线）
    nx = -dy / len;
    ny =  dx / len;

    % 沿宽度方向的偏移
    offsets = linspace(-width/2, width/2, nWidthSamples);

    % 累积所有偏移线的profile
    profMat = nan(nWidthSamples, nSamples);

    for i = 1:nWidthSamples
        ox = offsets(i) * nx;
        oy = offsets(i) * ny;

        xs = linspace(x1 + ox, x2 + ox, nSamples);
        ys = linspace(y1 + oy, y2 + oy, nSamples);

        % 双线性插值采样
        profMat(i, :) = interp2(img, xs, ys, 'linear', NaN);
    end

    % 对宽度方向平均
    profile = mean(profMat, 1, 'omitnan');
end

%% ============================================================
% 局部函数2：生成线宽对应的矩形框，用于可视化检查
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