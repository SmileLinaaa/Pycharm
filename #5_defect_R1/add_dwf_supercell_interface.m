%% Batch add DWF for all .cfg under a root folder
clear; clc;

%% ===== 0) 根目录 =====
rootPath = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\b05_interface';

%% ===== 1) 模式 =====
mode = "B";   % "U" 或 "B"

%% ===== 2) 是否跳过已生成文件 =====
skipExisting = true;   % true = 跳过   false = 覆盖重新生成

%% ===== 3) Ueq + 温度 =====
UeqCr  = 0.022;
%UeqCr  = 0.0166222;  %0.0166222*300/120;
UeqSb  = 0.025;
UeqBi  = 0.025;
UeqTe1 = 0.020; 
%UeqTe1 = 0.0150333;  %0.0150333*300/120;
UeqTe2 = 0.020;
tempK  = 300;

%% ===== 4) Te1/Te2 分类阈值 =====
zThreshold = 0.6;   % z > 0.6 -> Te1, else Te2

%% ===== 5) 搜索所有 cfg =====
cfgList = dir(fullfile(rootPath,'**','*.cfg'));

fprintf('Found %d cfg files\n\n', numel(cfgList));

nOK = 0;
nSkip = 0;
nFail = 0;

for k = 1:numel(cfgList)

    inputFile = fullfile(cfgList(k).folder,cfgList(k).name);

    % 跳过已经生成的 dwf 文件
    if endsWith(cfgList(k).name,"_dwf_U.cfg","IgnoreCase",true) || ...
       endsWith(cfgList(k).name,"_dwf_B.cfg","IgnoreCase",true)
        nSkip = nSkip + 1;
        continue
    end

    [~,name,ext] = fileparts(inputFile);

    outputFile = fullfile(cfgList(k).folder, ...
        sprintf('%s_dwf_%s%s',name,mode,ext));

    % ===== 是否跳过已有文件 =====
    if skipExisting && isfile(outputFile)
        fprintf('[SKIP] %s\n',outputFile);
        nSkip = nSkip + 1;
        continue
    end

    try

        add_dwf_cfg_by_zmap_UeqT_interface( ...
            inputFile, outputFile, ...
            UeqCr, UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, ...
            zThreshold, mode);

        fprintf('[OK] %s -> %s\n',cfgList(k).name,outputFile);

        nOK = nOK + 1;

    catch ME

        fprintf(2,'[FAIL] %s\n',cfgList(k).name);
        fprintf(2,'       %s\n',ME.message);

        nFail = nFail + 1;

    end

end

fprintf('\n========== SUMMARY ==========\n');
fprintf('Generated : %d\n',nOK);
fprintf('Skipped   : %d\n',nSkip);
fprintf('Failed    : %d\n',nFail);
fprintf('=============================\n');
