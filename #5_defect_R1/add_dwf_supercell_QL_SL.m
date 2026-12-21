%% Batch add DWF for all .cfg under a root folder
clear; clc;

%% ===== 0) 根目录 =====
rootPath = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\b04_antisite';

%% ===== 1) 模式 =====
mode = "B";   % "U" 或 "B"

%% ===== 2) 是否跳过已生成文件 =====
skipExisting = true;   % true = 跳过   false = 覆盖重新生成

%% ===== 3) Ueq + 温度 =====
UeqSb  = 0.025;
UeqBi  = 0.025;
UeqTe1 = 0.011;
UeqTe2 = 0.020;
tempK  = 300;

%% ===== 3) Ueq + 温度 =====Te1=Te2
UeqSb  = 0.025;
UeqBi  = 0.025;
UeqTe1 = 0.020;
UeqTe2 = 0.020;
tempK  = 300;

%% ===== 3) Ueq + 温度 =====cbed
UeqSb  =  0.0163361;
UeqBi  =  0.0163361;
UeqTe1 =  0.0163361;
UeqTe2 =  0.0163361;
tempK  = 300;

%% ===== 4) Te1/Te2 映射 ===== vacancy
zRef = [0.05105;0.20903;0.36664;0.47176;0.62993;0.78604;0.94414];
teLabelRef = ["Te1";"Te2";"Te1";"Te1";"Te2";"Te2";"Te1"];
tol = 0.03;


%% ===== 4) Te1/Te2 映射 ===== antisite
zRef = [0.05105;0.20903;0.36664;0.47176;0.62993;0.78604;0.94414;0.29271;0.87257];
teLabelRef = ["Te1";"Te2";"Te1";"Te1";"Te2";"Te2";"Te1";"Te1";"Te1"];
tol = 0.03;

%% ===== 4) Te1/Te2 映射 ===== QL
zRef = [0.00000;0.11588;0.21745;0.33333;0.44921;0.55079;0.66667;0.78255;0.88412;1.00000];
teLabelRef = ["Te2";"Te1";"Te1";"Te2";"Te1";"Te1";"Te2";"Te1";"Te1";"Te2"];
tol = 0.03;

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

        add_dwf_cfg_by_zmap_UeqT( ...
            inputFile, outputFile, ...
            UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, ...
            zRef, teLabelRef, tol, mode);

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




%%
clear
clc

%% QL+SL_vacancy
basePath = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\b01_QSTEM_QL-SL\#4_QL+SL\25\#3_vacancy_u\d07_VTe_#15';

inputFullPath  = fullfile(basePath, 'd07_VTe_#15.cfg');
outputFullPath = fullfile(basePath, 'd07_VTe_#15_dwf.cfg');

%% Ueq + 温度
UeqSb  = 0.025;
UeqBi  = 0.025;      % <- 如果你确定 cfg 里没有 Bi，可以直接 []
UeqTe1 = 0.011;
UeqTe2 = 0.020;
tempK  = 300;

zRef = [0.05105;0.20903;0.36664;0.47176;0.62993;0.78604;0.94414];
teLabelRef = ["Te1";"Te2";"Te1";"Te1";"Te2";"Te2";"Te1"];
tol = 0.03;

%%
mode = "U";   % "U" 或 "B"
add_dwf_cfg_by_zmap_UeqT( ...
    inputFullPath, outputFullPath, ...
    UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, ...
    zRef, teLabelRef, tol, mode);


%%
clear
clc

%% QL+SL_antisite
basePath = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\b01_QSTEM_QL-SL\#4_QL+SL\25\#2_antisite\b07_SbTe_#15';

inputFullPath  = fullfile(basePath, 'b07_SbTe_#15.cfg');
outputFullPath = fullfile(basePath, 'b07_SbTe_#15_dwf.cfg');

%% Ueq + 温度
UeqSb  = 0.025;
UeqBi  = 0.025;      % <- 如果你确定 cfg 里没有 Bi，可以直接 []
UeqTe1 = 0.011;
UeqTe2 = 0.020;
tempK  = 300;

zRef = [0.05105;0.20903;0.36664;0.47176;0.62993;0.78604;0.94414;0.29271;0.87257];
teLabelRef = ["Te1";"Te2";"Te1";"Te1";"Te2";"Te2";"Te1";"Te1";"Te1"];
tol = 0.03;

%%
mode = "U";   % 或 "B"
add_dwf_cfg_by_zmap_UeqT( ...
    inputFullPath, outputFullPath, ...
    UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, ...
    zRef, teLabelRef, tol, mode);


%%
clear
clc

%% QL
basePath = 'X:\a01_PhD_work\a01_Cr_BST\a05_version5\#3_submit manuscript\#7_PRL_2025.1205\#4_R1_2026.0206\#2_Response_point_to_point\#2_QSTEM_QL-SL\#3_QL\25';

inputFullPath  = fullfile(basePath, 'Sb2Te3_Orthogonal_Bi.cfg');
outputFullPath = fullfile(basePath, 'Sb2Te3_Orthogonal_Bi_dwf.cfg');

%% Ueq + 温度
UeqSb  = 0.025;
UeqBi  = 0.025;      % <- 如果你确定 cfg 里没有 Bi，可以直接 []
UeqTe1 = 0.011;
UeqTe2 = 0.020;
tempK  = 300;

zRef = [0.00000;0.11588;0.21745;0.33333;0.44921;0.55079;0.66667;0.78255;0.88412;1.00000];
teLabelRef = ["Te2";"Te1";"Te1";"Te2";"Te1";"Te1";"Te2";"Te1";"Te1";"Te2"];
tol = 0.03;

%%
mode = "U";   % 或 "B"
add_dwf_cfg_by_zmap_UeqT( ...
    inputFullPath, outputFullPath, ...
    UeqSb, UeqBi, UeqTe1, UeqTe2, tempK, ...
    zRef, teLabelRef, tol, mode);