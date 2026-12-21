% ===== 选择输入/输出 cfg =====
[inFile,inPath] = uigetfile('*.cfg','选择 input.cfg');
if isequal(inFile,0), error('未选择输入文件'); end
inputCfg = fullfile(inPath,inFile);

[outFile,outPath] = uiputfile('*.cfg','保存输出 cfg');
if isequal(outFile,0), error('未选择输出文件'); end
outputCfg = fullfile(outPath,outFile);

%% ===== 类型1：Sb位点平均势场掺Bi =====
xBiOnSb = 0.50;

UeqSb  = 0.025;
UeqBi  = 0.025;
UeqTe1 = 0.011;
UeqTe2 = 0.020;

occTe1 = 1.0;
occTe2 = 1.0;

zRef = [0.05105;0.20903;0.36664;0.47176;0.62993;0.78604;0.94414];
teLabelRef = ["Te1";"Te2";"Te1";"Te1";"Te2";"Te2";"Te1"];
tol = 0.03;

cfg_type1_avgBi_on_Sb_Te1Te2_u_occ( ...
    inputCfg, outputCfg, ...
    xBiOnSb, ...
    UeqSb, UeqBi, UeqTe1, UeqTe2, ...
    occTe1, occTe2, ...
    zRef, teLabelRef, tol);