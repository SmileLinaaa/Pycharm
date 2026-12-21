% 选 input / output
[inFile,inPath] = uigetfile('*.cfg','选择 input.cfg');
if isequal(inFile,0), error('未选择输入文件'); end
inputFull = fullfile(inPath,inFile);

[outFile,outPath] = uiputfile('*.cfg','保存为 output_with_dwf_occ.cfg');
if isequal(outFile,0), error('未选择输出文件'); end
outputFull = fullfile(outPath,outFile);

% ===== 你填这些值 =====
dwfSb=0.025; dwfBi=0.025; dwfTe1=0.011; dwfTe2=0.020;
occSb=1.0;   occBi=1.0;   occTe1=1.0;   occTe2=1.0;

zRef = [0.05105;0.36664;0.62993;0.94414;0.20903;0.47176;0.78604];
teLabelRef = ["Te1";"Te1";"Te1";"Te1";"Te2";"Te2";"Te2"];
tol = 0.03;

% 跑
add_dwf_occ_cfg_by_zmap(inputFull, outputFull, ...
    dwfSb, dwfBi, dwfTe1, dwfTe2, ...
    occSb, occBi, occTe1, occTe2, ...
    zRef, teLabelRef, tol);