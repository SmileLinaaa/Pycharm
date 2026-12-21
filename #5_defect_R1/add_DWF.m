%% ====== 1. 选择输入文件 ======
[inputFile, inputPath] = uigetfile('*.cfg', '请选择 input.cfg 文件');
if isequal(inputFile,0)
    error('未选择输入文件');
end
inputFullPath = fullfile(inputPath, inputFile);

%% ====== 2. 选择输出文件 ======
[outputFile, outputPath] = uiputfile('*.cfg', '保存 output_with_dwf.cfg 为');
if isequal(outputFile,0)
    error('未选择输出文件位置');
end
outputFullPath = fullfile(outputPath, outputFile);

%% ====== 3. DWF 设置 ======
dwfSb  = 0.025;
dwfBi  = 0.025;
dwfTe1 = 0.011;
dwfTe2 = 0.020;

% ====== 4. z 映射 ======
zRef = [
    0.05105
    0.20903
    0.36664
    0.47176
    0.62993
    0.78604 
    0.94414 ];

teLabelRef = [
    "Te1"
    "Te2"
    "Te1"
    "Te1"
    "Te2"
    "Te2"
    "Te1" ];

tol = 0.03;

%% ====== 5. 调用函数 ======
add_dwf_cfg_by_zmap( ...
    inputFullPath, ...
    outputFullPath, ...
    dwfSb, dwfBi, dwfTe1, dwfTe2, ...
    zRef, teLabelRef, tol);

%%
inputFullPath  = input('请输入 input.cfg 完整路径: ','s');
outputFullPath = input('请输入 output.cfg 保存路径: ','s');

add_dwf_cfg_by_zmap( ...
    inputFullPath, ...
    outputFullPath, ...
    dwfSb, dwfBi, dwfTe1, dwfTe2, ...
    zRef, teLabelRef, tol);