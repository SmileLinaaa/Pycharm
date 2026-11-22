# -*- coding: utf-8 -*-
"""
原位 HAADF-STEM 原子列强度分析 —— PyCharm / MATLAB 式 # %% 分节交互版本
=================================================================
源脚本：用户提供的“粘贴的文本 (1).txt”
参考函数：Code_path.rar 中的 refine_atomic_columns.m / fmgaussfit_improved.m

在 PyCharm 中使用（独立 GUI 子进程修复版）：
    1. 在 Python Console 中按顺序执行第 00、01、02、03 ... 节。
       若出现 Run Cell / 运行单元按钮，可直接逐节执行。
       否则选中某一节的内容，按 Alt+Shift+E 在 Python 控制台执行。
    2. 必须始终使用【同一个 Python Console】；普通 Run File 不会保留变量。
    3. 不要只运行第 07 节，除非已执行前面的依赖步骤。
    4. GUI 通过 STEM_gui_worker.py 在独立进程主线程运行；拖动选框 Enter 确认。
    5. 请把本文件和 STEM_gui_worker.py 放在同一个 PyCharm 项目目录。

安装依赖（在 PyCharm 终端 PowerShell 中执行）：
    & "X:\\c02_Pycharm_code\\b01_STEM_Quantification\\.venv\\Scripts\\python.exe" -m pip install numpy scipy matplotlib scikit-image tifffile ncempy

注意：
    * 本程序中的图像坐标和 pos_refined 使用 Python 的 0-based 坐标。
    * MAT 文件另存 MATLAB 1-based 坐标，避免与原 MATLAB 脚本混淆。
    * 自动定位的模型为原 fmgaussfit_improved.m 中的 7 参数椭圆高斯；
      手动添加的模型为原脚本中的 5 参数圆对称高斯。
    * lsqcurvefit / nlparci 的数值解和置信区间未严格复刻；请以相同
      原始图像对照 MATLAB 位置、峰强度、拟合残差后再用于定量科研结论。
"""


# %% 00. 导入库 + 配置路径和拟合参数（需在新 Python Console 中首先执行）
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import numpy as np
import matplotlib

# Python Console 内禁用 Tk GUI；GUI 统一交给单独启动的子进程处理。
# 这样可避免 PyDev Console 中 tkinter.__del__ 的跨线程报错。
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import convolve2d
from scipy.signal.windows import hann
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.io import savemat
from skimage.morphology import local_maxima
import tifffile

# 请保留前面已验证成功的 DM3 路径，或在这里替换为另一张图。
DM3_FILE_NAME = Path(
    r"X:\a01_PhD_work\a01_Cr_BST\a04_version4"
    r"\1.Figure_point to point\7.原图图像定量_最终版本"
    r"\4.Breakthrough & Nucleation\2.movie 0005_frame"
    r"\#.frame_53\20230710 0005 4.0 Mx STEM_53.dm3"
)
OUTPUT_DIR = Path(r"X:\a01_PhD_work\Python_STEM_analysis")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
# GUI 辅助文件需和当前 .py 一起放在项目中。
# 注意：逐节运行到 PyCharm Console 时 __file__ 不一定存在，故显式指定项目目录。
GUI_WORKER = Path(r"X:\c02_Pycharm_code\b01_STEM_Quantification\a01_STEM_分节交互版_GUI线程修复\STEM_gui_worker.py")


# MATLAB: ImageSum_R(1:1024, 200:700) ；Python 右端不包含，起点从 0 开始。
CROP_ROWS = (0, 1024)
CROP_COLS = (199, 700)
GAUSSIAN_KERNEL_SIZE = 20
GAUSSIAN_SIGMA = 1.0
EDGE = 2
FIT_RANGE = 3
TEST_RANGES = (2, 4, 6, 8)
# 对一小部分候选点试跑时改成 100；0 表示拟合全部候选点。
MAX_PEAKS = 0
DIST_THRESHOLD = 5.0
CMAP = "inferno"

# S 保存每一步的结果；重新执行第 00 节意味着主动重新开始。
S = {}
print("[00] 设置完成。下一步执行 [01] 函数定义，再执行 [02] 读取图像。")
print("控制台绘图后端:", matplotlib.get_backend(), "；独立窗口使用 TkAgg GUI 子进程")



# %% 01. 定义辅助函数（先执行一次；本节不处理图像）
def require(*keys):
    """检查顺序执行依赖，避免使用上次运行残留的数据。"""
    missing = [k for k in keys if k not in S]
    if missing:
        raise RuntimeError(f"缺少中间变量 {missing}。请先执行前面的相应小节。")


def clear_downstream(stage):
    """上游图像改变时，失效旧的拟合/强度/手动编辑结果。"""
    downstream = {
        "raw": ["fixed", "blurred", "analysis", "fft_roi", "fft_spectrum",
                "candidates", "fit", "positions", "intensities", "offset"],
        "fixed": ["blurred", "analysis", "fft_roi", "fft_spectrum",
                  "candidates", "fit", "positions", "intensities", "offset"],
        "blurred": ["analysis", "fft_roi", "fft_spectrum",
                    "candidates", "fit", "positions", "intensities", "offset"],
        "analysis": ["candidates", "fit", "positions", "intensities"],
        "candidates": ["fit", "positions", "intensities"],
    }
    for key in downstream.get(stage, []):
        S.pop(key, None)


def read_dm_image(path):
    if not path.is_file():
        raise FileNotFoundError(f"DM 文件不存在，请修改 DM3_FILE_NAME:\n{path}")
    try:
        from ncempy.io import dm
        data = np.asarray(dm.dmReader(str(path))["data"])
        print("DM 文件读取方式: ncempy")
    except Exception as e:
        print("ncempy 读取失败，尝试 HyperSpy:", e)
        import hyperspy.api as hs
        signal = hs.load(str(path), lazy=False)
        data = np.asarray(signal.data)
    while data.ndim > 2:
        data = data[0]
    if data.ndim != 2:
        raise ValueError(f"预期二维 STEM 图像，实际形状: {data.shape}")
    return data.astype(np.float64, copy=False)


def _run_gui(mode, image, title="", cmap=CMAP, points=None,
             show_axis=False, max_distance=8.0):
    """在新的 Python 主进程中显示 Matplotlib GUI，避免 PyCharm 控制台 Tk 线程问题。"""
    if not GUI_WORKER.is_file():
        raise FileNotFoundError(
            f"缺少 GUI 辅助文件：{GUI_WORKER}\n"
            "请将 STEM_gui_worker.py 与本分节文件放在同一个项目目录，"
            "或修改第 00 节 GUI_WORKER 路径。"
        )
    pts = (np.asarray(points, dtype=float).reshape(-1, 2)
           if points is not None else np.empty((0, 2), dtype=float))
    with tempfile.TemporaryDirectory(prefix="stem_gui_") as tmp:
        datafile = Path(tmp) / "gui_input.npz"
        resultfile = Path(tmp) / "gui_output.json"
        np.savez(datafile, image=np.asarray(image), points=pts,
                 mode=np.array(mode), title=np.array(title), cmap=np.array(cmap),
                 show_axis=np.array(bool(show_axis)),
                 max_distance=np.array(float(max_distance)))
        try:
            subprocess.run([sys.executable, str(GUI_WORKER),
                            str(datafile), str(resultfile)], check=True)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                "图形子进程没有成功结束。请查看终端中更早的 GUI 报错信息。"
            ) from exc
        if resultfile.exists():
            return json.loads(resultfile.read_text(encoding="utf-8"))
        return None


def show_image(image, title, cmap=CMAP, points=None, show_axis=False):
    """弹出独立 Matplotlib 窗口；关闭窗口后才继续当前小节。"""
    _run_gui("show", image, title, cmap, points, show_axis)


def select_rectangle(image, title="手动选取 ROI"):
    """左键拖动选区 + Enter 确认；取消则返回 None。"""
    response = _run_gui("rectangle", image, title)
    return tuple(response["roi"]) if response and response.get("roi") is not None else None


def gaussian_kernel(n, sigma):
    if n <= 0 or sigma <= 0:
        raise ValueError("核尺寸与 sigma 必须为正数")
    q = np.arange(n) - (n - 1) / 2
    xx, yy = np.meshgrid(q, q)
    k = np.exp(-(xx**2 + yy**2) / (2 * sigma**2))
    return k / k.sum()


def normalize_image(image):
    image = np.asarray(image, dtype=float)
    lo, hi = float(np.nanmin(image)), float(np.nanmax(image))
    if not np.isfinite(lo) or not np.isfinite(hi) or hi == lo:
        return np.zeros_like(image)
    return (image - lo) / (hi - lo)


def save_inferno(image, filename):
    # 匹配 MATLAB ind2rgb(round(mat2gray * 255), inferno(256)) 的离散调色索引。
    idx = np.rint(normalize_image(image) * 255).astype(np.uint8)
    palette = plt.get_cmap("inferno", 256)(np.arange(256))[:, :3]
    rgb = np.uint8(np.rint(palette[idx] * 255))
    tifffile.imwrite(str(filename), rgb)
    print("保存 inferno 图像:", filename)


def save_gray(image, filename, dpi=600):
    gray = np.rint(normalize_image(image) * 255).astype(np.uint8)
    tifffile.imwrite(str(filename), gray, resolution=(dpi, dpi),
                     resolutionunit="INCH")
    print("保存灰度 TIFF:", filename)


def compute_fft(region):
    region = np.asarray(region, float)
    if min(region.shape) < 3:
        raise ValueError("FFT 区域过小")
    z = region - region.mean()
    window = np.outer(hann(z.shape[0], sym=True), hann(z.shape[1], sym=True))
    magnitude = abs(np.fft.fftshift(np.fft.fft2(z * window)))
    if magnitude.max() > 0:
        magnitude /= magnitude.max()
    return magnitude


def find_local_maxima(image):
    mask = local_maxima(image, allow_borders=True)
    row, col = np.nonzero(mask)
    return np.column_stack((row, col))  # 0-based [row, col]


def gaussian2d_rotated(p, x, y):
    """七参数原 MATLAB 高斯: [A, angle_deg, sx, sy, x0, y0, background]。"""
    A, angle, sx, sy, x0, y0, b = p
    theta = np.deg2rad(angle)
    dx, dy = x - x0, y - y0
    u = dx*np.cos(theta) + dy*np.sin(theta)
    v = -dx*np.sin(theta) + dy*np.cos(theta)
    return b + A * np.exp(-(u / sx)**2 - (v / sy)**2)


def fit_one_peak(x, y, z):
    x, y, z = [np.asarray(a, dtype=float).ravel() for a in (x, y, z)]
    if z.size < 8 or not np.all(np.isfinite(z)):
        raise ValueError("拟合像素不足或包含无效值")
    zmax = float(z.max())
    zmin = float(z.min())
    bg = float(np.median(z) - np.std(z))
    start = np.array([max(zmax-bg, 1e-8), 1e-5, 5., 5.,
                      np.mean(x), np.mean(y), bg])
    lower = np.array([0., np.finfo(float).eps, 1e-6, 1e-6,
                      x.min()-2, y.min()-2, min(zmin/2, bg - abs(bg)*0.2 - 1e-8)])
    upper = np.array([np.inf, 180., np.inf, np.inf,
                      x.max()+2, y.max()+2, max(2*zmax, zmax + abs(zmax) + 1e-8)])
    # 与 MATLAB 使用同一初始值概念和拟合边界；这里保留可行性保护。
    start = np.maximum(start, lower + 1e-9)
    start = np.minimum(start, upper - 1e-9)
    result = least_squares(lambda p: gaussian2d_rotated(p, x, y)-z,
                           start, bounds=(lower, upper), method="trf",
                           max_nfev=500, xtol=1e-10, ftol=1e-10, gtol=1e-10)
    fitted = gaussian2d_rotated(result.x, x, y)
    return result.x, fitted, float(np.sum((fitted-z)**2))


def refine_atomic_columns(image, positions_rc, edge=2, fit_range=3, max_peak=0):
    """依据原 refine_atomic_columns.m 的圆形局部 ROI 拟合原子列。"""
    if max_peak <= 0:
        max_peak = len(positions_rc)
    positions_rc = np.asarray(positions_rc, dtype=int)[:max_peak]
    image1 = np.zeros_like(image, dtype=float)
    image2 = np.zeros_like(image, dtype=float)
    fitresult, pos_refined, resnorm = [], [], []
    h, w = image.shape
    for n, (row, col) in enumerate(positions_rc, start=1):
        # 坐标是 0-based; 相当于原脚本的 MATLAB 边缘规则。
        if row < edge-1 or col < edge-1 or row > h-edge or col > w-edge:
            continue
        r0, r1 = max(0, row-fit_range), min(h, row+fit_range+1)
        c0, c1 = max(0, col-fit_range), min(w, col+fit_range+1)
        rr, cc = np.mgrid[r0:r1, c0:c1]
        circle = ((rr-row)**2 + (cc-col)**2 <= fit_range**2)
        x, y = cc[circle].astype(float), rr[circle].astype(float)
        z = image[rr[circle], cc[circle]]
        try:
            p, fitted, err = fit_one_peak(x, y, z)
        except (ValueError, RuntimeError) as exc:
            print(f"第 {n} 个候选点拟合失败: {exc}")
            continue
        image1[rr[circle], cc[circle]] = z
        image2[rr[circle], cc[circle]] = fitted
        fitresult.append(p)
        pos_refined.append([p[4], p[5]])  # Python [x, y] 0-based
        resnorm.append(err)
        if n % 100 == 0:
            print(f"拟合进度: {n}/{len(positions_rc)}")
    return {"fitresult": fitresult,
            "pos_refined": np.asarray(pos_refined, dtype=float).reshape(-1, 2),
            "resnorm": np.asarray(resnorm, dtype=float),
            "image1": image1, "image2": image2}


def remove_weaker_nearby_points(positions, intensities, threshold):
    """同 MATLAB：以 |dx|、|dy| <= threshold 为邻域，保留强度最大者。"""
    if len(positions) == 0:
        return positions.copy(), intensities.copy()
    neighbor_ids = cKDTree(positions).query_ball_point(positions, r=threshold, p=np.inf)
    keep = np.array([not (intensities[i] < np.max(intensities[ids]))
                     for i, ids in enumerate(neighbor_ids)], dtype=bool)
    return positions[keep], intensities[keep]


def pick_one_point(image, title, points=None):
    """通过独立窗口左键选一个点；Enter / Esc 取消。"""
    response = _run_gui("pick", image, title, points=points)
    return tuple(response["point"]) if response and response.get("point") is not None else None


def manual_delete_points(image, positions, intensities, max_distance=8.0):
    """在独立 GUI 进程里多次点击选点，Enter 确认；Esc 放弃。"""
    if len(positions) == 0:
        return positions.copy(), intensities.copy()
    response = _run_gui("delete", image, "14. 手动删除原子列",
                        points=positions, max_distance=max_distance)
    if not response or response.get("delete_indices") is None:
        print("取消删除，原子列保持不变。")
        return positions.copy(), intensities.copy()
    indices = np.asarray(response["delete_indices"], dtype=int)
    keep = np.ones(len(positions), dtype=bool)
    keep[indices] = False
    print(f"手动删除: {len(indices)} 个；剩余: {keep.sum()} 个")
    return positions[keep], intensities[keep]


def fit_manual_peak(image, x_click, y_click):
    """原 MATLAB 手动添加的 5 参数圆对称模型: [A,x0,y0,sigma,bg]。"""
    row, col = int(round(y_click)), int(round(x_click))
    # 原 range=1.5、round(x_new) ± 1.5 最终近似取 ±2 个像素。
    r0, r1 = max(0, row-2), min(image.shape[0], row+3)
    c0, c1 = max(0, col-2), min(image.shape[1], col+3)
    yy, xx = np.mgrid[r0:r1, c0:c1]
    x, y = xx.ravel().astype(float), yy.ravel().astype(float)
    z = image[r0:r1, c0:c1].ravel().astype(float)
    if len(z) < 5 or np.max(z) <= 0:
        raise ValueError("手动选择的局部强度不足或靠近边界")

    def model(p):
        A, x0, y0, sigma, b = p
        return A * np.exp(-((x-x0)**2+(y-y0)**2)/(2*sigma**2)) + b

    upper_amp = max(2*float(z.max()), 1e-6)
    upper_bg = max(float(z.max()), 1e-6)
    low = np.array([0., c0, r0, 0.1, 0.])
    high = np.array([upper_amp, c1-1, r1-1, 1., upper_bg])
    if np.any(high <= low):
        raise ValueError("手动拟合区域太靠近图像边缘")
    guess = np.array([float(z.max()), x_click, y_click, 1., float(z.min())])
    guess = np.maximum(guess, low + 1e-9)
    guess = np.minimum(guess, high - 1e-9)
    fit = least_squares(lambda p: model(p)-z, guess, bounds=(low, high),
                        max_nfev=1000)
    return np.array([fit.x[1], fit.x[2]]), float(fit.x[0]+fit.x[4])


def manual_add_points(image, positions, intensities):
    """点击全图定位局部区域 → 在放大图中点击新峰 → 5 参数拟合。"""
    positions, intensities = positions.copy(), intensities.copy()
    while True:
        pt = pick_one_point(image,
                            "点击需要放大的原子列附近；按 Enter/Esc 结束添加",
                            points=positions)
        if pt is None:
            break
        x, y = pt
        x0 = max(0, int(round(x))-10)
        x1 = min(image.shape[1], int(round(x))+11)
        y0 = max(0, int(round(y))-10)
        y1 = min(image.shape[0], int(round(y))+11)
        sub = image[y0:y1, x0:x1]
        near = ((positions[:, 0] >= x0) & (positions[:, 0] < x1) &
                (positions[:, 1] >= y0) & (positions[:, 1] < y1))
        existing = positions[near]-np.array([x0, y0]) if np.any(near) else None
        new = pick_one_point(sub,
                             "放大区域：点击需要新增的峰中心；Enter/Esc 取消本次",
                             points=existing)
        if new is None:
            continue
        try:
            location, intensity = fit_manual_peak(image, new[0]+x0, new[1]+y0)
        except (ValueError, RuntimeError) as exc:
            print("本次拟合失败:", exc)
            continue
        positions = np.vstack([positions, location])
        intensities = np.append(intensities, intensity)
        print(f"添加原子列 x={location[0]:.3f}, y={location[1]:.3f}, "
              f"intensity={intensity:.6g}")
    return positions, intensities


def save_mat_result(path, image, positions, intensities, fit_result=None, offset=(0, 0)):
    """与 MATLAB 互操作：pos_refined 是 MATLAB 局部 1-based 坐标。"""
    positions = np.asarray(positions, dtype=float).reshape(-1, 2)
    intensities = np.asarray(intensities, dtype=float).reshape(-1, 1)
    shift = np.asarray(offset, dtype=float).reshape(1, 2)
    payload = {
        "ImageSum_R": image,
        "pos_refined": positions + 1,                 # MATLAB 1-based local [x,y]
        "pos_refined_python0": positions,             # Python 0-based local [x,y]
        "pos_original_python0": positions + shift,    # 原始 DM3 0-based [x,y]
        "pos_intensity": intensities,
        "image_offset_python0": shift,
        "coordinate_note": "pos_refined MATLAB local 1-based (x,y); "
                           "pos_refined_python0 Python local 0-based (x,y)",
    }
    if fit_result is not None:
        fits = np.empty((len(fit_result), 1), dtype=object)
        for k, p in enumerate(fit_result):
            fits[k, 0] = np.asarray(p, dtype=float).reshape(1, 7)
        payload["fitresult_N"] = fits
    savemat(str(path), payload, do_compression=True)
    print("保存 MAT:", path)


def save_csv_result(path, positions, intensities, offset=(0, 0)):
    shift = np.asarray(offset, float).reshape(1, 2)
    data = np.column_stack((positions, positions + shift, positions + 1,
                            intensities))
    np.savetxt(str(path), data, delimiter=",", fmt="%.8f", comments="",
               header="x_local_python0,y_local_python0,x_original_python0,"
                      "y_original_python0,x_local_matlab1,y_local_matlab1,intensity")
    print("保存 CSV:", path)

print("[01] 函数定义完成。现在可以执行第 [02] 节。")



# %% 01A.恢复已经保存的 MATLAB MAT 分析结果

import numpy as np
from scipy.io import loadmat
from pathlib import Path

# ======================================================
# 1. 指定之前保存的 MAT 文件
# ======================================================

mat_file = Path(
    r"X:\a01_PhD_work\Python_STEM_analysis"
    r"\02_final_positions_and_intensities.mat"
)

if not mat_file.is_file():
    raise FileNotFoundError(f"MAT 文件不存在: {mat_file}")

# ======================================================
# 2. 读取 MAT 文件
# ======================================================

data = loadmat(str(mat_file))

print("MAT 文件包含的变量：")
print([k for k in data.keys() if not k.startswith("__")])

# ======================================================
# 3. 恢复经过 Gaussian Blur 的图像矩阵
# ======================================================

S["analysis"] = np.asarray(
    data["ImageSum_R"],
    dtype=np.float64
)

S["blurred"] = S["analysis"].copy()

# ======================================================
# 4. 恢复精确原子列位置
# ======================================================

if "pos_refined_python0" in data:

    S["positions"] = np.asarray(
        data["pos_refined_python0"],
        dtype=float
    ).reshape(-1, 2)

else:

    # 兼容之前程序保存的 MATLAB 1-based 坐标
    S["positions"] = np.asarray(
        data["pos_refined"],
        dtype=float
    ).reshape(-1, 2) - 1

# ======================================================
# 5. 恢复原子列强度
# ======================================================

S["intensities"] = np.asarray(
    data["pos_intensity"],
    dtype=float
).ravel()

# ======================================================
# 6. 恢复裁剪坐标偏移
# ======================================================

if "image_offset_python0" in data:

    S["offset"] = tuple(
        np.asarray(
            data["image_offset_python0"]
        ).ravel()
    )

else:

    S["offset"] = (0, 0)

# ======================================================
# 7. 检查数据是否一致
# ======================================================

pos_refined = S["positions"]
pos_intensity = S["intensities"]
ImageSum_R = S["analysis"]

if len(pos_refined) != len(pos_intensity):
    raise ValueError("原子列位置与强度数量不一致")

print("\n========== 数据恢复成功 ==========")
print("图像尺寸：", ImageSum_R.shape)
print("原子列数量：", len(pos_refined))
print("强度数量：", len(pos_intensity))
print("平均原子列强度：", np.mean(pos_intensity))
print("最小原子列强度：", np.min(pos_intensity))
print("最大原子列强度：", np.max(pos_intensity))
print("=================================")

# ======================================================
# 8. 显示恢复的原子列位置
# ======================================================

show_image(
    S["analysis"],
    "Restored Gaussian Refined Positions",
    points=S["positions"]
)


# %% 02. 读取 DM3 图像（类似 MATLAB ReadDMFile）
print("读取 DM3:", DM3_FILE_NAME)
image_original = read_dm_image(DM3_FILE_NAME)
clear_downstream("raw")
S["raw"] = image_original
print("图像尺寸:", image_original.shape, "数据类型:", image_original.dtype)
show_image(image_original, "02. Original HAADF-STEM image")


# %% 03. 像素坐标裁剪（保留原始图像以供重新调整）
require("raw")
r0, r1 = CROP_ROWS
c0, c1 = CROP_COLS
image_crop = S["raw"][r0:r1, c0:c1].copy()
if not image_crop.size:
    raise ValueError("裁剪范围为空，请检查 CROP_ROWS / CROP_COLS")
clear_downstream("fixed")
S["fixed"] = image_crop
print("裁剪后的形状:", image_crop.shape)
show_image(image_crop, "03. Cropped image")


# %% 04. Gaussian Blur（调整 sigma 后可只重跑这一节）
require("fixed")
k = gaussian_kernel(GAUSSIAN_KERNEL_SIZE, GAUSSIAN_SIGMA)
# 与 MATLAB conv2(ImageSum_R, fspecial(...), 'same') 对应的卷积。
ImageSum_BL = convolve2d(S["fixed"], k, mode="same", boundary="fill", fillvalue=0.)
clear_downstream("blurred")
S["blurred"] = ImageSum_BL
S["analysis"] = ImageSum_BL.copy()
S["offset"] = (CROP_COLS[0], CROP_ROWS[0])  # (x_offset, y_offset)
ImageSum_R = S["analysis"]               # 方便沿用原 MATLAB 变量名
print(f"Gaussian kernel={GAUSSIAN_KERNEL_SIZE}, sigma={GAUSSIAN_SIGMA}")
show_image(ImageSum_R, "04. Gaussian blurred image")


# %% 05. 导出 inferno TIFF / 灰度 TIFF / 原始数值 TIFF
require("blurred")
save_inferno(S["blurred"], OUTPUT_DIR / "STEM_HAADF_inferno_crop.tif")
save_gray(S["blurred"], OUTPUT_DIR / "STEM_HAADF_gray_600dpi.tif")
# 额外保存数值图，避免 RGB/8bit 归一化后丢失原始强度单位。
tifffile.imwrite(str(OUTPUT_DIR / "STEM_HAADF_processed_float32.tif"),
                 S["blurred"].astype(np.float32))
print("数值 TIFF (float32) 已导出。")


# %% 06. 手动选区 FFT（可单独反复运行，取消不会影响后续分析）
require("blurred")
roi = select_rectangle(S["blurred"], "06. Select FFT ROI")
if roi is not None:
    x0, x1, y0, y1 = roi
    side = min(x1-x0, y1-y0)
    roi_square = (x0, x0+side, y0, y0+side)
    selected_region = S["blurred"][y0:y0+side, x0:x0+side]
    magnitude_spectrum = compute_fft(selected_region)
    S["fft_roi"] = roi_square
    S["fft_spectrum"] = magnitude_spectrum
    print("正方形 FFT 选区 (x0,x1,y0,y1):", roi_square)
    show_image(np.log1p(magnitude_spectrum), "06. FFT magnitude", cmap="gray")
    save_gray(np.log1p(magnitude_spectrum),
              OUTPUT_DIR / "FFT_magnitude_spectrum_600dpi.tif")
else:
    print("已取消 FFT 选区。已有图像/拟合数据不会改变。")


# %% 07. 选做：手动裁剪供原子列定位的图像（无需裁剪可直接跳过）
# 本节使用 Gaussian 图像作为基准，每次可重新选区，不会产生多重裁剪。
require("blurred")
roi = select_rectangle(S["blurred"], "07. Select ROI for atomic-column analysis")
if roi is not None:
    x0, x1, y0, y1 = roi
    clear_downstream("analysis")
    S["analysis"] = S["blurred"][y0:y1, x0:x1].copy()
    S["offset"] = (CROP_COLS[0]+x0, CROP_ROWS[0]+y0)
    ImageSum_R = S["analysis"]
    print("更新拟合分析图像:", ImageSum_R.shape)
    print("原始图像偏移 (x0,y0):", S["offset"])
    show_image(ImageSum_R, "07. Final analysis ROI")
else:
    print("未裁剪；现有分析图像保持不变。")


# %% 08. 寻找局部最大值（MATLAB imregionalmax）
require("analysis")
positions_rc = find_local_maxima(S["analysis"])
clear_downstream("candidates")
S["candidates"] = positions_rc
row, col = positions_rc[:, 0], positions_rc[:, 1]
print("局部最大值个数:", len(positions_rc))
show_image(S["analysis"], "08. Regional maxima",
           points=np.column_stack((col, row)))

# %% 08A. 改进的原子列局部最大值搜索

from scipy.ndimage import gaussian_filter
from skimage.feature import peak_local_max

require("analysis")

image = S["analysis"]

# -------------------------------
# 1. 去除缓慢变化的背景
# -------------------------------
background = gaussian_filter(image, sigma=4.0)

image_detect = image - background

# -------------------------------
# 2. 设置找点参数
# -------------------------------
MIN_DISTANCE = 2       # 相邻候选峰最小距离，单位 pixel
THRESHOLD_FACTOR = 0.05

threshold = THRESHOLD_FACTOR * np.std(image_detect)

# -------------------------------
# 3. 寻找局部最大值
# -------------------------------
positions_rc = peak_local_max(
    image_detect,
    min_distance=MIN_DISTANCE,
    threshold_abs=threshold,
    exclude_border=False
)

# -------------------------------
# 4. 保存结果
# -------------------------------
clear_downstream("candidates")

S["candidates"] = positions_rc

row = positions_rc[:, 0]
col = positions_rc[:, 1]

print("找到的候选原子列数:", len(positions_rc))

# -------------------------------
# 5. 显示找点结果
# -------------------------------
show_image(
    S["analysis"],
    "08. Improved atomic column detection",
    points=np.column_stack((col, row))
)


# %% 08B. 手动添加和删除原子列（Gaussian 拟合前）

import sys
import subprocess
import tempfile
from pathlib import Path
import numpy as np

require("analysis", "candidates")

# 参数
ADD_MIN_DISTANCE = 2.0
DELETE_CLICK_RADIUS = 12  # 屏幕像素

# ==========================================================
# 独立 GUI：避免 PyCharm Python Console 的 Tkinter 线程问题
# ==========================================================

_GUI_08B_EDIT = r'''
import sys
import numpy as np
import matplotlib

matplotlib.use("TkAgg", force=True)

import matplotlib.pyplot as plt
from matplotlib.widgets import Button

with np.load(sys.argv[1], allow_pickle=False) as data:
    image = data["image"]
    candidates = data["candidates"].astype(int).reshape(-1, 2)
    manual = data["manual"].astype(int).reshape(-1, 2)
    min_gap = float(data["min_gap"])
    delete_radius = float(data["delete_radius"])

manual_set = {tuple(p) for p in manual}

state = {
    "points": candidates[:, ::-1].astype(float).copy(),
    "manual_mask": np.array(
        [tuple(p) in manual_set for p in candidates],
        dtype=bool
    ),
    "history": [],
    "message": ""
}

# ==========================================================
# 1. 显示图像和候选点
# ==========================================================

fig, ax = plt.subplots(figsize=(11, 8))
fig.subplots_adjust(bottom=0.16)

ax.imshow(
    image,
    cmap="inferno",
    origin="upper",
    interpolation="nearest"
)

ax.set_aspect("equal")
ax.axis("off")

# 红圈：自动找到的原子列
red_artist, = ax.plot(
    [], [],
    "ro",
    markersize=4,
    fillstyle="none",
    markeredgewidth=0.7,
    linestyle="none"
)

# 绿色叉号：手动添加的原子列
green_artist, = ax.plot(
    [], [],
    "gx",
    markersize=6,
    markeredgewidth=1.4,
    linestyle="none"
)

def redraw(message=""):

    if message:
        state["message"] = message

    red = state["points"][~state["manual_mask"]]
    green = state["points"][state["manual_mask"]]

    red_artist.set_data(red[:, 0], red[:, 1])
    green_artist.set_data(green[:, 0], green[:, 1])

    ax.set_title(
        "Left: ADD | Right: DELETE | "
        "Wheel: ZOOM | Z: UNDO\n"
        f"Auto: {len(red)} | Manual: {len(green)} "
        f"| {state['message']}",
        fontsize=11
    )

    fig.canvas.draw_idle()


# ==========================================================
# 2. 保存历史操作，支持撤销
# ==========================================================

def remember():

    state["history"].append(
        (
            state["points"].copy(),
            state["manual_mask"].copy()
        )
    )


def undo(_=None):

    if state["history"]:

        state["points"], state["manual_mask"] = (
            state["history"].pop()
        )

        redraw("Previous change undone")

    else:
        redraw("Nothing to undo")


# ==========================================================
# 3. 鼠标左键添加、右键删除
# ==========================================================

def click(event):

    if event.inaxes is not ax:
        return

    if event.xdata is None or event.ydata is None:
        return

    # 避免在工具栏缩放或平移时误操作
    toolbar = fig.canvas.toolbar

    if toolbar is not None and toolbar.mode:
        return

    p = np.array(
        [event.xdata, event.ydata],
        dtype=float
    )

    points = state["points"]

    # ------------------------------------------------------
    # 左键：添加原子列
    # ------------------------------------------------------

    if event.button == 1:

        if len(points):

            distances = np.linalg.norm(
                points - p,
                axis=1
            )

            if np.min(distances) < min_gap:
                redraw("Too close to existing point")
                return

        remember()

        state["points"] = np.vstack(
            (points, p[None, :])
        )

        state["manual_mask"] = np.append(
            state["manual_mask"],
            True
        )

        redraw("Point added")

    # ------------------------------------------------------
    # 右键：删除最近的原子列
    # ------------------------------------------------------

    elif event.button == 3:

        if not len(points):
            return

        # 转换到屏幕像素坐标
        screen_xy = ax.transData.transform(points)

        distance = np.linalg.norm(
            screen_xy - np.array([event.x, event.y]),
            axis=1
        )

        idx = int(np.argmin(distance))

        if distance[idx] > delete_radius:
            redraw("Click closer to a marker")
            return

        remember()

        is_manual = bool(
            state["manual_mask"][idx]
        )

        state["points"] = np.delete(
            points,
            idx,
            axis=0
        )

        state["manual_mask"] = np.delete(
            state["manual_mask"],
            idx
        )

        if is_manual:
            redraw("Manual point deleted")
        else:
            redraw("Automatic point deleted")


# ==========================================================
# 4. 鼠标滚轮放大和缩小
# ==========================================================

def wheel(event):

    if event.inaxes is not ax:
        return

    if event.xdata is None or event.ydata is None:
        return

    factor = (
        0.8 if event.button == "up" else 1.25
    )

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()

    ax.set_xlim(
        event.xdata + (x0-event.xdata)*factor,
        event.xdata + (x1-event.xdata)*factor
    )

    ax.set_ylim(
        event.ydata + (y0-event.ydata)*factor,
        event.ydata + (y1-event.ydata)*factor
    )

    fig.canvas.draw_idle()


# ==========================================================
# 5. 坐标转换
# ==========================================================

def xy_to_rc(xy):

    # [x, y] -> [row, col]
    rc = np.rint(
        xy[:, ::-1]
    ).astype(int)

    rc[:, 0] = np.clip(
        rc[:, 0],
        0,
        image.shape[0]-1
    )

    rc[:, 1] = np.clip(
        rc[:, 1],
        0,
        image.shape[1]-1
    )

    return rc


# ==========================================================
# 6. 确认和取消
# ==========================================================

def confirm(_=None):

    rc = xy_to_rc(state["points"])

    np.savez_compressed(
        sys.argv[2],
        candidates=rc,
        manual_mask=state["manual_mask"]
    )

    plt.close(fig)


def cancel(_=None):
    plt.close(fig)


def key(event):

    if event.key in ("enter", "return"):
        confirm()

    elif event.key in ("escape", "esc"):
        cancel()

    elif event.key in ("z", "ctrl+z", "cmd+z"):
        undo()


# ==========================================================
# 7. 创建确认按钮
# ==========================================================

ok_button = Button(
    fig.add_axes([0.23, 0.04, 0.24, 0.07]),
    "Confirm / Enter"
)

cancel_button = Button(
    fig.add_axes([0.53, 0.04, 0.24, 0.07]),
    "Cancel / Esc"
)

ok_button.on_clicked(confirm)
cancel_button.on_clicked(cancel)

fig.canvas.mpl_connect(
    "button_press_event", click
)

fig.canvas.mpl_connect(
    "scroll_event", wheel
)

fig.canvas.mpl_connect(
    "key_press_event", key
)

redraw()

plt.show(block=True)
'''


# ==========================================================
# 8. 读取第08节的候选点
# ==========================================================

old_rc = np.asarray(
    S["candidates"],
    dtype=int
).reshape(-1, 2)

previous_manual = np.asarray(
    S.get(
        "candidates_manual",
        np.empty((0, 2), dtype=int)
    ),
    dtype=int
).reshape(-1, 2)

# 只保留仍在当前候选列表中的人工点
existing_set = {
    tuple(p) for p in old_rc
}

previous_manual = np.asarray(
    [
        p for p in previous_manual
        if tuple(p) in existing_set
    ],
    dtype=int
).reshape(-1, 2)


# ==========================================================
# 9. 启动独立 GUI 窗口
# ==========================================================

with tempfile.TemporaryDirectory(
    prefix="stem_08b_edit_"
) as td:

    folder = Path(td)

    source_file = folder / "before.npz"
    result_file = folder / "after.npz"

    np.savez_compressed(
        source_file,
        image=S["analysis"],
        candidates=old_rc,
        manual=previous_manual,
        min_gap=np.array(ADD_MIN_DISTANCE),
        delete_radius=np.array(DELETE_CLICK_RADIUS)
    )

    print("08B 手动编辑开始")
    print("左键：添加原子列")
    print("右键：删除原子列")
    print("滚轮：缩放")
    print("Z：撤销")
    print("Enter：确认")
    print("Esc：取消")

    subprocess.run(
        [
            sys.executable,
            "-c",
            _GUI_08B_EDIT,
            str(source_file),
            str(result_file)
        ],
        check=True
    )

    # ======================================================
    # 10. 接收手动修改后的候选点
    # ======================================================

    if not result_file.exists():

        print("已取消编辑，原候选点保持不变。")

    else:

        with np.load(
            result_file,
            allow_pickle=False
        ) as data:

            returned_rc = data[
                "candidates"
            ].astype(int).reshape(-1, 2)

            returned_mask = data[
                "manual_mask"
            ].astype(bool).reshape(-1)

        # 去除舍入后重复的像素候选点
        combined_list = []
        manual_list = []
        seen = set()

        for rc, is_manual in zip(
            returned_rc,
            returned_mask
        ):

            key = tuple(rc)

            if key in seen:
                continue

            seen.add(key)
            combined_list.append(rc)

            if is_manual:
                manual_list.append(rc)

        combined = np.asarray(
            combined_list,
            dtype=int
        ).reshape(-1, 2)

        manual_rc = np.asarray(
            manual_list,
            dtype=int
        ).reshape(-1, 2)

        changed = not np.array_equal(
            combined,
            old_rc
        )

        # 候选点变化后清除旧拟合数据
        if changed:
            clear_downstream("candidates")

        # 保存最终候选点
        S["candidates"] = combined

        # 保存手动添加点
        S["candidates_manual"] = manual_rc

        # 保持与第10节兼容
        positions_rc = combined

        print()
        print("========== 08B 编辑完成 ==========")

        print(
            "编辑前候选点数量:",
            len(old_rc)
        )

        print(
            "编辑后候选点数量:",
            len(combined)
        )

        print(
            "自动候选点数量:",
            len(combined)-len(manual_rc)
        )

        print(
            "手动补充点数量:",
            len(manual_rc)
        )

        print("=================================")

        if changed:
            print("候选点已经更新，请重新运行第10节。")

# %% 09. 选做：检查不同 Gaussian 拟合 range（结果仅用于比较，不修改正式数据）
# 注意：不同 range 的采样点个数不同，总残差不能简单视为公平模型选择依据。
require("analysis", "candidates")
print("拟合 range 候选:", TEST_RANGES)
range_scan = {}
for test_range in TEST_RANGES:
    tested = refine_atomic_columns(S["analysis"], S["candidates"],
                                   EDGE, test_range, MAX_PEAKS)
    range_scan[test_range] = tested
    err = tested["resnorm"]
    print(f"range={test_range}: success={len(err)}, "
          f"mean SSE/peak={np.mean(err) if err.size else float('nan'):.6g}")
    show_image(tested["image1"]-tested["image2"],
               f"09. Residual (range={test_range})", cmap="gray")
print("range 比较结束；正式拟合仍由 FIT_RANGE 参数控制。")


# %% 10. 正式二维高斯拟合（可以改 FIT_RANGE 后单独重跑）
require("analysis", "candidates")
fit_data = refine_atomic_columns(S["analysis"], S["candidates"],
                                 EDGE, FIT_RANGE, MAX_PEAKS)
S.pop("positions", None)
S.pop("intensities", None)
S["fit"] = fit_data
print("高斯拟合完成，成功拟合的原子列数:", len(fit_data["pos_refined"]))


# %% 11. 检查拟合残差，计算原子列位置与强度（A + background）
require("analysis", "fit")
fit_data = S["fit"]
pos_refined = fit_data["pos_refined"].copy()  # [x, y], Python 0-based
pos_intensity = np.asarray([p[0] + p[6] for p in fit_data["fitresult"]],
                           dtype=float)
S["positions"] = pos_refined
S["intensities"] = pos_intensity
row_gaussian = pos_refined[:, 1]
col_gaussian = pos_refined[:, 0]
print("pos_refined shape:", pos_refined.shape,
      "pos_intensity shape:", pos_intensity.shape)
show_image(fit_data["image1"]-fit_data["image2"],
           "11. Original - Gaussian fit residual", cmap="gray")
show_image(S["analysis"], "11. Refined atomic-column positions", points=pos_refined)


# %% 12. 保存初始拟合结果（清理重复点和手动校正之前）
require("analysis", "fit", "positions", "intensities", "offset")
save_mat_result(OUTPUT_DIR / "01_initial_fitted_positions.mat",
                S["analysis"], S["positions"], S["intensities"],
                fit_result=S["fit"]["fitresult"], offset=S["offset"])


# %% 13. 删除邻近区域强度较低的点（可调整 DIST_THRESHOLD）
require("analysis", "positions", "intensities")
# 反复运行此节不会恢复被删掉的点；想修改阈值，先重跑第 [11] 节。
old_count = len(S["positions"])
pos_refined, pos_intensity = remove_weaker_nearby_points(
    S["positions"], S["intensities"], DIST_THRESHOLD)
S["positions"], S["intensities"] = pos_refined, pos_intensity
print(f"去掉较弱重复点: {old_count} -> {len(pos_refined)}")
show_image(S["analysis"], "13. After nearby weaker-point removal", points=pos_refined)


# %% 14. 手动删除原子列（点击红圈，Enter 确认；Esc 取消）
require("analysis", "positions", "intensities")
pos_refined, pos_intensity = manual_delete_points(
    S["analysis"], S["positions"], S["intensities"])
S["positions"], S["intensities"] = pos_refined, pos_intensity
show_image(S["analysis"], "14. After manual deletion", points=pos_refined)


# %% 15. 手动增加原子列（全图点选 → 放大图点选 → 高斯拟合；Enter 结束）
require("analysis", "positions", "intensities")
pos_refined, pos_intensity = manual_add_points(
    S["analysis"], S["positions"], S["intensities"])
S["positions"], S["intensities"] = pos_refined, pos_intensity
print("当前总原子列数:", len(pos_refined))
show_image(S["analysis"], "15. Final positions", points=pos_refined)


# %% 14-15. 原子列手动增删 + Gaussian 精细拟合

import sys
import subprocess
import tempfile
from pathlib import Path
import numpy as np

require("analysis", "positions", "intensities")

# ======================================================
# 参数设置
# ======================================================

EDIT_MIN_DISTANCE = 1.5
DELETE_RADIUS_SCREEN = 12.0

# 与第10节相同的高斯拟合范围
REFINE_RANGE = FIT_RANGE

# 拟合中心允许偏离点击位置的最大距离（pixel）
MAX_FIT_SHIFT = 2.0

# 拟合完成后是否显示最终位置
SHOW_FINAL_AFTER_FIT = True


# ======================================================
# GUI：独立窗口，支持增删、缩放、平移和撤销
# ======================================================

_GUI_EDIT_FITTED = r'''
import sys
import numpy as np
import matplotlib

matplotlib.use("TkAgg", force=True)

import matplotlib.pyplot as plt
from matplotlib.widgets import Button

with np.load(sys.argv[1], allow_pickle=False) as d:
    image = d["image"]
    original_xy = d["positions"].astype(float).reshape(-1, 2)
    min_gap = float(d["min_gap"])
    delete_radius = float(d["delete_radius"])

h, w = image.shape

state = {
    "keep": np.ones(len(original_xy), dtype=bool),
    "new_xy": [],
    "history": [],
    "message": ""
}

fig, ax = plt.subplots(figsize=(11, 8))
fig.subplots_adjust(bottom=0.16)

ax.imshow(
    image,
    cmap="inferno",
    origin="upper",
    interpolation="nearest"
)

ax.set_aspect("equal")
ax.axis("off")

# 红色空心圆：已有精细拟合原子列
old_artist, = ax.plot(
    [], [],
    "ro",
    markersize=4,
    markerfacecolor="none",
    markeredgewidth=0.8,
    linestyle="none"
)

# 绿色叉号：新增加的待拟合原子列
new_artist, = ax.plot(
    [], [],
    "gx",
    markersize=6,
    markeredgewidth=1.3,
    linestyle="none"
)

initial_xlim = ax.get_xlim()
initial_ylim = ax.get_ylim()


# ======================================================
# 更新显示
# ======================================================

def current_new():
    return np.asarray(
        state["new_xy"], dtype=float
    ).reshape(-1, 2)


def refresh(message=""):

    if message:
        state["message"] = message

    retained = original_xy[state["keep"]]
    pending = current_new()

    old_artist.set_data(
        retained[:, 0], retained[:, 1]
    )

    new_artist.set_data(
        pending[:, 0], pending[:, 1]
    )

    ax.set_title(
        "Left: ADD | Right: DELETE | Wheel: ZOOM | "
        "Middle drag: PAN\n"
        "Z: UNDO | R: RESET | Enter: CONFIRM | Esc: CANCEL\n"
        f"Existing: {len(retained)} | "
        f"New seeds: {len(pending)} | {state['message']}",
        fontsize=10
    )

    fig.canvas.draw_idle()


# ======================================================
# 撤销功能
# ======================================================

def remember():

    state["history"].append(
        (
            state["keep"].copy(),
            list(state["new_xy"])
        )
    )


def undo():

    if state["history"]:

        state["keep"], state["new_xy"] = (
            state["history"].pop()
        )

        refresh("Undone")

    else:
        refresh("Nothing to undo")


# ======================================================
# 左键增加、右键删除
# ======================================================

def edit_click(event):

    if event.inaxes is not ax:
        return

    if event.xdata is None or event.ydata is None:
        return

    toolbar = fig.canvas.toolbar

    if toolbar is not None and toolbar.mode:
        return

    p = np.array(
        [event.xdata, event.ydata],
        dtype=float
    )

    # --------------------------------------------------
    # 左键：增加一个拟合初始点
    # --------------------------------------------------

    if event.button == 1:

        if not (0 <= p[0] < w and 0 <= p[1] < h):
            return

        retained = original_xy[state["keep"]]
        pending = current_new()

        combined = np.vstack((retained, pending))

        if len(combined):

            distances = np.linalg.norm(
                combined - p,
                axis=1
            )

            if np.min(distances) < min_gap:

                refresh(
                    "Too close; remove old point first"
                )
                return

        remember()

        state["new_xy"].append(p.tolist())

        refresh("New seed added")


    # --------------------------------------------------
    # 右键：删除最近的原子列
    # --------------------------------------------------

    elif event.button == 3:

        old_ids = np.flatnonzero(state["keep"])

        retained = original_xy[old_ids]
        pending = current_new()

        all_xy = np.vstack((retained, pending))

        if len(all_xy) == 0:
            return

        screen_xy = ax.transData.transform(all_xy)

        distances = np.linalg.norm(
            screen_xy - np.array([event.x, event.y]),
            axis=1
        )

        nearest = int(np.argmin(distances))

        if distances[nearest] > delete_radius:

            refresh("Click closer to marker")
            return

        remember()

        if nearest < len(old_ids):

            state["keep"][old_ids[nearest]] = False

            refresh("Existing point deleted")

        else:

            state["new_xy"].pop(
                nearest - len(old_ids)
            )

            refresh("New seed deleted")


# ======================================================
# 鼠标滚轮缩放
# ======================================================

def zoom(event):

    if event.inaxes is not ax:
        return

    if event.xdata is None or event.ydata is None:
        return

    if event.button not in ("up", "down"):
        return

    factor = (
        0.8 if event.button == "up" else 1.25
    )

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()

    if factor < 1 and min(
        abs(x1-x0), abs(y1-y0)
    ) < 5:
        return

    ax.set_xlim(
        event.xdata + (x0-event.xdata)*factor,
        event.xdata + (x1-event.xdata)*factor
    )

    ax.set_ylim(
        event.ydata + (y0-event.ydata)*factor,
        event.ydata + (y1-event.ydata)*factor
    )

    fig.canvas.draw_idle()


# ======================================================
# 鼠标中键平移
# ======================================================

pan = {
    "active": False,
    "last": None
}


def pan_start(event):

    if event.inaxes is ax and event.button == 2:

        pan["active"] = True
        pan["last"] = (event.x, event.y)


def pan_move(event):

    if not pan["active"]:
        return

    if pan["last"] is None:
        return

    inv = ax.transData.inverted()

    a = inv.transform(pan["last"])
    b = inv.transform((event.x, event.y))

    dx, dy = a - b

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()

    ax.set_xlim(x0+dx, x1+dx)
    ax.set_ylim(y0+dy, y1+dy)

    pan["last"] = (event.x, event.y)

    fig.canvas.draw_idle()


def pan_stop(event):

    if event.button == 2:
        pan["active"] = False
        pan["last"] = None


# ======================================================
# 确认、取消和快捷键
# ======================================================

def confirm(_=None):

    np.savez_compressed(
        sys.argv[2],
        keep=state["keep"],
        new_xy=current_new()
    )

    plt.close(fig)


def cancel(_=None):
    plt.close(fig)


def on_key(event):

    if event.key in ("enter", "return"):
        confirm()

    elif event.key in ("escape", "esc"):
        cancel()

    elif event.key in ("z", "ctrl+z", "cmd+z"):
        undo()

    elif event.key == "r":

        ax.set_xlim(initial_xlim)
        ax.set_ylim(initial_ylim)

        fig.canvas.draw_idle()


# ======================================================
# 创建按钮、注册鼠标事件
# ======================================================

btn_ok = Button(
    fig.add_axes((0.23, 0.04, 0.23, 0.07)),
    "Confirm / Enter"
)

btn_cancel = Button(
    fig.add_axes((0.54, 0.04, 0.23, 0.07)),
    "Cancel / Esc"
)

btn_ok.on_clicked(confirm)
btn_cancel.on_clicked(cancel)

fig.canvas.mpl_connect(
    "button_press_event", edit_click
)

fig.canvas.mpl_connect(
    "scroll_event", zoom
)

fig.canvas.mpl_connect(
    "button_press_event", pan_start
)

fig.canvas.mpl_connect(
    "motion_notify_event", pan_move
)

fig.canvas.mpl_connect(
    "button_release_event", pan_stop
)

fig.canvas.mpl_connect(
    "key_press_event", on_key
)

refresh()
plt.show(block=True)
'''


# ======================================================
# 获取之前 Gaussian 拟合的精确位置与强度
# ======================================================

old_xy = np.asarray(
    S["positions"], dtype=float
).reshape(-1, 2)

old_intensities = np.asarray(
    S["intensities"], dtype=float
).ravel()

if len(old_xy) != len(old_intensities):
    raise ValueError("原子列位置和强度数量不一致")


# ======================================================
# 运行手动增删 GUI
# ======================================================

with tempfile.TemporaryDirectory(
    prefix="stem_edit_fitted_"
) as td:

    td = Path(td)

    input_file = td / "input.npz"
    output_file = td / "result.npz"

    np.savez_compressed(
        input_file,
        image=np.asarray(S["analysis"]),
        positions=old_xy,
        min_gap=EDIT_MIN_DISTANCE,
        delete_radius=DELETE_RADIUS_SCREEN
    )

    subprocess.run(
        [
            sys.executable,
            "-c",
            _GUI_EDIT_FITTED,
            str(input_file),
            str(output_file)
        ],
        check=True
    )

    if not output_file.exists():

        print("已取消编辑，原子列保持不变。")

    else:

        with np.load(
            output_file, allow_pickle=False
        ) as d:

            keep = d["keep"].astype(bool)

            added_seeds = d["new_xy"].astype(
                float
            ).reshape(-1, 2)

        # 先保留没有删除的旧原子列
        new_positions = old_xy[keep].copy()

        new_intensities = (
            old_intensities[keep].copy()
        )

        fit_records = []
        fail_count = 0

        image = np.asarray(
            S["analysis"], dtype=float
        )

        h, w = image.shape

        fit_range = max(2, int(REFINE_RANGE))

        # ==================================================
        # 对手动新增原子列进行七参数 Gaussian 精细拟合
        # ==================================================

        for x_click, y_click in added_seeds:

            col = int(round(x_click))
            row = int(round(y_click))

            r0 = max(0, row-fit_range)
            r1 = min(h, row+fit_range+1)

            c0 = max(0, col-fit_range)
            c1 = min(w, col+fit_range+1)

            rr, cc = np.mgrid[r0:r1, c0:c1]

            # 与第10节一致的圆形拟合区域
            circle = (
                (rr-row)**2 + (cc-col)**2
                <= fit_range**2
            )

            xx = cc[circle].astype(float)
            yy = rr[circle].astype(float)
            zz = image[rr[circle], cc[circle]]

            try:

                # 第01节已有的七参数拟合函数
                params, _, residual_norm = fit_one_peak(
                    xx, yy, zz
                )

                # 亚像素 Gaussian 中心坐标
                fit_xy = np.array([
                    params[4],
                    params[5]
                ])

                # Gaussian 峰值强度
                intensity = float(
                    params[0] + params[6]
                )

                if (
                    not np.all(np.isfinite(params))
                    or not np.isfinite(intensity)
                ):
                    raise ValueError("拟合结果含无效数值")

                # 防止拟合跳到旁边更强的原子列
                if np.linalg.norm(
                    fit_xy - [x_click, y_click]
                ) > MAX_FIT_SHIFT:

                    raise ValueError(
                        "拟合中心偏离点击位置过远"
                    )

                if not (
                    0 <= fit_xy[0] < w
                    and 0 <= fit_xy[1] < h
                ):
                    raise ValueError("拟合中心超出图像")

                if len(new_positions):

                    dmin = np.min(
                        np.linalg.norm(
                            new_positions-fit_xy,
                            axis=1
                        )
                    )

                    if dmin < EDIT_MIN_DISTANCE:
                        raise ValueError(
                            "拟合结果与已有原子列过近"
                        )

            except (ValueError, RuntimeError) as e:

                fail_count += 1

                print(
                    f"拟合跳过 x={x_click:.2f}, "
                    f"y={y_click:.2f}: {e}"
                )

                continue

            # 保存新增原子列精细坐标
            new_positions = np.vstack(
                (new_positions, fit_xy)
            )

            # 保存对应拟合强度
            new_intensities = np.append(
                new_intensities, intensity
            )

            fit_records.append(
                (
                    fit_xy[0],
                    fit_xy[1],
                    intensity,
                    residual_norm,
                    params
                )
            )

            print(
                f"新增拟合: "
                f"x={fit_xy[0]:.3f}, "
                f"y={fit_xy[1]:.3f}, "
                f"I={intensity:.6g}, "
                f"resnorm={residual_norm:.5g}"
            )

        # ==================================================
        # 更新最终原子列位置与强度
        # ==================================================

        # 保存编辑之前的结果，方便恢复
        S["positions_before_edit"] = old_xy.copy()

        S["intensities_before_edit"] = (
            old_intensities.copy()
        )

        S["positions"] = new_positions
        S["intensities"] = new_intensities

        # 额外保存新增点的拟合参数
        S["manual_added_fits"] = fit_records

        # 保持与原程序变量名称兼容
        pos_refined = new_positions
        pos_intensity = new_intensities

        print("\n========== 手动校正完成 ==========")

        print("原有原子列：", len(old_xy))

        print(
            "手动删除：",
            np.count_nonzero(~keep)
        )

        print(
            "成功新增：",
            len(fit_records)
        )

        print(
            "新增拟合失败：",
            fail_count
        )

        print(
            "最终原子列数：",
            len(pos_refined)
        )

        print("==================================")

        if SHOW_FINAL_AFTER_FIT:

            show_image(
                S["analysis"],
                "14-15. Final refined positions",
                points=pos_refined
            )

# %% 16. 保存最终 MAT / CSV / 位置标记图（只在满意后执行）
require("analysis", "positions", "intensities", "offset")
pos_refined = S["positions"]
pos_intensity = S["intensities"]
save_mat_result(OUTPUT_DIR / "02_final_positions_and_intensities.mat",
                S["analysis"], pos_refined, pos_intensity, offset=S["offset"])
save_csv_result(OUTPUT_DIR / "final_positions_and_intensities.csv",
                pos_refined, pos_intensity, offset=S["offset"])
fig, ax = plt.subplots(figsize=(9, 7))
ax.imshow(S["analysis"], cmap=CMAP, origin="upper", interpolation="nearest")
if len(pos_refined):
    ax.plot(pos_refined[:, 0], pos_refined[:, 1], "ro", markersize=4,
            fillstyle="none", linestyle="none")
ax.axis("off")
fig.savefig(OUTPUT_DIR / "final_atomic_column_positions_600dpi.png",
            dpi=600, bbox_inches="tight", pad_inches=0)
plt.close(fig)
print("[16] 完成。输出目录:", OUTPUT_DIR)
print("最终原子列个数:", len(pos_refined))

# %% 17. 原子列强度分布统计（Gaussian 拟合结果）

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

require("positions", "intensities", "analysis")

# ==========================================================
# 1. 读取最终原子列位置和强度
# ==========================================================

pos_refined = np.asarray(S["positions"], dtype=float)
pos_intensity = np.asarray(S["intensities"], dtype=float).ravel()

if len(pos_refined) != len(pos_intensity):
    raise ValueError("原子列位置和强度数量不一致！")

# 去除 NaN、Inf 等无效数据
valid = np.isfinite(pos_intensity) & np.all(
    np.isfinite(pos_refined), axis=1
)

intensity = pos_intensity[valid]
positions = pos_refined[valid]

if len(intensity) == 0:
    raise ValueError("没有可用于统计的有效原子列强度。")

OUTPUT_DIR = Path(OUTPUT_DIR)
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# ==========================================================
# 2. 计算统计参数
# ==========================================================

num_atoms = len(intensity)

intensity_mean = np.mean(intensity)
intensity_median = np.median(intensity)
intensity_std = np.std(intensity, ddof=1) if num_atoms > 1 else 0.0

intensity_min = np.min(intensity)
intensity_max = np.max(intensity)

intensity_p25 = np.percentile(intensity, 25)
intensity_p75 = np.percentile(intensity, 75)

print("\n========== 原子列强度统计 ==========")

print(f"原子列总数：{num_atoms}")
print(f"平均强度：{intensity_mean:.6f}")
print(f"中位数：{intensity_median:.6f}")
print(f"标准差：{intensity_std:.6f}")
print(f"最小强度：{intensity_min:.6f}")
print(f"最大强度：{intensity_max:.6f}")
print(f"25% 分位数：{intensity_p25:.6f}")
print(f"75% 分位数：{intensity_p75:.6f}")

print("====================================\n")

# ==========================================================
# 3. 绘制原子列强度分布直方图
# ==========================================================

BINS = 60  # 直方图分组数，可以修改

fig, ax = plt.subplots(figsize=(9, 6))

counts, bin_edges, patches = ax.hist(
    intensity,
    bins=BINS,
    density=False,
    alpha=0.8,
    edgecolor="white",
    linewidth=0.5
)

# 标记均值和中位数
ax.axvline(
    intensity_mean,
    linestyle="--",
    linewidth=1.8,
    label=f"Mean = {intensity_mean:.3f}"
)

ax.axvline(
    intensity_median,
    linestyle=":",
    linewidth=1.8,
    label=f"Median = {intensity_median:.3f}"
)

ax.set_xlabel("Atomic column intensity (a.u.)", fontsize=13)
ax.set_ylabel("Number of atomic columns", fontsize=13)

ax.set_title(
    f"Atomic Column Intensity Distribution (N={num_atoms})",
    fontsize=14
)

ax.legend()
ax.tick_params(direction="in")
ax.grid(alpha=0.2)

fig.tight_layout()

fig.savefig(
    OUTPUT_DIR / "17_atomic_intensity_histogram.png",
    dpi=600
)

plt.close(fig)

# ==========================================================
# 4. 绘制原子列空间强度分布图
# ==========================================================

fig, ax = plt.subplots(figsize=(10, 8))

ax.imshow(
    S["analysis"],
    cmap="gray",
    origin="upper",
    interpolation="nearest"
)

sc = ax.scatter(
    positions[:, 0],
    positions[:, 1],
    c=intensity,
    cmap="turbo",
    s=16,
    linewidths=0
)

cbar = fig.colorbar(sc, ax=ax)
cbar.set_label("Atomic column intensity (a.u.)")

ax.set_title("Spatial Distribution of Atomic Column Intensity")
ax.set_aspect("equal")
ax.axis("off")

fig.tight_layout()

fig.savefig(
    OUTPUT_DIR / "17_atomic_intensity_spatial_map.png",
    dpi=600
)

plt.close(fig)

# ==========================================================
# 5. 保存强度直方图数据 CSV
# ==========================================================

bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

histogram_data = np.column_stack((
    bin_centers,
    counts.astype(int),
    counts / num_atoms
))

np.savetxt(
    OUTPUT_DIR / "17_atomic_intensity_histogram.csv",
    histogram_data,
    delimiter=",",
    header="Intensity_Bin_Center,Count,Relative_Frequency",
    comments="",
    fmt=["%.8f", "%d", "%.8f"]
)

# ==========================================================
# 6. 保存统计结果 TXT
# ==========================================================

statistics = {
    "Number_of_atomic_columns": num_atoms,
    "Mean": intensity_mean,
    "Median": intensity_median,
    "Standard_deviation": intensity_std,
    "Minimum": intensity_min,
    "Maximum": intensity_max,
    "P25": intensity_p25,
    "P75": intensity_p75
}

with open(
    OUTPUT_DIR / "17_atomic_intensity_statistics.txt",
    "w",
    encoding="utf-8"
) as f:

    for name, value in statistics.items():
        f.write(f"{name}: {value}\n")

# 保存到当前交互环境
S["intensity_statistics"] = statistics

print("原子列强度统计完成！")
print("所有结果已保存至：", OUTPUT_DIR)
