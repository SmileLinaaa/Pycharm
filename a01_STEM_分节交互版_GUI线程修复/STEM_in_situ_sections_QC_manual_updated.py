# -*- coding: utf-8 -*-
"""
原位 HAADF-STEM 原子列强度分析 —— 修订版（增加高斯逐列质量检查）
=================================================================
源脚本：用户提供的“粘贴的文本 (1).txt”
参考函数：Code_path.rar 中的 refine_atomic_columns.m / fmgaussfit_improved.m

在 PyCharm 中使用（独立 GUI 子进程修复版）：
    1. 在 Python Console 中先执行第 00、01；可选择 01A 恢复数据，或执行 02、03 ...。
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
      旧版手动新增函数是 5 参数；推荐合并第 14 节使用 7 参数高斯。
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
                "candidates", "candidates_manual", "fit", "fit_qc", "positions", "intensities", "offset"],
        "fixed": ["blurred", "analysis", "fft_roi", "fft_spectrum",
                  "candidates", "candidates_manual", "fit", "fit_qc", "positions", "intensities", "offset"],
        "blurred": ["analysis", "fft_roi", "fft_spectrum",
                    "candidates", "candidates_manual", "fit", "fit_qc", "positions", "intensities", "offset"],
        "analysis": ["candidates", "candidates_manual", "fit", "fit_qc", "positions", "intensities"],
        "candidates": ["fit", "fit_qc", "positions", "intensities"],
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


def fit_one_peak(x, y, z, return_info=False):
    """7 参数旋转椭圆高斯拟合。return_info=True 时同时返回优化器收敛状态。"""
    x, y, z = [np.asarray(a, dtype=float).ravel() for a in (x, y, z)]
    if z.size < 8 or not np.all(np.isfinite(z)):
        raise ValueError("拟合像素不足或包含无效值")
    zmax = float(z.max())
    zmin = float(z.min())
    bg = float(np.median(z) - np.std(z))
    start = np.array([max(zmax-bg, 1e-8), 1e-5, 5., 5.,
                      np.mean(x), np.mean(y), bg])
    lower = np.array([0., np.finfo(float).eps, 1e-6, 1e-6,
                      x.min()-2, y.min()-2, min(zmin/2, bg-abs(bg)*0.2-1e-8)])
    upper = np.array([np.inf, 180., np.inf, np.inf,
                      x.max()+2, y.max()+2, max(2*zmax, zmax+abs(zmax)+1e-8)])
    start = np.maximum(start, lower + 1e-9)
    start = np.minimum(start, upper - 1e-9)
    result = least_squares(lambda p: gaussian2d_rotated(p, x, y)-z,
                           start, bounds=(lower, upper), method="trf",
                           max_nfev=500, xtol=1e-10, ftol=1e-10, gtol=1e-10)
    fitted = gaussian2d_rotated(result.x, x, y)
    sse = float(np.sum((fitted-z)**2))
    info = {"success": bool(result.success), "status": int(result.status),
            "nfev": int(result.nfev), "optimality": float(result.optimality),
            "message": str(result.message)}
    if return_info:
        return result.x, fitted, sse, info
    return result.x, fitted, sse


def refine_atomic_columns(image, positions_rc, edge=2, fit_range=3, max_peak=0):
    """7 参数高斯拟合 + 每列 QC；只标记可疑结果，不自动删除用户的原子列。"""
    if max_peak <= 0:
        max_peak = len(positions_rc)
    positions_rc = np.asarray(positions_rc, dtype=int)[:max_peak]
    image1 = np.zeros_like(image, dtype=float)
    image2 = np.zeros_like(image, dtype=float)
    residual_sum = np.zeros_like(image, dtype=float)
    residual_count = np.zeros_like(image, dtype=np.int32)
    fitresult, pos_refined, resnorm, qc_rows = [], [], [], []
    h, w = image.shape
    for n, (row, col) in enumerate(positions_rc, start=1):
        if row < edge-1 or col < edge-1 or row > h-edge or col > w-edge:
            continue
        r0, r1 = max(0, row-fit_range), min(h, row+fit_range+1)
        c0, c1 = max(0, col-fit_range), min(w, col+fit_range+1)
        rr, cc = np.mgrid[r0:r1, c0:c1]
        circle = ((rr-row)**2 + (cc-col)**2 <= fit_range**2)
        x, y = cc[circle].astype(float), rr[circle].astype(float)
        z = np.asarray(image[rr[circle], cc[circle]], dtype=float)
        try:
            p, fitted, err, info = fit_one_peak(x, y, z, return_info=True)
        except (ValueError, RuntimeError) as exc:
            print(f"第 {n} 个候选点拟合失败: {exc}")
            continue
        # 保留原变量兼容性；重叠处将被最后一个局部结果覆盖。
        image1[rr[circle], cc[circle]] = z
        image2[rr[circle], cc[circle]] = fitted
        # 单独累计每个像素的残差（重叠处取平均，仅用于可视化）。
        residual_sum[rr[circle], cc[circle]] += z-fitted
        residual_count[rr[circle], cc[circle]] += 1
        fitresult.append(p)
        pos_refined.append([p[4], p[5]])
        resnorm.append(err)
        rmse = float(np.sqrt(err / len(z)))
        contrast = float(np.ptp(z))
        rel_rmse = rmse / max(contrast, 1e-12)
        shift = float(np.hypot(p[4]-col, p[5]-row))
        # 阈值用于提示人工复核，不能视作科学上的通用正确性判据。
        reasons = []
        if not info["success"]:
            reasons.append("optimizer_not_converged")
        if not np.all(np.isfinite(p)):
            reasons.append("nonfinite_params")
        if shift > 1.5:
            reasons.append("center_shift_gt_1.5px")
        if min(p[2], p[3]) < 0.35 or max(p[2], p[3]) > 2*fit_range:
            reasons.append("width_out_of_screening_range")
        if rel_rmse > 0.25:
            reasons.append("relative_RMSE_gt_0.25")
        # x/y 限制从局部 ROI 向外留了 2px，接近边界往往说明锁定了旁边的峰。
        if (abs(p[4]-(x.min()-2)) < 0.15 or
                abs(p[4]-(x.max()+2)) < 0.15 or
                abs(p[5]-(y.min()-2)) < 0.15 or
                abs(p[5]-(y.max()+2)) < 0.15):
            reasons.append("center_near_bound")
        qc_rows.append({
            "seed_row": int(row), "seed_col": int(col),
            "fit_x": float(p[4]), "fit_y": float(p[5]),
            "peak_intensity": float(p[0]+p[6]), "amplitude": float(p[0]),
            "background": float(p[6]), "sigma_x": float(p[2]),
            "sigma_y": float(p[3]), "center_shift_px": shift,
            "sse": err, "rmse": rmse, "relative_rmse": rel_rmse,
            "n_pixels": len(z), "converged": info["success"],
            "optimizer_status": info["status"], "nfev": info["nfev"],
            "qc_flag": "REVIEW" if reasons else "PASS",
            "qc_reasons": ";".join(reasons)
        })
        if n % 100 == 0:
            print(f"拟合进度: {n}/{len(positions_rc)}")
    residual_average = np.divide(residual_sum, residual_count,
                                 out=np.zeros_like(image, dtype=float),
                                 where=residual_count > 0)
    return {"fitresult": fitresult,
            "pos_refined": np.asarray(pos_refined, dtype=float).reshape(-1, 2),
            "resnorm": np.asarray(resnorm, dtype=float),
            "image1": image1, "image2": image2,
            "qc": qc_rows, "residual_average": residual_average,
            "residual_coverage": residual_count}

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


# %% 01A. 从 MAT 恢复既有结果（可选；先执行 00、01）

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


# %% 08_LEGACY. 原始局部最大值（可跳过；推荐用 08A）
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
S.pop("candidates_manual", None)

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


# %% 10A. Gaussian 拟合 QC 报告（非破坏性：不自动删除可疑原子列）
require("fit", "analysis")
import csv
from collections import Counter

qc_rows = S["fit"].get("qc", [])
counts = Counter(x["qc_flag"] for x in qc_rows)
print(f"QC: PASS={counts['PASS']}，REVIEW={counts['REVIEW']}，拟合结果={len(qc_rows)}")
print("注意：筛查阈值只是初步提示；REVIEW 需要核对 HAADF 图像与晶格结构。")

qc_file = OUTPUT_DIR / "10A_gaussian_fit_quality_report.csv"
if qc_rows:
    with qc_file.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(qc_rows[0].keys()))
        writer.writeheader()
        writer.writerows(qc_rows)
    print("QC 逐列报告:", qc_file)

# 可疑点在图中使用黄色叉号；图像不弹出 GUI，不阻塞控制台。
fig, ax = plt.subplots(figsize=(10, 9))
ax.imshow(S["analysis"], origin="upper", cmap=CMAP)
qc_pass = np.asarray([[r["fit_x"], r["fit_y"]] for r in qc_rows
                      if r["qc_flag"] == "PASS"], dtype=float).reshape(-1, 2)
qc_review = np.asarray([[r["fit_x"], r["fit_y"]] for r in qc_rows
                        if r["qc_flag"] == "REVIEW"], dtype=float).reshape(-1, 2)
if len(qc_pass):
    ax.plot(qc_pass[:, 0], qc_pass[:, 1], "go", markersize=2,
            fillstyle="none", markeredgewidth=0.5, label="PASS")
if len(qc_review):
    ax.plot(qc_review[:, 0], qc_review[:, 1], "yx", markersize=4,
            markeredgewidth=0.7, label="REVIEW")
ax.axis("off")
ax.legend(loc="upper right")
fig.savefig(OUTPUT_DIR / "10A_gaussian_fit_quality_map.png",
            dpi=300, bbox_inches="tight")
plt.close(fig)
print("已导出 QC 位置图；现有原子列拟合结果未被更改。")

# %% 11. 检查拟合残差，计算原子列位置与强度（A + background）
require("analysis", "fit")
fit_data = S["fit"]
pos_refined = fit_data["pos_refined"].copy()  # [x, y], Python 0-based
pos_intensity = np.asarray([p[0] + p[6] for p in fit_data["fitresult"]],
                           dtype=float)
S["positions"] = pos_refined
S["intensities"] = pos_intensity
S["fit_qc"] = fit_data.get("qc", [])
row_gaussian = pos_refined[:, 1]
col_gaussian = pos_refined[:, 0]
print("pos_refined shape:", pos_refined.shape,
      "pos_intensity shape:", pos_intensity.shape)
show_image(fit_data["residual_average"],
           "11. Mean local fitting residual (overlap averaged)", cmap="gray")
show_image(S["analysis"], "11. Refined atomic-column positions", points=pos_refined)


# %% 12. 保存初始拟合结果（清理重复点和手动校正之前）
require("analysis", "fit", "fit_qc", "positions", "intensities", "offset")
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


# %% 14. 合并手动增删 + 七参数 Gaussian 精细拟合（推荐）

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

# 如果任一新增点因严重错误被拒绝，默认整个编辑批次不提交。
# 这样能够避免“删除了旧点，但新点拟合失败”造成原子列丢失。
ABORT_IF_NEW_FIT_REJECTED = True

# QC 只是筛查，阈值须根据数据质量验证。与第 10A 节使用同一套指标。
QC_MAX_CENTER_SHIFT_PX = 1.5
QC_MAX_RELATIVE_RMSE = 0.25
QC_MIN_SIGMA_PX = 0.35
QC_MAX_SIGMA_MULTIPLIER = 2.0
QC_BOUND_MARGIN_PX = 0.15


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
# 1. 质量控制函数：与第 10A 节采用相同的筛查指标
# ======================================================

def evaluate_manual_gaussian_qc(params, sampled_z, sse, optimizer_info,
                                seed_row, seed_col, fit_xsamples, fit_ysamples,
                                fit_range, click_xy):
    """返回 QC 记录：PASS 仅表示数值筛查通过，不保证物理模型正确。"""
    p = np.asarray(params, dtype=float)
    z = np.asarray(sampled_z, dtype=float).ravel()
    rmse = float(np.sqrt(sse / len(z)))
    relative_rmse = rmse / max(float(np.ptp(z)), 1e-12)
    center_shift = float(np.hypot(p[4] - seed_col, p[5] - seed_row))
    click_shift = float(np.hypot(p[4] - click_xy[0], p[5] - click_xy[1]))
    reasons = []

    # 下面六项与已提供的第 10A 节检查口径保持一致
    if not optimizer_info["success"]:
        reasons.append("optimizer_not_converged")
    if not np.all(np.isfinite(p)):
        reasons.append("nonfinite_params")
    if center_shift > QC_MAX_CENTER_SHIFT_PX:
        reasons.append("center_shift_gt_1.5px")
    if min(p[2], p[3]) < QC_MIN_SIGMA_PX or max(p[2], p[3]) > QC_MAX_SIGMA_MULTIPLIER * fit_range:
        reasons.append("width_out_of_screening_range")
    if relative_rmse > QC_MAX_RELATIVE_RMSE:
        reasons.append("relative_RMSE_gt_0.25")
    if (abs(p[4] - (np.min(fit_xsamples) - 2)) < QC_BOUND_MARGIN_PX or
        abs(p[4] - (np.max(fit_xsamples) + 2)) < QC_BOUND_MARGIN_PX or
        abs(p[5] - (np.min(fit_ysamples) - 2)) < QC_BOUND_MARGIN_PX or
        abs(p[5] - (np.max(fit_ysamples) + 2)) < QC_BOUND_MARGIN_PX):
        reasons.append("center_near_bound")

    # 第 14 节额外检查：拟合中心是否跑离鼠标所选的原子列
    if click_shift > MAX_FIT_SHIFT:
        reasons.append("click_center_shift_gt_2px")

    return {
        "seed_row": int(seed_row), "seed_col": int(seed_col),
        "click_x": float(click_xy[0]), "click_y": float(click_xy[1]),
        "fit_x": float(p[4]), "fit_y": float(p[5]),
        "peak_intensity": float(p[0] + p[6]),
        "amplitude": float(p[0]), "background": float(p[6]),
        "sigma_x": float(p[2]), "sigma_y": float(p[3]),
        "angle_deg": float(p[1]),
        "center_shift_px": center_shift, "click_shift_px": click_shift,
        "sse": float(sse), "rmse": rmse,
        "relative_rmse": relative_rmse, "n_pixels": len(z),
        "converged": bool(optimizer_info["success"]),
        "optimizer_status": int(optimizer_info["status"]),
        "nfev": int(optimizer_info["nfev"]),
        "qc_flag": "REVIEW" if reasons else "PASS",
        "qc_reasons": ";".join(reasons), "source": "manual_refit"
    }


def existing_qc_for_positions(old_positions):
    """把自动 QC 按原子列的精确坐标匹配，而不是错误地按数组索引匹配。"""
    old_positions = np.asarray(old_positions, float).reshape(-1, 2)
    prior = S.get("final_qc", [])
    prior_pos = np.asarray(S.get("final_qc_positions", np.empty((0, 2))),
                           float).reshape(-1, 2)
    if (len(prior) == len(old_positions) and
        prior_pos.shape == old_positions.shape and
        np.allclose(prior_pos, old_positions, rtol=0, atol=1e-7)):
        return [dict(q) for q in prior]

    baseline = S.get("fit_qc", [])
    matched = []
    # MAT 恢复的旧结果未必带有拟合器元数据，因此必须明确记为 NOT_EVALUATED。
    baseline_points = np.asarray(
        [[q.get("fit_x", np.nan), q.get("fit_y", np.nan)] for q in baseline],
        dtype=float
    ).reshape(-1, 2)
    valid = np.isfinite(baseline_points).all(axis=1)
    if np.any(valid):
        from scipy.spatial import cKDTree
        tree = cKDTree(baseline_points[valid])
        valid_qc = [q for q, v in zip(baseline, valid) if v]
    else:
        tree = None

    for xy in old_positions:
        q = None
        if tree is not None:
            distance, nearest = tree.query(xy)
            if distance < 1e-5:
                q = dict(valid_qc[int(nearest)])
        if q is None:
            q = {"fit_x": float(xy[0]), "fit_y": float(xy[1]),
                 "qc_flag": "NOT_EVALUATED", "qc_reasons": "no_saved_fit_metadata",
                 "source": "existing_without_qc"}
        matched.append(q)
    return matched


def save_qc_csv(path, rows):
    import csv
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


# ======================================================
# 2. 输入校验 + 为旧点匹配既有 QC 结果
# ======================================================

old_xy = np.asarray(S["positions"], dtype=float).reshape(-1, 2).copy()
old_intensities = np.asarray(S["intensities"], dtype=float).ravel().copy()
if len(old_xy) != len(old_intensities):
    raise ValueError("原子列位置与强度数量不一致")
old_qc = existing_qc_for_positions(old_xy)

# ======================================================
# 3. 打开原来的交互 GUI：鼠标左键添加 / 右键删除
# ======================================================

with tempfile.TemporaryDirectory(prefix="stem_edit_fitted_") as td:
    td = Path(td)
    input_file = td / "input.npz"
    output_file = td / "result.npz"
    np.savez_compressed(input_file, image=np.asarray(S["analysis"]),
                        positions=old_xy, min_gap=EDIT_MIN_DISTANCE,
                        delete_radius=DELETE_RADIUS_SCREEN)
    subprocess.run([sys.executable, "-c", _GUI_EDIT_FITTED,
                    str(input_file), str(output_file)], check=True)
    if not output_file.is_file():
        print("取消编辑，当前结果完全不变。")
    else:
        with np.load(output_file, allow_pickle=False) as d:
            keep = d["keep"].astype(bool)
            added_seeds = d["new_xy"].astype(float).reshape(-1, 2)
        if keep.size != len(old_xy):
            raise RuntimeError("GUI 返回的原子列数量与原始数据不一致，已终止提交。")

        image = np.asarray(S["analysis"], dtype=float)
        h, w = image.shape
        fit_range = max(2, int(REFINE_RANGE))
        new_positions = old_xy[keep].copy()
        new_intensities = old_intensities[keep].copy()
        new_qc = [dict(row) for row, k in zip(old_qc, keep) if k]
        new_records, rejected_records = [], []

        # ==================================================
        # 4. 对新增点执行七参数 Gaussian，逐点执行完整 QC
        # ==================================================
        for click_x, click_y in added_seeds:
            col, row = int(round(click_x)), int(round(click_y))
            seed_info = {"click_x": float(click_x), "click_y": float(click_y),
                         "seed_col": col, "seed_row": row, "source": "manual_refit"}
            try:
                if not (0 <= col < w and 0 <= row < h):
                    raise ValueError("点击位置超出图像范围")
                r0, r1 = max(0, row - fit_range), min(h, row + fit_range + 1)
                c0, c1 = max(0, col - fit_range), min(w, col + fit_range + 1)
                rr, cc = np.mgrid[r0:r1, c0:c1]
                circle = (rr - row)**2 + (cc - col)**2 <= fit_range**2
                xx = cc[circle].astype(float)
                yy = rr[circle].astype(float)
                zz = np.asarray(image[rr[circle], cc[circle]], dtype=float)

                p, fitted, sse, meta = fit_one_peak(xx, yy, zz, return_info=True)
                rec = evaluate_manual_gaussian_qc(p, zz, sse, meta, row, col,
                                                  xx, yy, fit_range,
                                                  (click_x, click_y))
                fit_xy = np.array([p[4], p[5]], dtype=float)
                intensity = float(p[0] + p[6])
                # 致命问题不自动加入结果，所有未通过数值筛查的其他拟合仍标 REVIEW。
                hard_reasons = []
                if not meta["success"]:
                    hard_reasons.append("optimizer_not_converged")
                if not np.all(np.isfinite(p)) or not np.isfinite(intensity):
                    hard_reasons.append("nonfinite_params")
                if not (0 <= fit_xy[0] < w and 0 <= fit_xy[1] < h):
                    hard_reasons.append("center_outside_image")
                if rec["click_shift_px"] > MAX_FIT_SHIFT:
                    hard_reasons.append("click_center_shift_gt_2px")
                if len(new_positions):
                    dmin = float(np.linalg.norm(new_positions - fit_xy, axis=1).min())
                    if dmin < EDIT_MIN_DISTANCE:
                        hard_reasons.append("overlap_with_existing_column")
                if hard_reasons:
                    rec["qc_flag"] = "REJECTED"
                    rec["qc_reasons"] = ";".join(
                        dict.fromkeys(filter(None, [rec["qc_reasons"]] + hard_reasons)))
                    rejected_records.append(rec)
                    print(f"拒绝新增 ({click_x:.2f}, {click_y:.2f}): {rec['qc_reasons']}")
                    continue

                new_positions = np.vstack((new_positions, fit_xy))
                new_intensities = np.append(new_intensities, intensity)
                new_qc.append(rec)
                new_records.append(rec)
                print(f"新增 ({click_x:.2f}, {click_y:.2f}) -> "
                      f"({p[4]:.3f}, {p[5]:.3f}), I={intensity:.6g}, "
                      f"QC={rec['qc_flag']} {rec['qc_reasons']}")
            except (ValueError, RuntimeError, FloatingPointError) as e:
                record = {**seed_info, "qc_flag": "REJECTED", "qc_reasons": str(e)}
                rejected_records.append(record)
                print(f"拟合失败 ({click_x:.2f}, {click_y:.2f}): {e}")

        # ==================================================
        # 5. 安全提交：失败则可整体回滚，避免丢失被删除的旧点
        # ==================================================
        from datetime import datetime
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        if rejected_records:
            failed_path = OUTPUT_DIR / f"14_rejected_seeds_{stamp}.csv"
            save_qc_csv(failed_path, rejected_records)
            print("未接受的新点已记录:", failed_path)

        if rejected_records and ABORT_IF_NEW_FIT_REJECTED:
            print("存在严重拟合失败：本次增删全部回滚；原 S['positions'] / S['intensities'] 未修改。")
            print("请根据拒绝点 CSV 调整点击位置或拟合区域，然后重新执行第 14 节。")
        else:
            before_path = OUTPUT_DIR / f"14_before_edit_{stamp}.npz"
            np.savez_compressed(before_path, image=image, positions=old_xy,
                                intensities=old_intensities,
                                offset=np.asarray(S.get("offset", (0, 0))))
            S["positions_before_edit"] = old_xy.copy()
            S["intensities_before_edit"] = old_intensities.copy()
            S["positions"] = new_positions
            S["intensities"] = new_intensities
            S["final_qc"] = new_qc
            S["final_qc_positions"] = new_positions.copy()
            S["manual_added_qc"] = new_records
            S["manual_rejected_qc"] = rejected_records
            pos_refined, pos_intensity = new_positions, new_intensities

            report_rows = [dict(r, final_index=i) for i, r in enumerate(new_qc)]
            report_path = OUTPUT_DIR / f"14_final_qc_report_{stamp}.csv"
            save_qc_csv(report_path, report_rows)

            # Checkpoint 存最终值与 QC 状态；不会覆盖之前的恢复文件。
            checkpoint = OUTPUT_DIR / f"14_manual_qc_checkpoint_{stamp}.npz"
            np.savez_compressed(checkpoint,
                                image=image, positions=new_positions,
                                intensities=new_intensities,
                                offset=np.asarray(S.get("offset", (0, 0))),
                                qc_flags=np.asarray([q["qc_flag"] for q in new_qc], dtype="U32"),
                                qc_reasons=np.asarray([q.get("qc_reasons", "") for q in new_qc], dtype="U256"))

            counts = {status: sum(q.get("qc_flag") == status for q in new_qc)
                      for status in ("PASS", "REVIEW", "NOT_EVALUATED")}
            print("\n========= 第14节手动校正 + QC 完成 =========")
            print("删除旧点:", int((~keep).sum()), "成功加入:", len(new_records),
                  "失败拒绝:", len(rejected_records))
            print("最终原子列数:", len(new_positions))
            print("QC 状态:", counts)
            print("QC 报告:", report_path)
            print("安全检查点:", checkpoint)
            print("提醒：NOT_EVALUATED 表示缺少原拟合元数据，不代表已经通过 QC。")
            print("提醒：后续第 17 节默认仍统计全部点；需根据 QC 状态选择有效数据。")

            # 仅绘制 QA 图，避免强制逐点更改人工选择。
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(10, 8))
            ax.imshow(image, cmap=CMAP, origin="upper", interpolation="nearest")
            for status, marker, color in [("PASS", "o", "lime"),
                                          ("REVIEW", "x", "yellow"),
                                          ("NOT_EVALUATED", "+", "cyan")]:
                indices = [i for i, row in enumerate(new_qc)
                           if row.get("qc_flag") == status]
                if indices:
                    selected = new_positions[indices]
                    ax.scatter(selected[:, 0], selected[:, 1], marker=marker,
                               s=12, c=color, linewidths=0.7, label=status)
            ax.set_aspect("equal")
            ax.axis("off")
            if ax.get_legend_handles_labels()[0]:
                ax.legend(loc="upper right")
            fig.savefig(OUTPUT_DIR / f"14_final_qc_map_{stamp}.png", dpi=300,
                        bbox_inches="tight")
            plt.close(fig)
            if SHOW_FINAL_AFTER_FIT:
                show_image(image, "14. Manual edited refined positions", points=pos_refined)

# %% 16. 保存最终 MAT / CSV / 位置标记图（只在满意后执行）
require("analysis", "positions", "intensities", "offset")
pos_refined = S["positions"]
pos_intensity = S["intensities"]
save_mat_result(OUTPUT_DIR / "03_reviewed_final_positions.mat",
                S["analysis"], pos_refined, pos_intensity, offset=S["offset"])
save_csv_result(OUTPUT_DIR / "03_reviewed_final_positions.csv",
                pos_refined, pos_intensity, offset=S["offset"])
fig, ax = plt.subplots(figsize=(9, 7))
ax.imshow(S["analysis"], cmap=CMAP, origin="upper", interpolation="nearest")
if len(pos_refined):
    ax.plot(pos_refined[:, 0], pos_refined[:, 1], "ro", markersize=4,
            fillstyle="none", linestyle="none")
ax.axis("off")
fig.savefig(OUTPUT_DIR / "03_reviewed_final_positions_600dpi.png",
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
