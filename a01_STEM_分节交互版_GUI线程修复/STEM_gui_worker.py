# -*- coding: utf-8 -*-
"""
STEM GUI worker — run as a separate process, not inside PyCharm Python Console.
All TkAgg objects are created and destroyed in the child's main thread.
Called automatically by STEM_in_situ_intensity_analysis_sections_GUI_fixed.py.
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("TkAgg", force=True)
import matplotlib.pyplot as plt
from matplotlib.widgets import RectangleSelector, Button


def run_gui(data_path: Path, result_path: Path):
    with np.load(data_path, allow_pickle=False) as data:
        image = data["image"]
        points = data["points"]
        mode = data["mode"].item()
        title = data["title"].item()
        cmap = data["cmap"].item()
        show_axis = bool(data["show_axis"].item())
        max_distance = float(data["max_distance"].item())

    result = {"roi": None, "point": None, "delete_indices": None}
    fig, ax = plt.subplots(figsize=(10, 7))
    if mode in {"rectangle", "delete"}:
        fig.subplots_adjust(bottom=0.17)
    ax.imshow(image, origin="upper", cmap=cmap, interpolation="nearest")
    ax.set_aspect("equal")
    ax.set_title(title)
    if not show_axis:
        ax.axis("off")
    if points.size:
        ax.plot(points[:, 0], points[:, 1], "ro", markersize=4,
                markerfacecolor="none", linestyle="none")


    # ======================================================
    # 鼠标滚轮缩放 + 中键拖动平移
    # ======================================================

    original_xlim = ax.get_xlim()
    original_ylim = ax.get_ylim()

    pan_state = {"active": False}

    # 1. 滚轮缩放，以鼠标位置为中心
    def scroll_zoom(event):

        if event.inaxes is not ax:
            return

        if event.xdata is None or event.ydata is None:
            return

        if event.button not in ("up", "down"):
            return

        scale = 0.8 if event.button == "up" else 1.25

        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()

        if scale < 1 and min(abs(x1-x0), abs(y1-y0)) < 6:
            return

        mx, my = event.xdata, event.ydata

        ax.set_xlim(
            mx + (x0-mx)*scale,
            mx + (x1-mx)*scale
        )

        ax.set_ylim(
            my + (y0-my)*scale,
            my + (y1-my)*scale
        )

        fig.canvas.draw_idle()

    # 2. 按下鼠标中键，开始平移
    def pan_press(event):

        if event.inaxes is not ax or event.button != 2:
            return

        if event.xdata is None or event.ydata is None:
            return

        pan_state["active"] = True
        pan_state["point"] = (event.xdata, event.ydata)

    # 3. 拖动鼠标中键，移动图像
    def pan_move(event):

        if not pan_state["active"]:
            return

        current = ax.transData.inverted().transform(
            (event.x, event.y)
        )

        old_x, old_y = pan_state["point"]

        dx = old_x - current[0]
        dy = old_y - current[1]

        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()

        ax.set_xlim(x0 + dx, x1 + dx)
        ax.set_ylim(y0 + dy, y1 + dy)

        fig.canvas.draw_idle()

    # 4. 释放鼠标中键，结束平移
    def pan_release(event):

        if event.button == 2:
            pan_state["active"] = False

    # 5. 按 R 恢复初始显示范围
    def reset_view(event):

        if event.key == "r":
            ax.set_xlim(original_xlim)
            ax.set_ylim(original_ylim)
            fig.canvas.draw_idle()

    # 6. 注册鼠标和键盘事件
    fig.canvas.mpl_connect("scroll_event", scroll_zoom)

    fig.canvas.mpl_connect(
        "button_press_event", pan_press
    )

    fig.canvas.mpl_connect(
        "motion_notify_event", pan_move
    )

    fig.canvas.mpl_connect(
        "button_release_event", pan_release
    )

    fig.canvas.mpl_connect(
        "key_press_event", reset_view
    )

    # Retain controls until the GUI loop ends.
    holders = []

    if mode == "show":
        fig.tight_layout()
        plt.show(block=True)

    elif mode == "rectangle":
        h, w = image.shape
        proposed = {"roi": None}

        def on_select(e1, e2):
            if any(a is None for a in (e1.xdata, e1.ydata, e2.xdata, e2.ydata)):
                return
            x0 = max(0, int(np.floor(min(e1.xdata, e2.xdata))))
            x1 = min(w, int(np.ceil(max(e1.xdata, e2.xdata))))
            y0 = max(0, int(np.floor(min(e1.ydata, e2.ydata))))
            y1 = min(h, int(np.ceil(max(e1.ydata, e2.ydata))))
            if x1 - x0 >= 3 and y1 - y0 >= 3:
                proposed["roi"] = [x0, x1, y0, y1]
            else:
                proposed["roi"] = None
            ax.set_title(f"ROI {x1-x0} x {y1-y0} pixels | Enter to confirm")
            fig.canvas.draw_idle()

        selector = RectangleSelector(ax, on_select, button=[1],
                                     useblit=False, interactive=True,
                                     minspanx=3, minspany=3,
                                     spancoords="pixels")
        holders.append(selector)
        ok = Button(fig.add_axes((0.25, 0.04, 0.21, 0.07)), "Confirm / Enter")
        cancel = Button(fig.add_axes((0.53, 0.04, 0.21, 0.07)), "Cancel / Esc")
        holders += [ok, cancel]

        def confirm(_=None):
            if proposed["roi"] is None:
                ax.set_title("Drag a rectangle with left mouse button first")
                fig.canvas.draw_idle()
                return
            result["roi"] = proposed["roi"]
            plt.close(fig)

        def close(_=None):
            plt.close(fig)

        def key(event):
            if event.key in {"enter", "return"}:
                confirm()
            if event.key in {"escape", "esc"}:
                close()

        ok.on_clicked(confirm)
        cancel.on_clicked(close)
        fig.canvas.mpl_connect("key_press_event", key)
        ax.set_title(title + " | Drag LMB -> Enter to confirm; Esc to cancel")
        plt.show(block=True)

    elif mode == "pick":
        def mouse(event):
            if event.inaxes is ax and event.button == 1 and event.xdata is not None:
                result["point"] = [float(event.xdata), float(event.ydata)]
                plt.close(fig)

        def key(event):
            if event.key in {"enter", "return", "escape", "esc"}:
                plt.close(fig)
        fig.canvas.mpl_connect("button_press_event", mouse)
        fig.canvas.mpl_connect("key_press_event", key)
        plt.show(block=True)

    elif mode == "delete":
        marked = set()
        crossed, = ax.plot([], [], "yx", markersize=9,
                           markeredgewidth=1.5, linestyle="none")

        def refresh():
            if marked:
                p = points[sorted(marked)]
                crossed.set_data(p[:, 0], p[:, 1])
            else:
                crossed.set_data([], [])
            ax.set_title(f"Click red points to mark | {len(marked)} selected | Enter confirm")
            fig.canvas.draw_idle()

        def mouse(event):
            if event.inaxes is not ax or event.button != 1 or event.xdata is None:
                return
            distances = np.hypot(points[:, 0] - event.xdata,
                                 points[:, 1] - event.ydata)
            idx = int(np.argmin(distances))
            if distances[idx] <= max_distance:
                if idx in marked:
                    marked.remove(idx)
                else:
                    marked.add(idx)
                refresh()

        def confirm(_=None):
            result["delete_indices"] = sorted(marked)
            plt.close(fig)

        def close(_=None):
            plt.close(fig)

        def key(event):
            if event.key in {"enter", "return"}:
                confirm()
            if event.key in {"escape", "esc"}:
                close()

        ok = Button(fig.add_axes((0.25, 0.04, 0.21, 0.07)), "Confirm / Enter")
        cancel = Button(fig.add_axes((0.53, 0.04, 0.21, 0.07)), "Cancel / Esc")
        holders += [crossed, ok, cancel]
        ok.on_clicked(confirm)
        cancel.on_clicked(close)
        fig.canvas.mpl_connect("button_press_event", mouse)
        fig.canvas.mpl_connect("key_press_event", key)
        refresh()
        plt.show(block=True)

    else:
        raise ValueError(f"Unknown GUI mode: {mode}")

    # File is written only after TkAgg GUI loop has ended in the child main thread.
    result_path.write_text(json.dumps(result, ensure_ascii=False), encoding="utf-8")
    plt.close("all")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: STEM_gui_worker.py input.npz result.json")
    run_gui(Path(sys.argv[1]), Path(sys.argv[2]))
