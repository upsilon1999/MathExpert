"""
MathExpert 全书统一 Matplotlib 绘图样式配置模块。

功能：
1. 自动探测并设置中文字体（兼容 Windows / macOS / Linux），避免中文方框乱码；
2. 修复负号显示异常问题；
3. 提供统一的学术级、色盲友好配色方案与清晰网格样式；
4. 提供统一的图像保存辅助函数 save_fig()，自动输出高清 PNG 到 assets/ 目录。
"""

from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import font_manager

# 项目根目录与默认图片输出目录
PROJECT_ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = PROJECT_ROOT / "assets"

# 统一教学配色板（高对比度、色盲友好）
PALETTE = {
    "blue": "#1f77b4",      # 主曲线 / 主向量
    "orange": "#ff7f0e",    # 对比曲线 / 目标强调
    "green": "#2ca02c",     # 正确解 / 收敛方向
    "red": "#d62728",       # 梯度 / 警告 / 误差发散
    "purple": "#9467bd",    # 辅助空间 / 次要曲线
    "teal": "#17becf",      # 投影 / 辅助线
    "gray": "#7f7f7f",      # 参考线 / 网格 / 原始网格
    "dark": "#222222",      # 坐标轴 / 主文字
}


def _find_chinese_font() -> str | None:
    """按优先级查找系统中可用的中文字体。"""
    candidates = [
        "Microsoft YaHei",      # Windows 微软雅黑
        "SimHei",               # Windows 黑体
        "PingFang SC",          # macOS 苹方
        "Hiragino Sans GB",     # macOS 冬青黑体
        "Noto Sans CJK SC",     # Linux 思源黑体
        "WenQuanYi Micro Hei",  # Linux 文泉驿微米黑
        "Source Han Sans SC",
    ]
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in candidates:
        if name in available:
            return name
    return None


def apply_style() -> None:
    """应用 MathExpert 全书统一的 Matplotlib 教学绘图样式。"""
    plt.style.use("seaborn-v0_8-whitegrid")

    font_name = _find_chinese_font()
    if font_name:
        plt.rcParams["font.sans-serif"] = [font_name, "DejaVu Sans"]
    else:
        plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]

    plt.rcParams.update({
        "axes.unicode_minus": False,       # 正常显示负号
        "figure.dpi": 140,                 # 交互显示 DPI
        "savefig.dpi": 180,                # 保存图片高清 DPI
        "savefig.bbox": "tight",           # 自动裁剪白边
        "axes.titlesize": 13,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.edgecolor": "#cccccc",
        "axes.linewidth": 0.9,
        "grid.color": "#e0e0e0",
        "grid.linestyle": "--",
        "grid.linewidth": 0.7,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.fontsize": 10,
        "lines.linewidth": 2.2,
    })


def save_fig(fig: plt.Figure, filename: str) -> Path:
    """将图像保存到项目的 assets/ 目录并返回完整路径。"""
    ASSETS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = ASSETS_DIR / filename
    fig.savefig(out_path, dpi=180, bbox_inches="tight", facecolor="white")
    print(f"[Saved] {out_path}")
    return out_path


if __name__ == "__main__":
    apply_style()
    print("MathExpert 绘图样式初始化成功！当前中文字体:", plt.rcParams["font.sans-serif"][0])
