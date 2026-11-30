"""脑区时间序列的瞬时相位。"""

import numpy as np
from scipy.signal import hilbert


def instantaneous_phase(scan):
    """沿时间轴计算每个脑区每帧的 Hilbert 相位。

    Args:
        scan: 实数数组，形状为脑区 × 时间。调用方负责滤波。

    Returns:
        np.ndarray: 同形状的瞬时相位，单位为弧度。
    """
    return np.angle(hilbert(scan, axis=1))
