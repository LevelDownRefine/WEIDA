"""LEiDA 的逐帧特征和单份 BOLD 的状态统计。"""

import numpy as np


def leading_eigenvectors(phase):
    """提取相位同步矩阵的单位主特征向量，按 Cabral 的规则定号。

    Args:
        phase: 脑区 × 时间的瞬时相位，单位为弧度。

    Returns:
        时间 × 脑区的单位主向量。最大特征值重合时方向不唯一。
    """
    phase = np.asarray(phase, dtype=float)
    if phase.ndim != 2 or not phase.size or not np.isfinite(phase).all():
        raise ValueError("相位应为有限的非空二维数组")
    # C = A Aᵀ，先在 2 × 2 的 Aᵀ A 上求解，再映射回脑区空间。
    a = np.stack((np.cos(phase.T), np.sin(phase.T)), axis=-1)
    values, axes = np.linalg.eigh(a.transpose(0, 2, 1) @ a)
    v = (a @ axes[:, :, -1:]).squeeze(-1) / np.sqrt(values[:, -1:])
    positive = (v > 0).mean(axis=1)
    flip = (positive > 0.5) | ((positive == 0.5) & (v.sum(axis=1) > 0))
    v[flip] *= -1
    return v


def state_summary(labels, n_states, tr):
    """按状态编号计算占比和完整片段的平均持续秒数。

    Args:
        labels: 一份 BOLD 的一维逐帧状态编号，从 0 开始。
        n_states: 聚类数，含未出现的状态。
        tr: 重复时间，单位为秒。

    Returns:
        状态数 × 2 数组，列为占比和持续秒数。无完整片段时后者为零。
    """
    labels = np.asarray(labels)
    if (labels.ndim != 1 or not labels.size or labels.dtype.kind not in "iu"
            or labels.min() < 0 or labels.max() >= n_states):
        raise ValueError("请使用从 0 开始且小于聚类数的整数状态编号")
    if not np.isfinite(tr) or tr <= 0:
        raise ValueError("TR 应为正数")
    result = np.zeros((n_states, 2))
    result[:, 0] = np.bincount(labels.astype(int), minlength=n_states) / labels.size
    # 两个相邻切换点之间才构成完整片段。
    cuts = np.flatnonzero(labels[1:] != labels[:-1]) + 1
    for state in range(n_states):
        lengths = np.diff(cuts)[labels[cuts[:-1]] == state]
        if lengths.size:
            result[state, 1] = lengths.mean() * tr
    return result
