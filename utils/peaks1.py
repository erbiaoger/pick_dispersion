from scipy.signal import find_peaks
import numpy as np

def peaks1(dataim):
    """
    提取每一列的峰值位置和横坐标索引
    输入: dataim (2D array, shape: [n_v, n_f])
    输出: x1 (横轴 shot 数), locs_all1 (纵轴 peak 索引)
    """
    _, b = dataim.shape
    pks_all1 = []
    locs_all1 = []
    x1 = []

    for i in range(b):
        locs1, pks1 = find_peaks(dataim[:, i])
        pks_all1.extend(pks1)
        locs_all1.extend(locs1)
        x1.extend([i] * len(locs1))

    return np.array(x1), np.array(locs_all1, dtype=int)