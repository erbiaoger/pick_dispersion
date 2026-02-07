import numpy as np
from scipy.signal import find_peaks

def pickini(ml, ini, vini):
    """
    沿峰值轨迹从 ini (频率点索引) 开始追踪一条频散曲线
    输入:
        ml: 2D array, shape = [n_v, n_f]
        ini: int, 选中的频率点索引（x方向）
        vini: int, 选中的速度点索引（y方向）

    输出:
        idx: 每个频率位置的峰值索引
        que: 有效追踪的频率点索引列表
    """
    a, b = ml.shape
    chazhi = np.ones(b, dtype=int)
    idx = np.zeros(b, dtype=int)
    idx[ini] = vini

    # 向左追踪
    lomax1 = find_peaks(ml[:, ini])[0]
    for ixml in range(ini - 1, -1, -1):
        lomax2 = find_peaks(ml[:, ixml])[0]
        if len(lomax2) == 0:
            chazhi[:ixml + 1] = 0
            break
        m = len(lomax1)
        n = len(lomax2)
        cost = np.abs(lomax1[:, None] - lomax2[None, :])
        lj1 = np.argmin(cost, axis=1)
        lj2 = np.argmin(cost, axis=0)
        ljj1 = [lj1[i] for i in range(m) if lj2[lj1[i]] == i]
        ljj2 = [lj2[j] for j in range(n) if lj1[lj2[j]] == j]
        if len(ljj2) == 0:
            chazhi[:ixml + 1] = 0
            break
        matched = np.where(lomax1[ljj2] == idx[ixml + 1])[0]
        if len(matched) > 0:
            idx[ixml] = lomax2[ljj1[matched[0]]]
            lomax1 = lomax2
        else:
            chazhi[:ixml + 1] = 0
            break

    # 向右追踪
    lomax1 = find_peaks(ml[:, ini])[0]
    for ixml in range(ini + 1, b):
        lomax2 = find_peaks(ml[:, ixml])[0]
        if len(lomax2) == 0:
            chazhi[ixml:] = 0
            break
        m = len(lomax1)# 前一条速度曲线的峰值点数
        n = len(lomax2)# 后一条速度曲线的峰值点数
        cost = np.abs(lomax1[:, None] - lomax2[None, :])# lomax1 和 lomax2 所有点的差值
        lj1 = np.argmin(cost, axis=1)# 前一个点峰值和后一个点峰值，最近点的索引
        lj2 = np.argmin(cost, axis=0)# 后一个点峰值和前一个点峰值，最近点的索引
        ljj1 = [lj1[i] for i in range(m) if lj2[lj1[i]] == i]# 前一个点峰值和后一个点峰值，最近点的索引
        ljj2 = [lj2[j] for j in range(n) if lj1[lj2[j]] == j]# 后一个点峰值和前一个点峰值，最近点的索引
        if len(ljj2) == 0:
            chazhi[ixml:] = 0
            break
        matched = np.where(lomax1[ljj2] == idx[ixml - 1])[0]
        if len(matched) > 0:
            idx[ixml] = lomax2[ljj1[matched[0]]]
            lomax1 = lomax2
        else:
            chazhi[ixml:] = 0
            break

    que = np.where(chazhi == 1)[0]
    return idx, que