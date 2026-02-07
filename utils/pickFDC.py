import numpy as np
from scipy.signal import find_peaks
from scipy.fft import fft

def pickFDC(ml, data, dt, f, ini):
    """
    提取频散曲线（速度轨迹）从能量图 ml 中。

    参数：
    - ml: 能量图 (np, nf)
    - data: 原始时间域波形 (nt, ng)
    - dt: 时间采样间隔
    - f: 频率轴 (nf,)
    - ini: 初始频率点索引，0 表示自动计算

    返回：
    - cr_0: 频率下的速度索引 (nf,)
    """
    a, b = ml.shape
    idx = np.zeros(b, dtype=int)
    chazhi = np.ones(b, dtype=int)

    # 自动选择初始频率点 ini
    if ini == 0:
        nt, bb = data.shape
        data = data / np.max(np.abs(data), axis=0, keepdims=True)
        fdata = fft(data, axis=0)
        amp = np.abs(fdata[:nt // 2, :])
        ff = np.arange(0, nt // 2) / (dt * nt)
        qu = np.where((ff >= f[0]) & (ff <= f[-1]))[0]
        mean_amp = np.mean(amp[qu, :], axis=1)
        inda = np.argmax(mean_amp)
        ini = np.argmin(np.abs(f - ff[inda + qu[0]]))

    # 初始点峰值索引
    idx[ini] = np.argmax(ml[:, ini])

    # === 左边追踪 ===
    if idx[ini] > a - 3:
        dvmax = {ini: a}
    else:
        peaks, _ = find_peaks(-ml[idx[ini]:a, ini])
        dvmax = {ini: a if len(peaks) == 0 else idx[ini] + peaks.min()}

    if idx[ini] < 3:
        dvmin = {ini: 1}
    else:
        peaks, _ = find_peaks(-ml[:idx[ini], ini])
        dvmin = {ini: 1 if len(peaks) == 0 else peaks.max()}

    for ixml in range(ini - 1, -1, -1):
        if idx[ixml + 1] == a:
            idx[ixml] = a
            dvmax[ixml] = dvmax[ixml + 1]
            dvmin[ixml] = dvmin[ixml + 1]
        else:
            if idx[ixml + 1] > a - 3:
                dvmax[ixml] = a
            else:
                peaks, _ = find_peaks(-ml[idx[ixml + 1]:a, ixml])
                dvmax[ixml] = a if len(peaks) == 0 else idx[ixml + 1] + peaks.min()

            if idx[ixml + 1] < 3:
                dvmin[ixml] = 1
            else:
                peaks, _ = find_peaks(-ml[:idx[ixml + 1], ixml])
                dvmin[ixml] = 1 if len(peaks) == 0 else peaks.max()

            sub_ml = ml[dvmin[ixml]:dvmax[ixml], ixml]
            id_max = np.argmax(sub_ml)
            idx[ixml] = dvmin[ixml] + id_max

    # === 右边追踪 ===
    lomax1, _ = find_peaks(ml[:, ini])
    for ixml in range(ini + 1, b):
        lomax2, _ = find_peaks(ml[:, ixml])
        if len(lomax2) > 0:
            m = len(lomax1)
            n = len(lomax2)
            cost = np.abs(lomax1[:, None] - lomax2[None, :])
            lj1 = np.argmin(cost, axis=1)
            lj2 = np.argmin(cost, axis=0)

            # 双向匹配确认
            ljj1 = [lj1[i] if lj2[lj1[i]] == i else -1 for i in range(m)]
            ljj2 = [lj2[j] if lj1[lj2[j]] == j else -1 for j in range(n)]

            ljj1 = [v for v in ljj1 if v >= 0]
            ljj2 = [v for v in ljj2 if v >= 0]

            found = np.where(lomax1[ljj2] == idx[ixml - 1])[0]
            if len(found) > 0:
                idx[ixml] = lomax2[ljj1[found[0]]]
                lomax1 = lomax2
            else:
                idx[ixml] = idx[ixml - 1]
                chazhi[ixml] = 0
        else:
            idx[ixml] = idx[ixml - 1]
            chazhi[ixml] = 0

    # === 插值补全 ===
    if np.sum(chazhi) < 2:
        cr_0 = np.full(b, a / 2)
    else:
        que = np.where(chazhi == 1)[0]
        idxc = np.interp(np.arange(b), que, idx[que])
        # 使用最近邻 extrapolate
        valid = ~np.isnan(idxc)
        cr_0 = np.interp(np.arange(b), np.where(valid)[0], idxc[valid])

    return cr_0