import numpy as np
from scipy.fft import fft
from utils.pickFDC import pickFDC  # 你需要提供这个函数
# from fk_filter import fk_filter     # 如使用 FK 滤波，你需要提供 fk_filter 函数

def RTobst_fdccc(seismo_v1, ishot, dt , f, v, ds, offset, m, FK, dshot, ini):

    # seismo_v1 = seismo[:, :, ishot]
    # ds        = 1
    # offset    = 18
    # m         = 0       # distance of shot to the first gather
    # FK        = 0
    # dshot     = 100     # distance between shots (单位不是m，而是shot间隔几道)
    # ini       = [0] * ns

    fmin, fmax, df = f.min(), f.max(), f[1] - f[0]
    vmin, vmax, dv = v.min(), v.max(), v[1] - v[0]
    np_ = len(v)
    a, b = seismo_v1.shape

    start = m + ishot*dshot              # 计算起始道号start
    nend = m + ishot*dshot + offset      # 计算结束道号nend
    if nend > b:
        nend = b  # 保证不超过最大道号b

    uxt = seismo_v1[:, start:nend]  # 提取当前炮的地震数据
    offset_actual = nend - start    # 实际offset数量
    x = np.arange(m, m + offset_actual) * ds # 计算每道的空间位置

    if FK == 1:
        raise NotImplementedError("FK filtering not implemented yet. Provide `fk_filter` if needed.")
        # uxt = fk_filter(uxt, dt, ds)

    # 频率域FFT变换
    ccn = int(1 / (df * dt))  # zero-padding长度
    d = fft(uxt, n=ccn, axis=0)  # [nt, ng]
    d = d.T  # 转置为[ng, nt]

    # 计算频率索引范围
    lf = int(round(fmin / df))
    nf = int(round(fmax / df)) +1
    # 计算倒速度pp
    pp = 1.0 / np.arange(vmin, vmax + 1)  # [np,]
    # 计算相移量ll0
    ll0 = 1j * 2 * np.pi * df * (pp[:, None] * x[None, :])  # [np, ng]

    # 初始化频率-倒速度谱
    mm = np.zeros((np_, nf), dtype=np.complex128)
    for luoj in range(lf, nf):
        l = np.exp(ll0 * (luoj))  # 计算相移
        mm[:, luoj] = np.sum(l * d[:, luoj], axis=1)  # 叠加得到谱

    # 取幅值
    ml = np.abs(mm)

    # 归一化（对每个频率归一化）
    for luoi in range(lf, nf):
        maxval = np.max(ml[:, luoi])
        if maxval > 0:
            ml[:, luoi] /= maxval

    # 截取有效频率范围
    ml = ml[:, lf:nf]  # shape [np, nf']
    # 构造频率轴
    freq_axis = np.arange(fmin, fmax + df, df)[:ml.shape[1]]
    print(ml.shape, uxt.shape)
    # 调用pickFDC进行频散曲线提取
    cr_0 = pickFDC(ml, uxt, dt, freq_axis, ini[ishot])

    # 输出速度索引形式（后面+vmin-1得到速度）
    return cr_0 + vmin - 1, ml