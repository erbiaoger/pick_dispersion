import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

# 调用 peaks1 函数，获取峰值位置
x1, locs_all1 = peaks1(m3[:, :, trnum])
plt.scatter(f[x1], locs_all1 + vmin - 1, 20, 'r')

# 初始化插值标志数组
chazhi = np.ones(yy)

# 遍历每个频率点，查找峰值并进行插值判断
for i in range(yy):
    locs1, _ = find_peaks(m3[:, i, trnum])
    if cr_0[i, trnum] not in (locs1 + vmin - 1):
        chazhi[i] = 0

# 根据插值标志绘制散点图
if np.sum(chazhi) < yy:
    h = plt.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], 30, 'k', '+', linewidth=1.5)
    h1 = plt.scatter(f[chazhi == 0], cr_0[chazhi == 0, trnum], 30, 'w', 'x', linewidth=1.5)
else:
    h = plt.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], 30, 'k', '+', linewidth=1.5)
    h1 = []

# 设置图形标题和字体大小
plt.title(f'Amplitude spectrum of shot {trnum}')
plt.gca().set_fontsize(15)

# 设置图形位置和边距
plt.gcf().set_position([200, 50, 1500, 420])
plt.gca().set_tight_layout(True)
plt.gca().set_position([0, 0, 0.96, 1])

# 进入交互循环，获取用户输入并更新图形
while True:
    fini, vini, button = getpoint(' (Hz)', ' (m/s)')
    if fini == 'no' and vini == 'no':
        plt.close(2)
        break
    else:
        xnum = round((fini - f[0]) / (f[1] - f[0])) + 1
        _, lomax0 = findpeaks(m3[:, xnum, trnum])
        idx = np.argmin(np.abs(lomax0 - vini + vmin - 1))
        ynum = lomax0[idx]
        cr_1, cha = pickini(m3[:, :, trnum], xnum, ynum)
        h.remove()
        if h1:
            h1.remove()
        if button == 1:
            cr_0[cha, trnum] = cr_1[cha] + vmin - 1
            chazhi[cha] = 1
        else:
            que = cr_0[cha, trnum] == cr_1[cha] + vmin - 1
            chazhi[cha[que]] = 0
        if np.sum(chazhi) < 2:
            cr_0[:, trnum] = np.ones(yy) * (vmin + vmax) / 2
        else:
            chamin = np.where(chazhi == 1)[0][0]
            ad = 0
            if chamin > 1:
                dan = m3[cr_0[chamin - 1] - vmin + 1:, chamin - 1, trnum]
                if len(dan) >= 2:
                    difdan = dan[1:] - dan[:-1]
                    if np.all(difdan > 0):
                        ad = 1
                else:
                    ad = 1
            if ad == 1:
                cr_0[:, trnum] = np.interp(np.arange(yy), np.where(chazhi == 1)[0], cr_0[chazhi == 1, trnum])
                cr_0[:, trnum] = np.interp(np.arange(yy), np.where(~np.isnan(cr_0[:, trnum]))[0], cr_0[~np.isnan(cr_0[:, trnum]), trnum], 'nearest', 'extrap')
                cr_0[:chamin - 1, trnum] = vmax
            else:
                cr_0[:, trnum] = np.interp(np.arange(yy), np.where(chazhi == 1)[0], cr_0[chazhi == 1, trnum])
                cr_0[:, trnum] = np.interp(np.arange(yy), np.where(~np.isnan(cr_0[:, trnum]))[0], cr_0[~np.isnan(cr_0[:, trnum]), trnum], 'nearest', 'extrap')
        if np.sum(chazhi) < yy:
            h = plt.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], 30, 'k', '+', linewidth=1.5)
            h1 = plt.scatter(f[chazhi == 0], cr_0[chazhi == 0, trnum], 30, 'w', 'x', linewidth=1.5)
        else:
            h1 = []
            h = plt.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], 30, 'k', '+', linewidth=1.5)

# 绘制最终图像
plt.imshow(cr_0, extent=[x[0], x[-1], f[0], f[-1]], aspect='auto')