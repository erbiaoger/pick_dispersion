import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from .peaks1 import peaks1  

def rgpick2(cr_0, m3, f, vmin, vmax):
    yy, xx = cr_0.shape

    fig, ax = plt.subplots(figsize=(15, 4.2))
    cax = ax.imshow(cr_0, extent=[0, xx, f[0], f[-1]], aspect='auto', origin='lower', cmap='jet')
    ax.set_ylabel('Frequency (Hz)')
    ax.set_xlabel('Shots (#)')
    ax.set_title('')
    fig.colorbar(cax, label='V (m/s)')
    plt.tight_layout()
    plt.show(block=False)

    print("点击图像选择 shot 和频率位置（右键或无点击退出）")

    while True:
        pts = plt.ginput(1, timeout=-1)
        if len(pts) == 0:
            plt.close(fig)
            break

        xtr, ytr = pts[0]
        trnum = int(round(xtr))

        # 显示频散能量图
        fig2, ax2 = plt.subplots(figsize=(15, 4.2))
        ax2.set_title(f'Amplitude spectrum of shot {trnum}')
        hh = ax2.pcolormesh(f, np.arange(vmin, vmax+1), m3[:, :, trnum], shading='auto', cmap='jet')
        ax2.set_ylabel('Phase velocity (m/s)')
        ax2.set_xlabel('Frequency (Hz)')
        fig2.colorbar(hh, label='Amplitude')
        x1, locs_all1 = peaks1(m3[:, :, trnum])
        ax2.scatter(f[x1], locs_all1 + vmin, s=20, c='r')

        chazhi = np.ones(yy, dtype=int)
        for i in range(yy):
            _, locs1 = find_peaks(m3[:, i, trnum])
            if int(cr_0[i, trnum] - vmin) not in locs1:
                chazhi[i] = 0

        h = ax2.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], s=30, c='k', marker='+', linewidths=1.5)
        h1 = ax2.scatter(f[chazhi == 0], cr_0[chazhi == 0, trnum], s=30, c='w', marker='x', linewidths=1.5)

        while True:
            print("点击频散图选择新点（右键或无点击退出当前 shot）")
            pts2 = plt.ginput(1, timeout=-1)
            if len(pts2) == 0:
                plt.close(fig2)
                break

            fini, vini = pts2[0]
            xnum = int(round((fini - f[0]) / (f[1] - f[0])))

            # 查找对应频率列中的峰值位置
            lomax0 = find_peaks(m3[:, xnum, trnum])[0]
            if len(lomax0) == 0:
                print("此位置无峰值，跳过")
                continue

            idx = np.argmin(np.abs(lomax0 - (vini - vmin)))
            ynum = lomax0[idx]

            cr_1 = ynum
            cha = xnum

            # 默认左键添加，右键删除（可扩展为事件判断）
            cr_0[cha, trnum] = cr_1 + vmin
            chazhi[cha] = 1

            if np.sum(chazhi) < 2:
                cr_0[:, trnum] = (vmin + vmax) / 2
            else:
                chamin = np.where(chazhi == 1)[0][0]
                ad = False
                if chamin > 0:
                    dan = m3[int(cr_0[chamin - 1, trnum] - vmin):, chamin - 1, trnum]
                    if len(dan) >= 2 and np.all(np.diff(dan[:2]) > 0):
                        ad = True
                    elif len(dan) < 2:
                        ad = True

                valid_idx = np.where(chazhi == 1)[0]
                cr_0[:, trnum] = np.interp(np.arange(yy), valid_idx, cr_0[valid_idx, trnum])
                if not ad:
                    nan_mask = ~np.isnan(cr_0[:, trnum])
                    cr_0[:, trnum] = np.interp(np.arange(yy), np.where(nan_mask)[0], cr_0[nan_mask, trnum])
                else:
                    cr_0[:chamin, trnum] = vmax

            # 更新图像
            h.remove()
            h1.remove()
            h = ax2.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], s=30, c='k', marker='+', linewidths=1.5)
            h1 = ax2.scatter(f[chazhi == 0], cr_0[chazhi == 0, trnum], s=30, c='w', marker='x', linewidths=1.5)

        # 更新主图
        ax.clear()
        cax = ax.imshow(cr_0, extent=[0, xx, f[0], f[-1]], aspect='auto', origin='lower', cmap='jet')
        ax.set_ylabel('Frequency (Hz)')
        ax.set_xlabel('Shots (#)')
        fig.colorbar(cax, ax=ax, label='V (m/s)')
        fig.canvas.draw()

    return cr_0