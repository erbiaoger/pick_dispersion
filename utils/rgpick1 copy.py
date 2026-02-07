import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

from .peaks1 import peaks1
from .peakini import pickini

def rgpick1(cr_0, m3, f, vmin, vmax, dv):
    """
    人工拾取频散曲线的主函数。
    
    参数说明：
    cr_0 : ndarray
        初始频散曲线，shape = (yy, xx)
    m3 : ndarray
        频散能量三维矩阵，shape = (yy, xx, nshot)
    f : ndarray
        频率数组
    vmin, vmax : float
        相速度的最小/最大值
    """
    yy, xx = cr_0.shape

    # 绘制主频散能量图
    fig, ax = plt.subplots(figsize=(15, 4.2))
    cax = ax.imshow(cr_0, extent=[0, xx, f[-1], f[0]], aspect='auto', cmap='jet')
    ax.set_ylabel('Frequency (Hz)')
    ax.set_xlabel('Shots (#)')
    ax.set_title('')
    fig.colorbar(cax, label='V (m/s)')
    plt.tight_layout()
    plt.show(block=False)
    print("点击图片选择 shot 和频率位置（右键或按 q 退出）")

    while True:
        # 鼠标点击主图，选择 shot 和频率位置
        pts = plt.ginput(1, timeout=-1)
        if len(pts) == 0:
            plt.close(fig)
            break

        xtr, ytr = pts[0]
        trnum = int(round(xtr))  # 当前选中的 shot 编号

        # 绘制选中 shot 的频散能量图
        fig2, ax2 = plt.subplots(figsize=(15, 4.2))
        ax2.set_title(f'Amplitude spectrum of shot {trnum}')
        hh = ax2.imshow(m3[:, :, trnum].T ** 4, extent=[f[0], f[-1], vmin, vmax], 
                        aspect='auto', cmap='jet', origin='lower')
        ax2.set_ylabel('Phase velocity (m/s)')
        ax2.set_xlabel('Frequency (Hz)')
        # fig2.colorbar(hh, label='Amplitude')

        # 自动检测峰值（根据能量分布）
        x1, locs_all1 = peaks1(m3[:, :, trnum].T)
        ax2.scatter(f[np.array(x1, dtype=int)], locs_all1 + vmin, s=20, c='r')  # 红点标注峰值

        # chazhi 用于记录每个频率点是否已被人工确认
        chazhi = np.ones(yy, dtype=int)
        for i in range(yy):
            locs1, _ = find_peaks(m3[:, i, trnum])
            if int(round((cr_0[i, trnum] - vmin)/dv)) not in locs1:
                chazhi[i] = 0  # 如果当前位置不是峰值，则标0

        # 已确认点（黑色+），未确认点（白色x）
        h = ax2.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], s=30, c='k', marker='+', linewidths=1.5)
        h1 = ax2.scatter(f[chazhi == 0], cr_0[chazhi == 0, trnum], s=30, c='w', marker='x', linewidths=1.5)

        while True:
            print("点击频散图选择新的点（右键或按 q 退出当前 shot）")
            pts2 = plt.ginput(1, timeout=-1)
            if len(pts2) == 0:
                plt.close(fig2)
                break

            fini, vini = pts2[0]
            # 根据鼠标点击的频率和速度，确定最近的点
            xnum = int(round((fini - f[0]) / (f[1] - f[0])))
            lomax0, _ = find_peaks(m3[xnum, :, trnum])

            if len(lomax0) == 0:
                print("此位置没有可用峰值，跳过")
                continue

            # 找最近的峰值点
            idx = np.argmin(np.abs(lomax0 - vini))
            ynum = lomax0[idx]          # 对应速度值的纵坐标的索引
            print(ynum)

            # 调用辅助函数，基于鼠标选择的位置更新曲线
            cr_1, cha = pickini(m3[:, :, trnum].T, xnum, ynum)
            if not isinstance(cha, np.ndarray):
                cha = np.array(cha)
            if not isinstance(cr_1, np.ndarray):
                cr_1 = np.array(cr_1)

            # 默认左键添加点，更新 cr_0
            cr_0[cha, trnum] = cr_1[cha] + vmin
            chazhi[cha] = 1

            # 特殊情况处理：如果有效点太少，用均值代替
            if np.sum(chazhi) < 2:
                cr_0[:, trnum] = (vmin + vmax) / 2
            else:
                # 补全缺失点
                chamin = np.where(chazhi == 1)[0][0]
                ad = False
                if chamin > 0:
                    # 判断是否要全部赋 vmax（极端异常情形）
                    dan = m3[round((cr_0[chamin, trnum] - vmin)/dv):, chamin, trnum]
                    if len(dan) >= 2 and np.all(np.diff(dan[:2]) > 0):
                        ad = True
                    elif len(dan) < 2:
                        ad = True

                valid_idx = np.where(chazhi == 1)[0]
                cr_0[:, trnum] = np.interp(np.arange(yy), valid_idx, cr_0[valid_idx, trnum])
                if not ad:
                    nan_mask = ~np.isnan(cr_0[:, trnum])
                    cr_0[:, trnum] = np.interp(np.arange(yy), np.where(nan_mask)[0], cr_0[nan_mask, trnum])

                if ad:
                    cr_0[:chamin, trnum] = vmax

            # 重新绘制标注点
            h.remove()
            h1.remove()
            h = ax2.scatter(f[chazhi == 1], cr_0[chazhi == 1, trnum], s=30, c='k', marker='+', linewidths=1.5)
            h1 = ax2.scatter(f[chazhi == 0], cr_0[chazhi == 0, trnum], s=30, c='w', marker='x', linewidths=1.5)

        # 主图实时更新
        # ax.clear()
        # fig.clf()
        # cax = ax.imshow(cr_0, extent=[0, xx, f[0], f[-1]], aspect='auto', origin='lower', cmap='jet')
        # ax.set_ylabel('Frequency (Hz)')
        # ax.set_xlabel('Shots (#)')
        # fig.colorbar(cax, ax=ax, label='V (m/s)')
        # fig.canvas.draw()
        plt.close(fig)
        fig, ax = plt.subplots(figsize=(15, 4.2))
        cax = ax.imshow(cr_0, extent=[0, xx, f[-1], f[0]], aspect='auto', cmap='jet')
        ax.set_ylabel('Frequency (Hz)')
        ax.set_xlabel('Shots (#)')
        ax.set_title('')
        fig.colorbar(cax, label='V (m/s)')
        plt.tight_layout()
        plt.show(block=False)

    return cr_0