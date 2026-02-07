import sys
import numpy as np
from PyQt6.QtWidgets import QApplication, QMainWindow, QWidget, QVBoxLayout, QFileDialog, QMessageBox
from PyQt6.QtCore import Qt, pyqtSignal
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from scipy.signal import find_peaks
from dasQt.utils.imshow import my_cmap, setAxis

# 保持计算逻辑不变，只替换显示和交互方式
from utils.peaks1 import peaks1
from utils.peakini import pickini

class ShotDialog(QMainWindow):
    finished = pyqtSignal()
    def __init__(self, cr_0, m3, f, vmin, vmax, dv, shot_idx):
        super().__init__()

        self.setWindowTitle(f"Shot {shot_idx} Picker")
        # 让窗口初始高度大于宽度
        self.resize(720, 980)
        # 1) 新建一个 QWidget，作为中央部件
        central = QWidget(self)
        self.setCentralWidget(central)

        # 2) 在 central 上设置布局
        layout = QVBoxLayout(central)
        self.canvas = FigureCanvas(Figure(figsize=(10, 4)))
        self.ax     = self.canvas.figure.subplots()
        layout.addWidget(self.canvas)
        self.setLayout(layout)


        self.cr_0 = cr_0
        self.m3 = m3
        self.f = f
        self.vmin = vmin
        self.vmax = vmax
        self.dv = dv
        self.shot_idx = shot_idx


        # 绘制初始 shot 能量图
        self.plot_shot()
        # 连接点击事件
        self.canvas.mpl_connect('button_press_event', self.on_pick)
        self.show()

    def plot_shot(self):
        self.ax.clear()
        # 能量图（保持原来 m3^4）
        img = self.ax.imshow(
            self.m3[:, :].T,
            extent=[self.f[0], self.f[-1], self.vmin, self.vmax],
            aspect='auto', origin='lower', cmap=my_cmap
        )
        self.ax.set_xlabel('Frequency (Hz)')
        self.ax.set_ylabel('Phase velocity (m/s)')
        # self.ax.set_title(f'Amplitude spectrum of shot {self.shot_idx}')
        setAxis(self.ax)
        
        # 自动峰值标注
        x1, locs = peaks1(self.m3[:, :].T)
        self.ax.scatter(self.f[np.array(x1, int)], locs + self.vmin, s=20, c='r')
        # self.chrome = np.ones_like(self.f, dtype=bool)
        
        # 绘制已确认/未确认点
        # 计算 chazhi 与 cr_0
        yy, _ = self.cr_0.shape
        self.chazhi = np.ones(yy, int)
        for i in range(yy):
            locs1, _ = find_peaks(self.m3[:, i])
            if int(round((self.cr_0[i, self.shot_idx] - self.vmin) / self.dv)) not in locs1:
                self.chazhi[i] = 0


        self.pts1 = self.ax.scatter(
            self.f[self.chazhi == 1], self.cr_0[self.chazhi == 1, self.shot_idx],
            s=30, c='k', marker='+', linewidths=1.5
        )
        self.pts0 = self.ax.scatter(
            self.f[self.chazhi == 0], self.cr_0[self.chazhi == 0, self.shot_idx],
            s=30, c='w', marker='x', linewidths=1.5
        )
        self.canvas.draw()

    def on_pick(self, event):
        # 右键或按 q 关闭 Dialog
        if event.button == 2:
            self.finished.emit()
            self.close()
            return
        # 只响应左键点击
        if event.inaxes != self.ax:
            return
        # 获取点击位置
        freq_clicked = event.xdata
        vel_clicked = event.ydata

        xnum = int(round((freq_clicked - self.f[0]) / (self.f[1] - self.f[0])))
        peaks_loc, _ = find_peaks(self.m3[xnum, :])
        if peaks_loc.size == 0:
            return
        idx = np.argmin(np.abs(peaks_loc - vel_clicked))
        ynum = peaks_loc[idx]

        # 调用 pickini 更新曲线
        cr_new, mask = pickini(self.m3[:, :].T, xnum, ynum)
        mask = np.asarray(mask, dtype=int)

        if event.button == 1:
            self.cr_0[mask, self.shot_idx] = cr_new[mask] + self.vmin
            self.chazhi[mask] = 1
        else:
            print(self.cr_0[mask, self.shot_idx].shape, cr_new[mask].shape)
            que = self.cr_0[mask, self.shot_idx] == cr_new[mask] + self.vmin

            print(que)
            print(self.cr_0[mask, self.shot_idx])
            print(cr_new[mask] + self.vmin)
            self.chazhi[mask[que]] = 0






        # 特殊情况处理：如果有效点太少，用均值代替
        if np.sum(self.chazhi) < 2:
            self.cr_0[:, self.shot_idx] = (self.vmin + self.vmax) / 2
        else:
            # 补全缺失点
            chamin = np.where(self.chazhi == 1)[0][0]
            ad = False
            if chamin > 0:
                # 判断是否要全部赋 vmax（极端异常情形）
                dan = self.m3[round((self.cr_0[chamin, self.shot_idx] - self.vmin)/self.dv):, chamin]
                if len(dan) >= 2 and np.all(np.diff(dan[:2]) > 0):
                    ad = True
                elif len(dan) < 2:
                    ad = True

            valid_idx = np.where(self.chazhi == 1)[0]
            self.cr_0[:, self.shot_idx] = np.interp(np.arange(self.cr_0.shape[0]), valid_idx, self.cr_0[valid_idx, self.shot_idx])
            if not ad:
                nan_mask = ~np.isnan(self.cr_0[:, self.shot_idx])
                self.cr_0[:, self.shot_idx] = np.interp(np.arange(self.cr_0.shape[0]), np.where(nan_mask)[0], self.cr_0[nan_mask, self.shot_idx])

            if ad:
                self.cr_0[:chamin, self.shot_idx] = self.vmax

        # 重新绘制标注点
        self.pts1.remove()
        self.pts0.remove()
        self.pts1 = self.ax.scatter(self.f[self.chazhi == 1], self.cr_0[self.chazhi == 1, self.shot_idx], s=30, c='k', marker='+', linewidths=1.5)
        self.pts0 = self.ax.scatter(self.f[self.chazhi == 0], self.cr_0[self.chazhi == 0, self.shot_idx], s=30, c='w', marker='x', linewidths=1.5)





        self.plot_shot()

class MainWindow(QMainWindow):
    def __init__(self, cr_0, m3, f, vmin, vmax, dv):
        super().__init__()
        self.cr_0 = cr_0
        self.m3 = m3
        self.f = f
        self.vmin = vmin
        self.vmax = vmax
        self.dv = dv
        self.setWindowTitle('人工拾取频散曲线')

        # 主图画布
        self.canvas = FigureCanvas(Figure(figsize=(12, 4)))
        self.ax = self.canvas.figure.subplots()
        self.setCentralWidget(self.canvas)
        self.plot_main()
        # 连接点击事件
        self.canvas.mpl_connect('button_press_event', self.on_main_click)
        self.show()

    def plot_main(self):
        self.ax.clear()
        self.ax.imshow(
            self.cr_0, extent=[0, self.cr_0.shape[1], self.f[-1], self.f[0]],
            aspect='auto', origin='upper', cmap='jet'
        )
        self.ax.set_xlabel('Shots (#)')
        self.ax.set_ylabel('Frequency (Hz)')
        setAxis(self.ax)
        self.canvas.draw()

    def update_main_plot(self):
        # 重新绘制主图
        self.plot_main()

    def on_main_click(self, event):
        if event.inaxes != self.ax or event.button != 1:
            return
        shot = int(round(event.xdata))

        self.dlg = ShotDialog(self.cr_0, self.m3[..., shot], self.f, self.vmin, self.vmax, self.dv, shot)
        self.dlg.finished.connect(self.dlg.close)
        self.dlg.finished.connect(lambda: self.update_main_plot())
        self.dlg.show()

    def keyPressEvent(self, event):
        # 检查是否按下Ctrl+S
        if (event.modifiers() & Qt.KeyboardModifier.ControlModifier) and event.key() == Qt.Key.Key_S:

            from scipy.io import savemat
            # 弹出保存文件对话框
            filename, _ = QFileDialog.getSaveFileName(self, "保存 cr_0_list 到 mat 文件", "", "MAT 文件 (*.mat)")
            if filename:
                try:
                    # 保存cr_0_list到mat文件
                    savemat(filename, {'cr_0_list': self.cr_0})
                except Exception as e:
                    print(e)



if __name__ == '__main__':
    from scipy.io import loadmat
    from utils.RTobst_fdccc import RTobst_fdccc
    app = QApplication(sys.argv)


    # TODO: 把这些参数全变成按钮，数据变成打开文件夹导入的方式
    current_shot = 0
    vmin, vmax, dv = 100, 800, 1
    fmin, fmax, df = 3, 30, 0.1
    f = np.arange(fmin, fmax, df)
    v = np.arange(vmin, vmax, dv)

    mat = loadmat('/Users/zhangzhiyu/MyProjects/dasQt/CCF/2025-01-24-19-13-57-out_stacks.mat')
    # mat = loadmat('/Users/zhangzhiyu/MyProjects/dasQt/CCF/2025-01-15-09-14-09-out_stacks.mat')
    seismo = mat['data']
    dx = mat['dx'].item()
    dt = mat['dt'].item()
    dshot = mat['dshot'].item()

    print(dx, dt, dshot, seismo.shape)

    seismo = np.transpose(seismo, (1, 2, 0))  # -> (nt, noffset, nshot)

    nt, ng, nshot = seismo.shape

    cr_0_list, m3_list = [], []
    ini_list = [0] * nshot
    f1 = None



    for ishot in range(nshot):
        # 注意：RTobst_fdccc 内部会用 ishot 计算 start = m + ishot * dshot
        # 所以这里传 ishot，本身不要再乘 dshot，否则 ini[ishot] 可能越界
        cr_0, m3, f1, v1 = RTobst_fdccc(
            seismo[:, :, ishot], ishot, dx=dx, dt=dt, f=f, v=v,
            ini=ini_list
        )
        cr_0_list.append(cr_0)
        m3_list.append(m3)
    cr_0_list = np.array(cr_0_list).T
    m3_list = np.array(m3_list).T

    # 使用 RTobst_fdccc 返回的频率轴，避免长度不一致
    if f1 is not None:
        f = f1
        # 若长度仍不一致，做最小长度裁剪
        nf = min(len(f), cr_0_list.shape[0])
        if len(f) != nf:
            f = f[:nf]
        if cr_0_list.shape[0] != nf:
            cr_0_list = cr_0_list[:nf, :]
        if m3_list.shape[0] != nf:
            m3_list = m3_list[:nf, :, :]


    window = MainWindow(cr_0_list, m3_list, f, vmin, vmax, dv)
    window.show()
    sys.exit(app.exec())
