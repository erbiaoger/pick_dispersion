import numpy as np
from scipy.fft import fft
from .pickFDC import pickFDC  # 你需要提供这个函数
# from fk_filter import fk_filter     # 如使用 FK 滤波，你需要提供 fk_filter 函数
# from .dispersion import get_dispersion
from dasQt.dispersion import phase_shift
from dasQt.core.dispersion_components.utils import choose_cc_half



def RTobst_fdccc(seismo_v1, ishot, dx, dt , f, v, ini):

    cc = choose_cc_half(seismo_v1, prefer_down=False, prefer_up=False, prefer_energy=True)

    new_f, c, ml = phase_shift(cc, dx, dt, f, v)

    # 调用pickFDC进行频散曲线提取
    cr_0 = pickFDC(ml, cc, dt, new_f, ini[ishot])

    # 输出速度索引形式（后面+vmin-1得到速度）
    return cr_0 + v.min(), ml, new_f, c