function [cr_0, ml] = RTobst_fdccc(seismo_v1, is, df, dt, np, vmin, vmax, ...
  fmin, fmax, a, b, ds, offset, m, FK, M, ini)
% ######################################################################
% 提取频散曲线及频散能量图 (基于共炮点记录 seismo_v1)
% 输入参数说明：
% seismo_v1  - 某一炮记录的二维波场 (nt × ng)
% is         - 当前炮点索引
% df         - 频率分辨率
% dt         - 时间采样间隔
% np         - 速度采样点数
% vmin/vmax  - 最小/最大速度
% fmin/fmax  - 最小/最大频率
% a, b       - 采样点范围（一般为 nt, ng）
% ds         - 道距
% offset     - 取的道数（中心道左右各 offset）
% m          - 模式（m=0 表示正偏移，m=1 表示负偏移）
% FK         - 是否使用 FK 滤波预处理
% M          - 是否多炮合成
% ini        - 起始频率的初始索引（0 表示自动）

%% ------------------------ 构造输入子矩阵 ------------------------

% 计算右侧道的结束位置（最多 offset 个道，不能超过总道数 b）
nend = m + offset - 1 + M * is - M + 1;
if nend > b
nend = b;
end

% 提取该炮的子波场数据（时间 × 道）
uxt = seismo_v1(:, (M * is - M + 1) + m : nend);

% 实际使用的 offset（可能小于设置值）
offset = nend - (M * is - M + 1 + m) + 1;

% 计算对应接收位置的 x 坐标
x = (m + linspace(0, offset - 1, offset)) * ds;

% 可选：进行 FK 滤波
if FK == 1
uxt = fk_filter(uxt, dt, ds);  % FK 滤波
end

%% ------------------------ 频率-速度域处理 ------------------------

ccn = fix(1 / df / dt);    % FFT 点数（基于频率分辨率）
d = fft(uxt, ccn);         % 沿时间轴 FFT
d = d.';                   % 转置：频率 × 道

% 频率索引范围
lf = round(fmin / df) + 1;
nf = round(fmax / df) + 1;

% 波数向量（相位延迟）
pp = 1 ./ (vmin:vmax)';    % 波数（np × 1）

% 相移项（每个频率每个道的相移矩阵）
ll0 = 1i * 2 * pi * df * (pp * x);  % 复数相位矩阵（np × offset）

% 初始化频散能量矩阵
mm = zeros(np, nf);        % np：速度数，nf：频率数

% 向频率-速度域累加（核心成像公式）
for luoj = lf:nf
l = exp(ll0 * (luoj - 1));     % 相位修正矩阵（np × offset）
mm(:, luoj) = l * d(:, luoj);  % 相位延迟求和（即频散能量）
end

ml = abs(mm);  % 取幅值作为能量谱

% 对每一频率能量谱归一化
for luoi = lf:nf
ml(:, luoi) = ml(:, luoi) / max(ml(:, luoi));
end

% 截取指定频率范围
ml = ml(:, lf:nf);  % (np × nf)

%% ------------------------ 初始频散曲线提取 ------------------------

% 自动或手动拾取频散曲线索引
idx = pickFDC(ml, uxt, dt, fmin:df:fmax, ini(is));  % 返回每个频率对应的速度索引

% 转换为真实速度值：索引 + vmin - 1
cr_0 = idx + vmin - 1;