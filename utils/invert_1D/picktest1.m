%% 清理环境并添加路径
clear;                             % 清空 MATLAB 工作空间变量
addpath('./Code')                  % 添加包含函数代码的路径
addpath('./manual')                % 添加手动拾取的路径

%% 加载地震数据
load('build_1Dmodel_outcrop.mat');   % 加载包含地震记录的 .mat 文件
seismo_v_d = datas;                  % 变量赋值，datas 为三维数组
[nt, ng, ns] = size(seismo_v_d);     % 获取时间采样点数、接收点数、炮点数

%% Mute处理（可选）
% vv = 300; taper = nt;
% vv1 = 700;
% for is = 1
%     i = 1;
%     [seismo_v_m(:,:,is), ~] = GW_mute(seismo_v_d(:,:,is), taper, gx, sx(i), 400, vv, dt, 20);
%     [seismo_v_m(:,:,is), ~] = GW_mute1(seismo_v_m(:,:,is), taper, gx, sx(i), 50, vv1, dt, 20);
% end

%% 自动拾取频散曲线参数设置
vmin = 100;       % 最小速度（m/s）
vmax = 1000;      % 最大速度（m/s）
dv = 1;           % 速度步长
np = vmax - vmin + 1;  % 速度采样数
df = 1;           % 频率步长
fmin = 25;        % 最小频率
fmax = 80;        % 最大频率
f = fmin:df:fmax; % 频率范围向量

m = 0;            % 模式（0 表示正偏移）
M = 1;            % 是否使用多炮数据
FK = 0;           % 是否使用 FK 方法（0 表示不使用）
offset = 18;      % 忽略边缘接收点数量
dx = 1;           % 道间距
sx = 1:dx:ns;     % 炮点位置
gx = 1:dx:ng;     % 接收点位置

ini = zeros(1, ns);  % 初始化频率索引（0 表示自动拾取）

% % 若需手动选初始频率，可取消注释以下代码：
% fp = [8, 30;
%       20, 45;
%       21, 36;
%       37, 60];   % 每行 [炮点编号, 起始频率]
% for i = 1:size(fp, 1)
%     ini(fp(i,1)) = find(abs(f - fp(i,2)) < df/10, 1);
% end

%% 自动提取频散能量图与初始频散曲线
for is = find(sx <= gx(ng - offset - m + 1))
    % RTobst_fdccc 函数计算频散曲线和频散能量图
    % cr_0: 初始频散曲线 (nf × ns)
    % m3: 频散能量图 (nv × nf × ns)
    [cr_0(:, is), m3(:, :, is)] = RTobst_fdccc(seismo_v_d(:,:,is), is, df, dt, np, ...
                                               vmin, vmax, fmin, fmax, nt, ng, ...
                                               dx, offset, m, FK, M, ini);

    % 其他方法可选：
    % [cr_1(:,is), m2(:,:,is)] = RTobst(...);
    % [cr_0c(:,is), m3c(:,:,is)] = RTobst_fdc(...);
end

%% 曲线后处理：平滑与修正
cr_0 = rgpick1(cr_0, m3, f, vmin, vmax);  % 初步自动拾取处理
cr_0 = rgpick2(cr_0, m3, f, vmin, vmax);  % 二次优化处理