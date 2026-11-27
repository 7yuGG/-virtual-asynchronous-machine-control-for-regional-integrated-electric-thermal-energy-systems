function sm = metrics_step(t, y, t_step, t_end, y0_override)
% METRICS_STEP  统一阶跃响应动态指标计算函数 (以实测稳态值 y_ss 为基准，P-B 整改)
%
% 输入:
%   t           [Nx1]    时间向量 [s]
%   y           [Nx1]    响应曲线向量 (如交换功率 P_acdc [kW])
%   t_step      [double] 阶跃发生时刻 [s] (如 9.0)
%   t_end       [double] 该阶跃时段结束时刻 [s] (如 11.95)
%   y0_override [double] (可选) 阶跃前初值 y0; 若缺省则自动取 [t_step-0.2, t_step) 的实测均值
%
% 输出结构体 sm:
%   .y0            阶跃前稳态值
%   .y_ss          阶跃段末尾 15% 窗口的实测稳态均值
%   .dy            实测阶跃幅值 (y_ss - y0)
%   .y_peak        阶跃方向上的极值 (峰值或谷值)
%   .overshoot_pct 基于实测稳态值 y_ss 的超调百分比 [%]
%   .rise_time_ms  基于实测阶跃幅值 dy 的 10%~90% 上升时间 [ms]

if nargin < 5 || isempty(y0_override)
    idx_pre = (t >= max(t(1), t_step - 0.25)) & (t < t_step);
    if any(idx_pre)
        y0 = mean(y(idx_pre));
    else
        y0 = y(find(t <= t_step, 1, 'last'));
    end
else
    y0 = y0_override;
end

% 提取阶跃区间数据并计算末尾 15% 窗口的实测稳态值 y_ss
idx_seg = (t >= t_step) & (t <= t_end);
t_seg   = t(idx_seg) - t_step;
y_seg   = y(idx_seg);

T_win   = t_end - t_step;
idx_ss  = t_seg >= 0.85 * T_win;
y_ss    = mean(y_seg(idx_ss));
dy      = y_ss - y0;

sm.y0   = y0;
sm.y_ss = y_ss;
sm.dy   = dy;

if abs(dy) < 0.5
    sm.y_peak        = y_ss;
    sm.overshoot_pct = 0;
    sm.rise_time_ms  = NaN;
    return;
end

% 按阶跃方向 (正向或负向) 统一归一化为正向进度 s_norm(t) = (y(t) - y0) / dy
s_norm = (y_seg - y0) / dy;
s_max  = max(s_norm);

if dy > 0
    sm.y_peak = max(y_seg);
else
    sm.y_peak = min(y_seg);
end

sm.overshoot_pct = max(0, (s_max - 1.0) * 100);

i10 = find(s_norm >= 0.10, 1, 'first');
i90 = find(s_norm >= 0.90, 1, 'first');
if ~isempty(i10) && ~isempty(i90) && i90 >= i10
    sm.rise_time_ms = (t_seg(i90) - t_seg(i10)) * 1e3;
else
    sm.rise_time_ms = NaN;
end
end
