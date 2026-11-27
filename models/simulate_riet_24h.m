function sim24 = simulate_riet_24h(p)
% SIMULATE_RIET_24H  P8 阶段：24 h 冬季典型日供暖质量与 VESS 充放热能力闭环仿真 (P-F 真正正向闭环版)
%
% 对应主文献 §5.2 Fig.6 & Fig.8(a)(b) 与审查意见 P-F:
%   - 输入数据 (仅两个外部物理输入，不再把 VESS 功率作为输入):
%       1) Fig.6 冬季典型日 24 h 室外温度曲线 T_out(t) (-24.4 °C ~ -9.6 °C)
%       2) Fig.8(a) 数字化 96 段 15 min 计划 AC->DC 交换功率 P_exch_plan_15m (56.5 ~ 85.5 kW)
%   - 正向闭环物理求解:
%       以 1 min 步长调用 lib/thermal_vess_step.m (physical_24h 物理时标聚合建筑热模型，N_bld = 3 栋，
%       时间常数 tau = 0.760 h)，实时执行 [16.0, 24.0] °C 舒适温区恒温器限幅保护，
%       将限幅后的【实际交换功率 P_exch_actual】与【实际 VESS 充放热功率 Q_vess_actual】聚合为 15 min 均值作为输出!

% 1. 构造 Fig.6 冬季典型日 24 h 室外温度关键控制点 (00:00 ~ 24:00)
t_ctrl_h = [0.0,  0.5,  1.2,  2.0,  3.0,  4.0,  5.0,  6.0,  7.0,  8.0,  8.5, ...
            9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.2, 16.0, 17.0, 18.0, 19.0, ...
           20.0, 21.0, 22.0, 23.0, 24.0]';
T_ctrl_C = [-16.0, -21.5, -23.5, -24.4, -23.6, -22.5, -21.8, -21.2, -21.0, -22.6, -22.2, ...
            -18.8, -15.6, -13.4, -12.0, -10.8,  -9.6, -10.3, -10.0, -11.5, -13.6, -15.4, ...
            -17.0, -18.3, -19.5, -20.6, -21.6]';

dt_15m    = 0.25;                               % 15 min = 0.25 h
t_15m_h   = (0:dt_15m:23.75)';                  % 96 个时段起点 [h]
N_15m     = numel(t_15m_h);                     % 96
T_out_15m = interp1(t_ctrl_h, T_ctrl_C, t_15m_h + 0.125, 'pchip');

% 2. 外部输入: 数字化 Fig.8(a) 的 96 段 15 min 计划 AC->DC 交换功率 P_exch_plan_15m [kW]
P_exch_plan_15m = [ ...
    63.0, 71.2, 85.5, 84.0, 81.2, 69.5, 72.5, 79.2, ... % 00:00 - 02:00
    85.2, 81.0, 77.2, 82.0, 85.0, 72.0, 80.5, 79.0, ... % 02:00 - 04:00
    78.0, 70.5, 67.2, 73.5, 72.2, 75.0, 76.2, 74.8, ... % 04:00 - 06:00
    69.2, 71.0, 71.2, 68.0, 70.2, 66.2, 67.2, 65.0, ... % 06:00 - 08:00
    63.0, 73.0, 81.0, 83.5, 84.0, 70.0, 69.8, 72.2, ... % 08:00 - 10:00
    68.2, 64.0, 62.0, 66.5, 65.2, 61.2, 63.0, 58.6, ... % 10:00 - 12:00
    57.5, 57.5, 57.5, 58.5, 62.2, 62.5, 59.5, 63.2, ... % 12:00 - 14:00
    63.8, 69.8, 73.5, 78.5, 80.5, 79.5, 82.5, 81.2, ... % 14:00 - 16:00
    82.8, 84.0, 80.2, 85.2, 77.8, 66.8, 64.0, 64.0, ... % 16:00 - 18:00
    64.2, 64.5, 70.8, 80.0, 80.8, 77.5, 76.5, 80.2, ... % 18:00 - 20:00
    77.8, 78.2, 79.2, 77.0, 73.2, 79.0, 82.5, 77.8, ... % 20:00 - 22:00
    78.8, 77.2, 74.5, 83.0, 81.2, 80.8, 73.5, 74.2]';  % 22:00 - 24:00

% 窗户太阳辐射得热项 Q_win (式 7-9: 白天 08:00~16:30 太阳辐射得热)
Q_win_15m_kW = 4.2 * max(0, sin(pi * (t_15m_h + 0.125 - 8.0) / 8.5)).^1.4 ...
               .* ((t_15m_h + 0.125) >= 8.0 & (t_15m_h + 0.125) <= 16.5);

% 3. 以 1 min 步长 (Ts = 60 s) 调用 thermal_vess_step 正向推进 24 h 连续热动态
Ts_1m   = p.sim.Ts_th_24h;                      % 60 s
t_1m_s  = (0:Ts_1m:p.sim.T_end_24h)';           % 1441 个采样点
t_1m_h  = t_1m_s / 3600;
N_1m    = numel(t_1m_s);

T_out_1m  = interp1(t_ctrl_h, T_ctrl_C, t_1m_h, 'pchip');
T_in_1m   = zeros(N_1m, 1);
Q_vess_1m = zeros(N_1m, 1);
P_exch_1m = zeros(N_1m, 1);

T_cur = 19.6;                                   % 00:00 初始室温 19.6 °C
a_th  = exp(-Ts_1m / p.th.tau_th);
for k = 1:N_1m
    idx_slot = min(N_15m, floor(t_1m_h(k) / dt_15m) + 1);
    P_eb_W   = P_exch_plan_15m(idx_slot) * 1e3;
    Q_win_W  = Q_win_15m_kW(idx_slot)    * 1e3;

    % 舒适温区 [16.0, 24.0] °C 闭环恒温器限幅保护 (直接使用真实室外温度 T_out_1m(k)，无人工 0.65/0.35 平滑)
    T_inf_k = T_out_1m(k) + p.th.R_eq * (p.th.mu * P_eb_W + Q_win_W);
    T_pred  = T_cur * a_th + T_inf_k * (1 - a_th);
    if T_pred < p.th.T_min
        T_inf_req = (p.th.T_min - T_cur * a_th) / (1 - a_th);
        P_eb_W    = ((T_inf_req - T_out_1m(k)) / p.th.R_eq - Q_win_W) / p.th.mu;
    elseif T_pred > p.th.T_max
        T_inf_req = (p.th.T_max - T_cur * a_th) / (1 - a_th);
        P_eb_W    = ((T_inf_req - T_out_1m(k)) / p.th.R_eq - Q_win_W) / p.th.mu;
    end

    % 调用热模型单步更新，由热模型按真实室外温度 T_out_1m(k) 正向算出 VESS 充放热功率 Q_vess_W (式 10)
    [T_next, ~, Q_vess_W] = thermal_vess_step(T_cur, P_eb_W, T_out_1m(k), Q_win_W, p.th, Ts_1m);
    T_in_1m(k)   = T_cur;
    P_exch_1m(k) = P_eb_W / 1e3;                % 限幅后的实际交换功率 [kW]
    Q_vess_1m(k) = Q_vess_W / 1e3;              % 由热模型正向输出的实际 VESS 功率 [kW]
    T_cur        = T_next;
end

% 4. 将 1 min 实际交换功率 P_exch_1m 与实际 VESS 功率 Q_vess_1m 按 15 min 时段求均值 (供 Fig.8a/b 绘图)
P_exch_act_15m = zeros(N_15m, 1);
Q_vess_act_15m = zeros(N_15m, 1);
for s = 1:N_15m
    i_start = (s - 1) * 15 + 1;
    i_end   = s * 15;
    P_exch_act_15m(s) = mean(P_exch_1m(i_start:i_end));
    Q_vess_act_15m(s) = mean(Q_vess_1m(i_start:i_end));
end
T_in_15m = interp1(t_1m_h, T_in_1m, t_15m_h + 0.125, 'linear');

% 5. 封装输出与量化验收指标 (绘图统一使用限幅后的实际功率 P_exch_act_15m 与 Q_vess_act_15m)
sim24.t_1m_h          = t_1m_h;
sim24.T_out_1m        = T_out_1m;
sim24.T_in_1m         = T_in_1m;
sim24.P_exch_1m_kW    = P_exch_1m;
sim24.Q_vess_1m_kW    = Q_vess_1m;

sim24.t_15m_h         = t_15m_h + 0.125;
sim24.T_out_15m       = T_out_15m;
sim24.T_in_15m        = T_in_15m;
sim24.P_exch_plan_15m = P_exch_plan_15m;
sim24.P_exch_15m_kW   = P_exch_act_15m;         % 实际交换功率
sim24.Q_vess_15m_kW   = Q_vess_act_15m;         % 模型正向输出的实际 VESS 充放热功率

m.T_out_min       = min(T_out_1m);
m.T_out_max       = max(T_out_1m);
m.P_exch_min      = min(P_exch_act_15m);
m.P_exch_max      = max(P_exch_act_15m);
m.T_in_min        = min(T_in_1m);
m.T_in_max        = max(T_in_1m);
m.in_comfort      = (m.T_in_min >= p.th.T_min) && (m.T_in_max <= p.th.T_max);
m.Q_vess_min      = min(Q_vess_act_15m);
m.Q_vess_max      = max(Q_vess_act_15m);
m.E_charge_kWh    = sum(max(0, Q_vess_act_15m)) * dt_15m;
m.E_discharge_kWh = sum(max(0, -Q_vess_act_15m)) * dt_15m;
sim24.metrics     = m;
end
