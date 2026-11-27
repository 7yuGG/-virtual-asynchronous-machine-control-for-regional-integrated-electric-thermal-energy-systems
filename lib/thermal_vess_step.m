function [T_next, dT_dt, Q_vess] = thermal_vess_step(T_in, P_EB, T_out, Q_win, p_th, Ts)
% THERMAL_VESS_STEP 建筑热负荷与 VESS 虚拟储能单步离散更新 (主文献式 1-10)
%
% 输入:
%   T_in   [degC]   当前步室内温度
%   P_EB   [W]      电锅炉输入电功率
%   T_out  [degC]   室外温度
%   Q_win  [W]      窗户太阳辐射得热 (无辐射数据时传 0)
%   p_th   [struct] 热系统参数结构体 (p.th)
%   Ts     [s]      热模型离散步长
% 输出:
%   T_next [degC]   下一步室内温度
%   dT_dt  [degC/s] 当前室内温变率 (供 P4 自适应惯量计算)
%   Q_vess [W]      VESS 充/放热功率 (正=充热储热, 负=放热, 按 Fig.8(b) 约定)

% 1. 电锅炉功率限幅与电-热转换 (主文献式 1, 2)
P_sat  = min(max(P_EB, p_th.P_EB_min), p_th.P_EB_max);
Q_heat = p_th.mu * P_sat;

% 2. 围护结构传热损失与室温微分方程 (主文献式 4, 5, 6)
Q_loss = (T_in - T_out) / p_th.R_eq;
dT_dt  = (Q_heat + Q_win - Q_loss) / p_th.C_th;

% 3. 一阶线性热平衡方程精确指数离散更新，对 1 ms (15 s 场景) 与 60 s (24 h 场景) 均无条件稳定
a      = 1 / (p_th.C_th * p_th.R_eq);             % 热时间常数倒数 1/tau_th [1/s]
T_eq   = T_out + (Q_heat + Q_win) * p_th.R_eq;    % 当前热输入对应的稳态平衡室温
T_next = T_eq + (T_in - T_eq) * exp(-a * Ts);

% 4. VESS 虚拟储能充/放热功率 (主文献式 10): 与维持 T_norm 所需热功率之差
Q_without = (p_th.T_norm - T_out) / p_th.R_eq - Q_win;
Q_vess    = Q_heat - Q_without;
end
