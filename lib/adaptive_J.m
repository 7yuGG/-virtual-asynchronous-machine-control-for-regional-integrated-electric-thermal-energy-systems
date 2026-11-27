function [J_out, dT_filt] = adaptive_J(T_in, dT_dt, dT_filt_prev, p, Ts)
% ADAPTIVE_J 基于室内温度变化率的自适应虚拟惯量控制 (主文献 §3.2 式 42, 路线 B 对称参数版)
%
% 控制机理 (主文献式 42):
%   - 统一采用单一对称惯量补偿系数 tau_sym (不再为拟合原图峰/谷值而分别凑不对称系数)
%   - 偏离设定温度 (dir_x > 0) 时增大惯量 J > J0; 回归设定温度 (dir_x < 0) 时减小惯量 J < J0

pv = p.vam;
pt = p.th;

% 1. 对温变率 dT/dt 做一阶低通滤波，抑制离散步进高频尖峰
alpha   = Ts / (pv.Tf_dT + Ts);
dT_filt = dT_filt_prev + alpha * (dT_dt - dT_filt_prev);

% 2. 计算平滑符号函数 sign(T_in - T_norm)
sgn_T = tanh((T_in - pt.T_norm) / 0.005);
dir_x = sgn_T * dT_filt;

% 3. 按主文献式 (42) 对称计算自适应惯量 J
if dir_x >= 0
    k_up  = (pt.T_max - pt.T_norm) / pt.T_norm; % 0.2
    J_raw = pv.J0 + k_up * (pv.tau_sym * dir_x);
else
    k_dn  = (pt.T_norm - pt.T_min) / pt.T_norm; % 0.2
    J_raw = pv.J0 + k_dn * (pv.tau_sym * dir_x);
end

% 4. 上下限幅 [J_min, J_max] = [0.1, 4.0]
J_out = min(max(J_raw, pv.J_min), pv.J_max);
end
