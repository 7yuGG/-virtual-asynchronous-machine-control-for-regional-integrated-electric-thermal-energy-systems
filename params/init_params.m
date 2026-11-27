function p = init_params(varargin)
% INIT_PARAMS 初始化 RIETES-VAM 复现工程的所有参数与模型假设开关 (路线 B: 物理修正版)
%
% 用法:
%   p = init_params()
%   p = init_params('thermal_mode', 'physical_24h', 'ac_topology', 'two_dg')
%
% 依据文献:
%   [主文献] Wang R, Li M-J, et al. Sci China Tech Sci, 2024, 67(7): 2074-2086
%   [Ref.35] Li Z, Shahidehpour M. IEEE Trans Smart Grid, 2019, 10(2): 2080-2095

%% 0. 解析可选开关 (对应 docs/assumptions_log.md 中的工程假设)
ip = inputParser;
ip.addParameter('thermal_mode',  'fast_15s',            @(s) ismember(s, {'fast_15s', 'physical_24h'}));
ip.addParameter('ac_topology',   'single_dg',           @(s) ismember(s, {'single_dg', 'two_dg'}));
ip.addParameter('dq_convention', 'amplitude_invariant', @(s) ismember(s, {'amplitude_invariant', 'power_invariant'}));
ip.addParameter('boiler_mode',   'regulated_dc',        @(s) ismember(s, {'regulated_dc', 'resistive'}));
ip.addParameter('inertia_mode',  'adaptive',            @(s) ismember(s, {'large', 'small', 'adaptive', 'nominal'}));
ip.parse(varargin{:});
opt = ip.Results;

p = struct();
p.opt = opt;

%% 1. 仿真步长与多速率设置 (对应主文献 §3.3)
p.sim.Ts_elec   = 5e-5;     % 电气与控制小步长 [s] (50 us)
p.sim.Ts_ctrl   = 5e-5;     % VAM/双环控制步长 [s]
p.sim.Ts_th_15s = 1e-3;     % 15 s 场景下热模型与自适应惯量步长 [s] (1 ms)
p.sim.Ts_th_24h = 60;       % 24 h 场景步长 [s] (1 min)
p.sim.T_end_15s = 15;       % 15 s 场景仿真总时长 [s]
p.sim.T_end_24h = 24*3600;  % 24 h 场景仿真总时长 [s]

%% 2. 交流微网参数 (主文献 50 Hz + Ref.[35] Table I 原表参数)
p.ac.f_nom   = 50;                      % 额定频率 [Hz]
p.ac.w_nom   = 2 * pi * p.ac.f_nom;     % 额定角频率 314.1593 [rad/s]
p.ac.V_ll    = 400;                     % 线电压有效值基准 [V] (Ref.[35] V*_inv = 400 V)
p.ac.V_ph_rms  = p.ac.V_ll / sqrt(3);   % 相电压有效值 230.94 [V]
p.ac.V_ph_peak = p.ac.V_ph_rms * sqrt(2); % 相电压峰值 326.60 [V]

% dq 变换公约换算因子: Ref.[35] 用功率不变 dq, 主文献 VAM 用幅值不变 dq (假设 A09)
p.ac.alpha_dq = sqrt(3/2);

% 交流线路与负荷阻抗 (来自 Ref.[35] Table I)
p.ac.R_line = 0.2;          % 线路电阻 [Ohm]
p.ac.L_line = 1e-3;         % 线路电感 [H]
p.ac.R_load1_ref = 1.0;     % Ref.[35] Load 1 [Ohm]
p.ac.L_load1_ref = 1.5e-3;  % Ref.[35] Load 1 [H] (-R/L = -666.7 s^-1)
p.ac.R_load2_ref = 2.0;     % Ref.[35] Load 2 [Ohm]
p.ac.L_load2_ref = 1.5e-3;  % Ref.[35] Load 2 [H]

% 功率测量一阶低通滤波器截止频率 [rad/s] (Ref.[35] Table I 缺省, 采用微网文献经典 5 Hz = 10*pi)
p.ac.w_c = 10 * pi;         % 31.4159 rad/s (假设 A04)

% 基准工况功率 (主文献 §5)
p.ac.P_load_base = 90e3;    % 交流基础负荷 [W]
p.ac.P_exch_base = 75e3;    % 稳态 AC->DC 交换功率 [W]
p.ac.P_dg_total  = p.ac.P_load_base + p.ac.P_exch_base; % 165 kW
p.ac.dP_step     = 50e3;    % 负荷阶跃幅值 [W]

% 15 s 仿真负荷阶跃序列 (3s +50kW, 6s 恢复, 9s -50kW, 12s 恢复)
p.ac.load_step_time  = [0,    3,     6,    9,     12,   15];
p.ac.load_step_power = [90e3, 140e3, 90e3, 40e3,  90e3, 90e3];

% 下垂控制参数: 严格使用 Ref.[35] Table I 原表双机并联等效值 (假设 A03/A13)
%   m_P = (1/6.3e-5 + 1/9.4e-5)^(-1) = 3.772e-5 (rad/s)/W
switch opt.ac_topology
    case 'single_dg'
        p.ac.M = 1;
        p.ac.L = 1;
        p.ac.m_P       = 3.772e-5;  % [rad/s / W] Ref.[35] 原表双机并联严格等效值
        p.ac.m_P_ref35 = 3.772e-5;
        p.ac.m_Q       = 5e-5;      % [V / Var]
        p.ac.P_star    = p.ac.P_dg_total;
        p.ac.Q_star    = 0;
    case 'two_dg'
        p.ac.M = 2;
        p.ac.L = 1;
        p.ac.m_P    = [6.3e-5, 9.4e-5];
        p.ac.m_Q    = [5e-5,   5e-5];
        p.ac.P_star = [2/3, 1/3] * p.ac.P_dg_total;
        p.ac.Q_star = [0, 0];
end

%% 3. VAM 变流器与控制器参数 (主文献 Table 1 + 400 V 工程频域整定)
p.vam.J0      = 1.0;        % 标称虚拟惯量 (Table 1)
p.vam.J_large = 4.0;        % 大惯量对照 (§5)
p.vam.J_small = 0.1;        % 小惯量对照 (§5)
switch opt.inertia_mode
    case 'large',    p.vam.J_init = p.vam.J_large;
    case 'small',    p.vam.J_init = p.vam.J_small;
    otherwise,       p.vam.J_init = p.vam.J0;
end
p.vam.J_min = 0.1;
p.vam.J_max = 4.0;

% 机械与虚拟调速参数 (Table 1 原值)
p.vam.D   = 5.0;            % 阻尼系数 (Table 1)
p.vam.kw  = 1000;           % 虚拟调频器增益 κ_ω [W/(rad/s)] (Table 1)
p.vam.w0  = p.ac.w_nom;     % 虚拟转子初始同步角频率 [rad/s]
p.vam.wn0 = p.ac.w_nom;     % AC 微网额定角频率参考 [rad/s]

% 自适应惯量系数 (式 42): 保留原表 raw=0.005，工程采用对称尺度变换系数 tau_sym (不再做不对称双分支凑数)
p.vam.tau_raw = 0.005;      % Table 1 原表数值
p.vam.tau_sym = 1.50;       % 对称标度系数 (同时用于偏离/恢复两支，适配 15 s 场景下的 dT/dt 量级)
p.vam.Tf_dT   = 0.008;      % 室温微分一阶低通滤波时间常数 [s]

% 虚拟异步电机电磁参数 (Table 1 已给参数严格按原表: L_ls = L_lr = L_ms = 5 mH)
p.vam.L_ls = 5e-3;          % 定子漏感 [H] (Table 1)
p.vam.L_lr = 5e-3;          % 转子漏感 [H] (Table 1)
p.vam.L_ms = 5e-3;          % 互感 [H] (Table 1)
p.vam.L_m  = p.vam.L_ms;
p.vam.L_s  = p.vam.L_ls + p.vam.L_ms;   % 10 mH (式 27)
p.vam.L_r  = p.vam.L_lr + p.vam.L_ms;   % 10 mH (式 27)
p.vam.R_s  = 2.0;           % 保留字段供 P7 小信号分析参考

% 文献未给出参数 (在异步电机与变流器物理合理范围内设定):
%   1) 虚拟转子电阻 R_r_vam = 0.05 Ohm -> 转子时间常数 upsilon_r = L_r / R_r_vam = 0.20 s (典型笼型异步机转子时间常数 0.15~0.30 s)
%   2) 变流器 AC 侧 LC/RL 滤波支路参数 R_flt = 0.02 Ohm, L_flt = 1.0 mH
%   3) Fig.3 未给出的无功参考 Q* 设为虚拟异步机额定励磁无功 Q_mag = 1.5*V_base*i_sd0 (i_sd0_pu = 1.0 pu)，使式 (34) 无需任何偏置直接成立
%   4) Fig.3 未给出的功率外环 PI (k_pp, k_pi, k_qp, k_qi) 与电流内环 PI (k_ip, k_ii)
p.vam.R_r_vam = 0.05;                           % 虚拟转子电阻 [Ohm] (文献未给出，合理范围设定)
p.vam.vr      = p.vam.L_r / p.vam.R_r_vam;      % 转子时间常数 upsilon_r = L_r / R_r = 0.20 s (式 34, 35)
p.vam.R_r     = p.vam.R_r_vam;
p.vam.isd0_pu = 1.00;                           % 额定 d 轴励磁电流标幺值 (对应 Fig.3 无功参考 Q* = Q_mag)

p.vam.R_flt   = 0.02;       % 变流器交流滤波电阻 [Ohm]
p.vam.L_flt   = 1.0e-3;     % 变流器交流滤波电感 [H]

% 直流侧参数 (Table 1 C = 5 mF 已给 + 文献未给出的直流额定电压 u_dc* = 700 V)
p.vam.C_dc     = 5e-3;
p.vam.u_dc_nom = 700;
p.vam.i_o_nom  = p.ac.P_exch_base / p.vam.u_dc_nom;
p.vam.R_eb_nom = p.vam.u_dc_nom^2 / p.ac.P_exch_base;

% Fig.3 双环 PI 控制器参数 (文献未给出，按功率外环带宽 ~15 Hz、电流内环带宽 ~200 Hz 合理整定)
p.vam.k_pp = 0.18;  p.vam.k_pi = 16.0;          % 有功外环 PI: (P* - P) -> i_sq*
p.vam.k_qp = 0.18;  p.vam.k_qi = 16.0;          % 无功外环 PI: (Q* - Q) -> i_sd*
p.vam.k_ip = 1.20;  p.vam.k_ii = 120.0;         % 电流内环 PI: (i_sd* - i_sd), (i_sq* - i_sq)

% VAM 标幺化基准 (S_base = 100 kVA, 假设 A10)
p.vam.S_base = 100e3;
p.vam.V_base = p.ac.V_ph_peak;
p.vam.I_base = 2 * p.vam.S_base / (3 * p.vam.V_base); % ~204.12 A
p.vam.Z_base = p.vam.V_base / p.vam.I_base;           % ~1.60 Ohm
p.vam.L_base = p.vam.Z_base / p.ac.w_nom;             % ~5.09 mH
p.vam.T_base = p.vam.S_base / p.ac.w_nom;             % ~318.31 N·m
p.vam.psi_base = p.vam.V_base / p.ac.w_nom;           % ~1.0396 Wb
p.vam.psi_min_pu = 0.1;

% Table 1 kw=1000 按功率/角频率基准严格无量纲换算: kw_pu = kw * w_nom / S_base = 3.1416 pu
p.vam.kw_pu = p.vam.kw * p.ac.w_nom / p.vam.S_base;

%% 4. 电锅炉、建筑热模型与 VESS 参数 (主文献 §2 & Table 1)
p.th.mu        = 0.95;
p.th.P_EB_max  = 200e3;
p.th.P_EB_min  = 0;
p.th.Q_HEAT_max = p.th.mu * p.th.P_EB_max;

p.th.T_norm    = 20.0;
p.th.T_min     = 16.0;
p.th.T_max     = 24.0;
p.th.T_init    = 20.0;

% Table 1 原表物理参数 (sldemo_househeat 单位换算: h·degC/J -> degC/W)
p.th.M_dot_h   = 3600;
p.th.M_air     = 1780;
p.th.c_air     = 1000;
p.th.R_eq_raw  = 4.27e-7;                       % [h·degC/J]
p.th.R_eq_SI_1 = p.th.R_eq_raw * 3600;          % 1.5372e-3 [degC/W]
p.th.C_th_SI_1 = p.th.M_air * p.th.c_air;       % 1.78e6 [J/degC]
p.th.tau_SI_1  = p.th.C_th_SI_1 * p.th.R_eq_SI_1; % 2736.2 s (0.760 h)

% 24 h 场景: 取整数栋建筑聚合 N_bld = 3 栋 (满足约 75 kW 冬季设计负荷，不再使用小数 2.9 凑数)
p.th.N_bld     = 3;
p.th.R_eq_agg  = p.th.R_eq_SI_1 / p.th.N_bld;   % 5.124e-4 [degC/W]
p.th.C_th_agg  = p.th.C_th_SI_1 * p.th.N_bld;   % 5.34e6  [J/degC]

% 15 s 场景时间压缩等效热参数 (将 0.76 h 热时间常数按工程比例压缩至 0.25 s 以便于 15 s 联调观察)
p.th.dT_target_3s  = 0.33;
p.th.dQ_step_3s    = p.th.mu * p.ac.dP_step;
p.th.R_eq_fast     = p.th.dT_target_3s / p.th.dQ_step_3s;
p.th.tau_fast      = 0.25;
p.th.C_th_fast     = p.th.tau_fast / p.th.R_eq_fast;
p.th.T_out_fast    = p.th.T_norm - p.th.mu * p.ac.P_exch_base * p.th.R_eq_fast;

switch opt.thermal_mode
    case 'fast_15s'
        p.th.R_eq      = p.th.R_eq_fast;
        p.th.C_th      = p.th.C_th_fast;
        p.th.T_out_nom = p.th.T_out_fast;
        p.th.Q_without_0 = p.th.mu * p.ac.P_exch_base;
    case 'physical_24h'
        p.th.R_eq      = p.th.R_eq_agg;
        p.th.C_th      = p.th.C_th_agg;
        p.th.T_out_nom = p.th.T_norm - p.th.mu * p.ac.P_exch_base * p.th.R_eq_agg;
        p.th.Q_without_0 = (p.th.T_norm - p.th.T_out_nom) / p.th.R_eq_agg;
end
p.th.tau_th = p.th.C_th * p.th.R_eq;

if nargout == 0
    assignin('base', 'p', p);
    fprintf('[init_params] 参数结构体 p 已写入 base 工作区 (thermal_mode=%s, ac_topology=%s).\n', ...
        opt.thermal_mode, opt.ac_topology);
end
end
