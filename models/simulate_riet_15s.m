function sim_res = simulate_riet_15s(p, cfg)
% SIMULATE_RIET_15S  P5 阶段：15 s 电-热多速率协同仿真主驱动函数 (纯 MATLAB)
%
% 对应主文献 §3.3 "大小步长分组离散协同求解" 与大纲 §4 P5:
%   - 小步长 Ts_e (50 us): 更新交流微网 (ac_microgrid_step) 与 VAM 变流器 (vam_converter_step)
%   - 大步长 Ts_th (1 ms): 更新建筑热模型与 VESS (thermal_vess_step) 及自适应惯量 (adaptive_J)
%
% 输入:
%   p   [struct] init_params() 生成的全局参数结构体
%   cfg [struct] 工况配置:
%         .name         [char]    工况名称
%         .enable_vess  [logical] true = 启用 VESS 实时功率平衡; false = 无 VESS (恒功率 75 kW)
%         .inertia_mode [char]    'large' (J=4) | 'small' (J=0.1) | 'adaptive' (自适应) | 'nominal' (J=1)
% 输出:
%   sim_res [struct] 含时间序列 (t, P_acdc, P_dg, P_load, f_ac, f_vam, T_in, Q_vess, J, u_dc) 及量化指标 metrics

Ts_e  = 5e-5;                                   % 电气与 VAM 控制小步长 50 us (20 kHz)
Ts_th = p.sim.Ts_th_15s;                        % 热系统与自适应惯量大步长 1 ms (1 kHz)
ratio = round(Ts_th / Ts_e);                    % 多速率步长比 20:1

t_e     = (0:Ts_e:p.sim.T_end_15s)';
N_e     = numel(t_e);
idx_log = 1:ratio:N_e;
t_log   = t_e(idx_log);
N_log   = numel(t_log);

% 1. 构造 15 s 交流侧负荷变化序列: 0-3s 90kW | 3-6s 140kW (+50kW) | 6-9s 90kW | 9-12s 40kW (-50kW) | 12-15s 90kW
P_load_seq = 90e3 + 50e3*(t_e >= 3 & t_e < 6) - 50e3*(t_e >= 9 & t_e < 12);

% 2. 初始化 VAM、AC 微网与建筑热系统状态在 t=0 精确稳态工作点
P_exch_0 = p.ac.P_exch_base;                    % 75 kW
switch cfg.inertia_mode
    case 'large',   J_cur = p.vam.J_large;
    case 'small',   J_cur = p.vam.J_small;
    otherwise,      J_cur = p.vam.J0;
end

% 精确解析初始化 t=0 稳态工作点 (兼容 single_dg 与 Ref.[35] 原版 two_dg，含线路潮流与 Q-V 下垂)
p_ac   = p.ac;
st_ac0 = struct();
R_dum0 = p_ac.V_ll^2 / P_exch_0;
[st_ac0, out_ac0] = ac_microgrid_step(st_ac0, p.ac.P_load_base, [0; 0], R_dum0, p_ac, Ts_e);
st_vam = struct();
[st_vam, out_vam] = vam_converter_step(st_vam, out_ac0.v2_dq, st_ac0.theta, out_ac0.w_bus2, P_exch_0, 0, J_cur, p, Ts_e);

st_ac  = struct();
[st_ac, out_ac] = ac_microgrid_step(st_ac, p.ac.P_load_base, out_vam.i_DQ, inf, p_ac, Ts_e);
p_ac.P_star     = st_ac.P_f;
p_ac.Q_star     = st_ac.Q_f;
P_dg_star_tot   = sum(p_ac.P_star);

% 按原文 Fig.4(a)/(b)/(c) 实行 t=0 s 有功冷启动 (有功电流 i_sq 从 0 起步爬升至 75 kW，d 轴维持额定励磁电流 i_sd0 以建立初始转子磁链 psi_rd0)
st_vam = struct();
[st_vam, out_vam] = vam_converter_step(st_vam, out_ac.v2_dq, st_ac.theta, out_ac.w_bus2, P_exch_0, 0, J_cur, p, Ts_e);
st_vam.is_dq(2) = 0;
st_vam.xi_P     = 0;
st_vam.xi_iq    = 0;
dv0             = wrapToPi(st_vam.theta - st_ac.theta);
out_vam.i_DQ    = [st_vam.is_dq(1)*sin(dv0); -st_vam.is_dq(1)*cos(dv0)];

T_in    = p.th.T_init;                          % 初始室温 20.0 degC
dT_dt   = 0;
dT_filt = 0;
Q_vess  = 0;

% 3. 预分配 1 ms 分辨率日志数组
P_acdc_log = zeros(N_log, 1);
P_dg_log   = zeros(N_log, 1);
P_load_log = zeros(N_log, 1);
f_ac_log   = zeros(N_log, 1);
f_vam_log  = zeros(N_log, 1);
T_in_log   = zeros(N_log, 1);
Q_vess_log = zeros(N_log, 1);
J_log      = zeros(N_log, 1);
udc_log    = zeros(N_log, 1);

j = 1;
for k = 1:N_e
    P_load_k = P_load_seq(k);
    dP_load  = P_load_k - p.ac.P_load_base;

    % --- A. 生成 VAM 有功交换功率参考 P* (严格物理微网总功率平衡: 计及真实负荷电压特性与 0.2 Ohm 线损) ---
    if cfg.enable_vess
        P_ref_k = P_dg_star_tot - out_ac.P_load_act - out_ac.P_loss;
        % 室温舒适区间 [T_min, T_max] = [16, 24] degC 越限闭锁保护
        if T_in <= p.th.T_min && P_ref_k < P_exch_0
            P_ref_k = P_exch_0;
        elseif T_in >= p.th.T_max && P_ref_k > P_exch_0
            P_ref_k = P_exch_0;
        end
        P_ref_k = min(max(P_ref_k, p.th.P_EB_min), p.th.P_EB_max);
    else
        % 无 VESS 对照组: 交换功率恒定为 75 kW，不参与电网实时功率平衡
        P_ref_k = P_exch_0;
    end

    % --- B. 小步长 (50 us) 更新 VAM 变流器与交流微网 ---
    [st_vam, out_vam] = vam_converter_step( ...
        st_vam, out_ac.v2_dq, st_ac.theta, out_ac.w_bus2, P_ref_k, 0, J_cur, p, Ts_e);
    [st_ac, out_ac]   = ac_microgrid_step( ...
        st_ac, P_load_k, out_vam.i_DQ, inf, p_ac, Ts_e);

    % --- C. 大步长 (1 ms) 更新建筑热负荷 VESS 与自适应惯量 J(t) ---
    if mod(k - 1, ratio) == 0
        [T_next, dT_dt, Q_vess] = thermal_vess_step( ...
            T_in, out_vam.P_ac_dc, p.th.T_out_nom, 0, p.th, Ts_th);
        if strcmp(cfg.inertia_mode, 'adaptive')
            [J_cur, dT_filt] = adaptive_J(T_next, dT_dt, dT_filt, p, Ts_th);
        end

        % 交流侧频率观测量: 真实交流微网 Bus 1 频率 out_ac.f_Hz (Ref.[35] 式 6) 与 VAM 同步频率 out_vam.f_vam 各自独立记录
        f_ac_obs = out_ac.f_Hz;

        P_acdc_log(j) = out_vam.P_ac_dc / 1e3;  % kW
        P_dg_log(j)   = out_ac.P_dg / 1e3;      % kW
        P_load_log(j) = P_load_k / 1e3;         % kW
        f_ac_log(j)   = f_ac_obs;               % Hz
        f_vam_log(j)  = out_vam.f_vam;          % Hz
        T_in_log(j)   = T_in;                   % degC
        Q_vess_log(j) = Q_vess / 1e3;           % kW
        J_log(j)      = J_cur;                  % pu
        udc_log(j)    = out_vam.u_dc;           % V

        T_in = T_next;
        j = j + 1;
    end
end

% 4. 封装时间序列与自动计算量化验收指标
sim_res.cfg    = cfg;
sim_res.t      = t_log;
sim_res.P_acdc = P_acdc_log;
sim_res.P_dg   = P_dg_log;
sim_res.P_load = P_load_log;
sim_res.f_ac   = f_ac_log;
sim_res.f_vam  = f_vam_log;
sim_res.T_in   = T_in_log;
sim_res.Q_vess = Q_vess_log;
sim_res.J      = J_log;
sim_res.u_dc   = udc_log;

% 计算关键阶段指标 (3~6s 与 9~12s，P-B 整改: 统一调用 metrics_step 以实测稳态值为基准)
idx_3_6  = (t_log >= 3.0) & (t_log <= 5.95);
idx_9_12 = (t_log >= 9.0) & (t_log <= 11.95);

sm9 = metrics_step(t_log, P_acdc_log, 9.0, 11.95);
m.P_min_3s       = min(P_acdc_log(idx_3_6));
m.P_ss_9s        = sm9.y_ss;
m.P_max_9s       = sm9.y_peak;
m.overshoot_9s   = sm9.overshoot_pct;
if cfg.enable_vess
    m.rise_time_ms = sm9.rise_time_ms;
else
    m.rise_time_ms = NaN;
end
m.f_nadir_3s     = min(f_ac_log(idx_3_6));
m.f_ss_3_6s      = f_ac_log(find(t_log <= 5.95, 1, 'last'));
m.f_peak_9s      = max(f_ac_log(idx_9_12));
m.f_ss_9_12s     = f_ac_log(find(t_log <= 11.95, 1, 'last'));
m.T_min          = min(T_in_log);
m.T_max          = max(T_in_log);
m.J_max_3s       = max(J_log(idx_3_6));
m.J_min_6s       = min(J_log(t_log >= 6.0 & t_log <= 8.9));

sim_res.metrics = m;
end
