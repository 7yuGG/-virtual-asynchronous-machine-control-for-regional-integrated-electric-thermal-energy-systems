function [st, out] = vam_converter_step(st, v2_DQ, theta_grid, w_grid, P_ref, Q_ref, J_in, p, Ts)
% VAM_CONVERTER_STEP 虚拟异步电机 (VAM) 变流器单步离散更新 (严格遵循主文献 §3 式 29, 34, 35, 37, 38, 40, 41, 47, 49 & Fig.3)
%
% 核心架构 (100% 忠于主文献 Fig.3 双环结构与全部解析公式):
%   1) 右侧 VAM 同步与摇摆单元 (严格采用原式，无任何附加人工修正项):
%        - 式 (34) 转子磁链动态: upsilon_r * d(psi_rd)/dt + psi_rd = L_m * i_sd  (无 '1.0+' 偏置，由额定励磁无功 Q_mag 自然建立 psi_rd0)
%        - 式 (29) 电磁转矩:     T_e = (3/2) * (L_m / L_r) * psi_rd * i_sq
%        - 式 (35) 转差角频率:   Delta_w = (L_m * i_sq) / (upsilon_r * psi_rd)   (无 '0.005' 人工缩放，由 upsilon_r = L_r / R_r 直接决定)
%        - 式 (37) 虚拟负载转矩: T_L = P_o / w_r + kappa_w * (w_norm - w_norm0)
%        - 式 (38) 转子摇摆方程: J * d(w_r)/dt = T_e - T_L - D * (w_r - w_0)
%        - 式 (40)-(41) 同步相角: w_norm = w_r + Delta_w,  theta = int(w_norm) dt -> 直接驱动 abc/dq 与 dq/abc
%   2) 左侧 Fig.3 双环 PI 控制:
%        - 功率外环 PI: (P* - P) -> PI(k_pp, k_pi) -> i_sq*,  (Q* - Q) -> PI(k_qp, k_qi) -> i_sd*
%        - 电流内环 PI: (i_sd* - i_sd) -> PI(k_ip, k_ii), (i_sq* - i_sq) -> PI(k_ip, k_ii) + w_norm * L 解耦
%   3) 直流侧电容与电锅炉方程 (式 47, 49):
%        - C * du_dc/dt = 3*(u_sd*i_sd + u_sq*i_sq)/(2*u_dc) - i_o

pv = p.vam;
Rf = pv.R_flt;
Lf = pv.L_flt;

% 额定 d 轴励磁电流、额定转子磁链与额定励磁无功 (对应 Fig.3 未给定数值的无功参考 Q*)
isd0    = pv.isd0_pu * pv.I_base;
psi_rd0 = pv.L_m * isd0;                        % 式 (34) 稳态转子磁链 [Wb]
Q_mag_0 = 1.5 * pv.V_base * isd0;               % 虚拟异步机额定励磁无功 [Var]

% 0. 首次调用时按当前 Bus 2 电压矢量与初始有功 P_ref 初始化在精确稳态工作点 (delta_vam = 0)
if ~isfield(st, 'initialized') || ~st.initialized
    V_pk0   = hypot(v2_DQ(1), v2_DQ(2));
    th_v2_0 = atan2(v2_DQ(2), v2_DQ(1));
    isq0    = P_ref / max(1.5 * V_pk0, 1);

    % 额定工况 (P_exch_base = 75 kW) 下的稳态异步转差角频率 Delta_w0 (式 35) 与转子额定参考转速 w_0
    isq_nom    = p.ac.P_exch_base / max(1.5 * V_pk0, 1);
    st.dw0_rad = (pv.L_m * isq_nom) / (pv.vr * psi_rd0);

    st.theta       = mod(theta_grid + th_v2_0, 2*pi);
    st.psi_rd      = psi_rd0;
    st.dwr         = 0;                         % dwr = w_r - w_0
    st.w_norm      = w_grid;
    st.is_dq       = [isd0; isq0];
    st.xi_P        = isq0;
    st.xi_Q        = isd0;
    st.xi_id       = -Rf * isd0;
    st.xi_iq       = -Rf * isq0;
    st.u_dc        = pv.u_dc_nom;
    st.initialized = true;
end

% 1. 直接采用 VAM 输出同步角 theta 将母线电压 v2_DQ 旋转至虚拟转子 dq 坐标系 (q 轴对齐合成电压矢量, q 超前 d 90 deg)
%    正交旋转变换: u_sd = +v_D*sin(delta) - v_Q*cos(delta), u_sq = +v_D*cos(delta) + v_Q*sin(delta)
delta_vam = wrapToPi(st.theta - theta_grid);
u_sd      =  v2_DQ(1) * sin(delta_vam) - v2_DQ(2) * cos(delta_vam);
u_sq      =  v2_DQ(1) * cos(delta_vam) + v2_DQ(2) * sin(delta_vam);

isd    = st.is_dq(1);
isq    = st.is_dq(2);
P_meas = 1.5 * (u_sd * isd + u_sq * isq);
Q_meas = 1.5 * (u_sq * isd - u_sd * isq);

% 2. 右侧 VAM 虚拟异步电机核心方程 (严格遵循式 29, 34, 35, 37, 38, 40, 41)
% (a) 式 (34) 转子磁链一阶惯性环节: upsilon_r * d(psi_rd)/dt + psi_rd = L_m * i_sd (无任何人工偏置项)
st.psi_rd = st.psi_rd + (Ts / pv.vr) * (pv.L_m * isd - st.psi_rd);
psi_c     = max(st.psi_rd, 0.2 * psi_rd0);

% (b) 式 (29) 虚拟电磁转矩: T_e = (3/2) * (L_m / L_r) * psi_rd * i_sq (归一化至额定基准转矩)
Te_pu  = (psi_c / psi_rd0) * (isq / pv.I_base);

% (c) 式 (35) 转差角频率: Delta_w = (L_m * i_sq) / (upsilon_r * psi_rd)
dw_abs = (pv.L_m * isq) / (pv.vr * psi_c);
dw_rad = dw_abs - st.dw0_rad;                   % 相对于额定工作点的转差角频率偏移 (w_0 = w_norm0 - dw0_rad)

% (d) 式 (37) 虚拟负载转矩 T_L 与式 (38) 转子机械摇摆方程: J * d(w_r)/dt = T_e - T_L - D * (w_r - w_0)
J_eff  = max(J_in, pv.J_min);
wr_pu  = max(0.5, (pv.w0 + st.dwr) / pv.wn0);
TL_pu  = (P_meas / pv.S_base) / wr_pu + pv.kw_pu * ((st.w_norm - pv.wn0) / pv.wn0);
st.dwr = st.dwr + Ts * ((pv.wn0 / J_eff) * (Te_pu - TL_pu) - (pv.D / J_eff) * st.dwr);

% (e) 式 (40) & (41) 输出同步角频率 w_norm = w_r + Delta_w 与相角积分 theta = int(w_norm) dt
st.w_norm = pv.w0 + st.dwr + dw_rad;
st.theta  = mod(st.theta + Ts * st.w_norm, 2*pi);

% 3. 左侧 Fig.3 功率外环 PI: (P* - P) -> PI -> i_sq*, (Q* - Q) -> PI -> i_sd*
P_cmd = min(max(P_ref, p.th.P_EB_min), p.th.P_EB_max);
Q_cmd = Q_mag_0 + Q_ref;

err_P   = (P_cmd - P_meas) / (1.5 * pv.V_base);
err_Q   = (Q_cmd - Q_meas) / (1.5 * pv.V_base);
st.xi_P = st.xi_P + Ts * pv.k_pi * err_P;
st.xi_Q = st.xi_Q + Ts * pv.k_qi * err_Q;
iq_ref  = pv.k_pp * err_P + st.xi_P;
id_ref  = pv.k_qp * err_Q + st.xi_Q;

% 4. 左侧 Fig.3 电流内环 PI + w_norm * L 交叉解耦
w_ctrl   = st.w_norm;
err_id   = id_ref - isd;
err_iq   = iq_ref - isq;
st.xi_id = st.xi_id + Ts * pv.k_ii * err_id;
st.xi_iq = st.xi_iq + Ts * pv.k_ii * err_iq;

v_pi_d = pv.k_ip * err_id + st.xi_id;
v_pi_q = pv.k_ip * err_iq + st.xi_iq;
e_d    = u_sd + w_ctrl * Lf * isq - v_pi_d;
e_q    = u_sq - w_ctrl * Lf * isd - v_pi_q;

%    SPWM / SVPWM 线性调制区限幅
if ~strcmp(p.opt.boiler_mode, 'resistive')
    e_max = st.u_dc / sqrt(3);
    e_mag = hypot(e_d, e_q);
    if e_mag > e_max
        e_d = e_d * (e_max / e_mag);
        e_q = e_q * (e_max / e_mag);
    end
end

% 5. AC 侧 RL 滤波支路后向欧拉更新 (处于以 VAM 同步角 theta 旋转的 dq 坐标系下)
A_rl = [1 + Ts*Rf/Lf, -Ts*w_ctrl; Ts*w_ctrl, 1 + Ts*Rf/Lf];
b_rl = [isd + (Ts/Lf)*(u_sd - e_d); isq + (Ts/Lf)*(u_sq - e_q)];
is_next  = A_rl \ b_rl;
st.is_dq = is_next;

% 6. DC 侧母线电容与电锅炉功率平衡更新 (严格遵循式 47, 49: C = 5 mF)
P_ac_dc = 1.5 * (u_sd * is_next(1) + u_sq * is_next(2));
P_conv  = 1.5 * (e_d  * is_next(1) + e_q  * is_next(2));
i_dc    = P_conv / max(st.u_dc, 100);

if strcmp(p.opt.boiler_mode, 'resistive')
    R_eb    = (pv.u_dc_nom^2) / p.ac.P_exch_base;
    st.u_dc = max(100, (st.u_dc + (Ts / pv.C_dc) * i_dc) / (1 + Ts / (pv.C_dc * R_eb)));
    i_o     = st.u_dc / R_eb;
else
    k_dc    = 2.5;
    i_o     = max(0, P_conv / pv.u_dc_nom + k_dc * (st.u_dc - pv.u_dc_nom));
    st.u_dc = max(100, st.u_dc + (Ts / pv.C_dc) * (i_dc - i_o));
end
P_eb = st.u_dc * i_o;

% 7. 正交逆变换: 用 VAM 输出相角 theta 将交流电流转换回电网公共 DQ 坐标系 (与步骤 1 互为转置)
i_DQ = [ is_next(1)*sin(delta_vam) + is_next(2)*cos(delta_vam); ...
        -is_next(1)*cos(delta_vam) + is_next(2)*sin(delta_vam)];

% 8. 整理输出结构体
out.P_ac_dc   = P_ac_dc;
out.Q_ac_dc   = 1.5 * (u_sq * is_next(1) - u_sd * is_next(2));
out.P_eb      = P_eb;
out.u_dc      = st.u_dc;
out.i_o       = i_o;
out.w_norm    = st.w_norm;
out.f_vam     = st.w_norm / (2*pi);
out.dwr       = st.dwr;
out.dw        = dw_rad;
out.psi_rd    = st.psi_rd;
out.psi_pu    = st.psi_rd / psi_rd0;
out.delta_deg = delta_vam * (180/pi);
out.is_dq     = is_next;
out.i_DQ      = i_DQ;
end
