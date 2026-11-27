function [st, out] = ac_microgrid_step(st, P_load_bus1, i_bus2_ext, R_bus2_dum, p_ac, Ts)
% AC_MICROGRID_STEP 交流微网单步离散更新 (严格遵循 Ref.[35] 式 5-21, 支持 single_dg 与原版 two_dg)
%
% 电路与控制方程 (Ref.[35] §III-A & Fig.11):
%   1) 功率测量一阶低通滤波 (式 5):
%        dP_f/dt = w_c * (P_inst - P_f),  dQ_f/dt = w_c * (Q_inst - Q_f)
%   2) DG P-f / Q-V 下垂控制律 (式 6, 7):
%        w_i = w_nom - m_P,i * (P_f,i - P_star,i)
%        V_i = V_nom - m_Q,i * (Q_f,i - Q_star,i)
%   3) 拓扑模式:
%        - M = 1 (single_dg): 等效单机 DG(Bus 1) + 本地负荷 + AC_Line + Bus 2
%        - M = 2 (two_dg, Ref.[35] 原拓扑): DG1 + Load1 (Bus 1) 经真实 RL 联络线 (0.2 Ohm + 1 mH)
%          后向欧拉状态方程联接至 DG2 + VAM (Bus 2)，公用参考系为 DG1 同步旋转系 (theta_1)

is_two_dg = isfield(p_ac, 'M') && (p_ac.M == 2);
R_l = p_ac.R_line;
L_l = p_ac.L_line;

if ~is_two_dg
    %% ===================== 单机等效模式 (M = 1, 兼容 P2/SSA) =====================
    if ~isfield(st, 'initialized') || ~st.initialized
        v1d_0 = p_ac.V_ll * sqrt(2/3);
        if isfinite(R_bus2_dum)
            R_tot = R_l + R_bus2_dum;
            X_l   = p_ac.w_nom * L_l;
            Z2    = R_tot^2 + X_l^2;
            st.i_line = (v1d_0 / Z2) * [R_tot; -X_l];
        else
            st.i_line = i_bus2_ext(:);
        end
        i_load1_0 = [v1d_0 / (p_ac.V_ll^2 / P_load_bus1); 0];
        i_dg_0    = i_load1_0 + st.i_line;
        st.theta  = 0;
        st.P_f    = 1.5 * v1d_0 * i_dg_0(1);
        st.Q_f    = -1.5 * v1d_0 * i_dg_0(2);
        st.initialized = true;
    end

    w    = p_ac.w_nom - p_ac.m_P * (st.P_f - p_ac.P_star);
    V_ll = p_ac.V_ll  - p_ac.m_Q * (st.Q_f - p_ac.Q_star);
    v1d  = V_ll * sqrt(2/3);
    v1q  = 0;

    R_load1 = p_ac.V_ll^2 / P_load_bus1;
    i_load1 = [v1d / R_load1; 0];

    if isfinite(R_bus2_dum)
        R_tot = R_l + R_bus2_dum;
        A_be  = [1 + Ts*R_tot/L_l, -Ts*w; Ts*w, 1 + Ts*R_tot/L_l];
        b_be  = st.i_line + (Ts/L_l) * [v1d; v1q];
        i_line_next = A_be \ b_be;
        v2_dq = R_bus2_dum * i_line_next;
    else
        i_line_next = i_bus2_ext(:);
        v2_dq = [v1d; v1q] - R_l * i_line_next + w * L_l * [i_line_next(2); -i_line_next(1)];
    end

    i_dg   = i_load1 + i_line_next;
    P_inst = 1.5 * (v1d * i_dg(1) + v1q * i_dg(2));
    Q_inst = 1.5 * (v1q * i_dg(1) - v1d * i_dg(2));

    st.P_f = st.P_f + Ts * p_ac.w_c * (P_inst - st.P_f);
    st.Q_f = st.Q_f + Ts * p_ac.w_c * (Q_inst - st.Q_f);
    st.i_line = i_line_next;
    st.theta  = mod(st.theta + Ts * w, 2*pi);

    out.f_Hz       = w / (2*pi);
    out.f_droop    = w / (2*pi);
    out.f_dg1      = w / (2*pi);
    out.f_dg2      = w / (2*pi);
    out.w          = w;
    out.w_bus2     = w;
    out.V_ll       = V_ll;
    out.v1_dq      = [v1d; v1q];
    out.v2_dq      = v2_dq;
    out.P_dg       = st.P_f;
    out.Q_dg       = st.Q_f;
    out.P_load_act = 1.5 * v1d * i_load1(1);
    out.P_loss     = 1.5 * R_l * (i_line_next(1)^2 + i_line_next(2)^2);
    out.P_bus2     = 1.5 * (v2_dq(1)*i_line_next(1) + v2_dq(2)*i_line_next(2));
    return;
end

%% ===================== Ref.[35] 原版双机并联拓扑 (M = 2) =====================
% 0. 精确求解初始稳态功角 delta_2_0 (使 DG1 输出目标有功 P_star(1), Bus 1->Bus 2 潮流精确配平)
if ~isfield(st, 'initialized') || ~st.initialized
    v_pk0   = p_ac.V_ll * sqrt(2/3);
    X_l     = p_ac.w_nom * L_l;
    Z_mat   = [R_l, -X_l; X_l, R_l];
    P_line_tgt = p_ac.P_star(1) - P_load_bus1;  % 稳态 Bus 1 -> Bus 2 目标送端有功 (~20 kW)
    d2 = -0.02;
    for iter = 1:15
        v1_0 = [v_pk0; 0];
        v2_0 = v_pk0 * [cos(d2); sin(d2)];
        il_0 = Z_mat \ (v1_0 - v2_0);
        f_val = 1.5 * v_pk0 * il_0(1) - P_line_tgt;
        % 数值导数 dP_line/dd2
        v2_p = v_pk0 * [cos(d2 + 1e-6); sin(d2 + 1e-6)];
        il_p = Z_mat \ (v1_0 - v2_p);
        df_val = (1.5 * v_pk0 * il_p(1) - 1.5 * v_pk0 * il_0(1)) / 1e-6;
        d2 = d2 - f_val / df_val;
    end
    v1_0 = [v_pk0; 0];
    v2_0 = v_pk0 * [cos(d2); sin(d2)];
    il_0 = Z_mat \ (v1_0 - v2_0);
    i_load1_0 = [v_pk0 / (p_ac.V_ll^2 / P_load_bus1); 0];
    if isfinite(R_bus2_dum)
        i_bus2_0 = v2_0 / R_bus2_dum;
    else
        i_bus2_0 = i_bus2_ext(:);
    end
    i_dg1_0 = i_load1_0 + il_0;
    i_dg2_0 = i_bus2_0 - il_0;

    st.theta   = 0;
    st.delta_2 = d2;
    st.i_line  = il_0;
    st.P_f     = [1.5 * (v1_0(1)*i_dg1_0(1) + v1_0(2)*i_dg1_0(2)); ...
                  1.5 * (v2_0(1)*i_dg2_0(1) + v2_0(2)*i_dg2_0(2))];
    st.Q_f     = [1.5 * (v1_0(2)*i_dg1_0(1) - v1_0(1)*i_dg1_0(2)); ...
                  1.5 * (v2_0(2)*i_dg2_0(1) - v2_0(1)*i_dg2_0(2))];
    st.initialized = true;
end

% 1. DG1 (Bus 1) 与 DG2 (Bus 2) 各自独立 P-f / Q-V 下垂控制律 (Ref.[35] 式 6, 7)
w_1 = p_ac.w_nom - p_ac.m_P(1) * (st.P_f(1) - p_ac.P_star(1));
w_2 = p_ac.w_nom - p_ac.m_P(2) * (st.P_f(2) - p_ac.P_star(2));
V_1 = p_ac.V_ll  - p_ac.m_Q(1) * (st.Q_f(1) - p_ac.Q_star(1));
V_2 = p_ac.V_ll  - p_ac.m_Q(2) * (st.Q_f(2) - p_ac.Q_star(2));

v1_dq = [V_1 * sqrt(2/3); 0];
v2_dq = (V_2 * sqrt(2/3)) * [cos(st.delta_2); sin(st.delta_2)];

% 2. Bus 1 本地交流负荷 (Ref.[35] 式 17 恒阻抗模型)
R_load1 = p_ac.V_ll^2 / P_load_bus1;
i_load1 = [v1_dq(1) / R_load1; 0];

% 3. 真实 AC_Line (0.2 Ohm + 1 mH) 微分方程后向欧拉更新 (处于 DG1 同步旋转系 w_1)
A_be = [1 + Ts*R_l/L_l, -Ts*w_1; Ts*w_1, 1 + Ts*R_l/L_l];
b_be = st.i_line + (Ts/L_l) * (v1_dq - v2_dq);
i_line_next = A_be \ b_be;

% 4. Bus 1 与 Bus 2 节点 KCL 与瞬时功率测量 (Ref.[35] 式 5, 9, 10)
if isfinite(R_bus2_dum)
    i_bus2 = v2_dq / R_bus2_dum;
else
    i_bus2 = i_bus2_ext(:);
end
i_dg1 = i_load1 + i_line_next;
i_dg2 = i_bus2  - i_line_next;

P_inst = [1.5 * (v1_dq(1)*i_dg1(1) + v1_dq(2)*i_dg1(2)); ...
          1.5 * (v2_dq(1)*i_dg2(1) + v2_dq(2)*i_dg2(2))];
Q_inst = [1.5 * (v1_dq(2)*i_dg1(1) - v1_dq(1)*i_dg1(2)); ...
          1.5 * (v2_dq(2)*i_dg2(1) - v2_dq(1)*i_dg2(2))];

st.P_f     = st.P_f + Ts * p_ac.w_c * (P_inst - st.P_f);
st.Q_f     = st.Q_f + Ts * p_ac.w_c * (Q_inst - st.Q_f);
st.i_line  = i_line_next;
st.delta_2 = wrapToPi(st.delta_2 + Ts * (w_2 - w_1));
st.theta   = mod(st.theta + Ts * w_1, 2*pi);

% 5. 整理输出结构体 (f_Hz 观测 VAM 所在公共交流母线 Bus 2 频率 w_2，同时独立输出 f_dg1)
out.f_Hz       = w_2 / (2*pi);
out.f_droop    = w_2 / (2*pi);
out.f_dg1      = w_1 / (2*pi);
out.f_dg2      = w_2 / (2*pi);
out.w          = w_1;                           % 公共 D-Q 旋转系角频率 (对齐 st.theta)
out.w_bus2     = w_2;
out.V_ll       = V_2;
out.v1_dq      = v1_dq;
out.v2_dq      = v2_dq;
out.P_dg       = sum(st.P_f);
out.Q_dg       = sum(st.Q_f);
out.P_load_act = 1.5 * v1_dq(1) * i_load1(1);
out.P_loss     = 1.5 * R_l * (i_line_next(1)^2 + i_line_next(2)^2);
out.P_bus2     = 1.5 * (v2_dq(1)*i_bus2(1) + v2_dq(2)*i_bus2(2));
end
