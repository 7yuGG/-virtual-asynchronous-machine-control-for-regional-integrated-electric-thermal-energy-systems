function [A_AC, A_AC_IC, state_names_ac] = build_A_AC(p, op)
% BUILD_A_AC  构造交流微网 7 阶小信号状态矩阵 A_AC 与耦合矩阵 A_AC_IC (路线 B: 严格 Ref.[35] 式 11-29)
%
% 严格使用 Ref.[35] Table I 原表参数与完整数学公式:
%   - AC Line:  R_line = 0.2 Ohm, L_line = 1.0 mH (不再使用人工 R_fast=25 Ohm)
%   - AC Load 1: R_load1 = 1.0 Ohm, L_load1 = 1.5 mH
%   - 旋转坐标系角频率统一 ω_0 = 314.1593 rad/s，功率滤波统一 ω_c = 10*pi rad/s
%   - A_AC(1,1) = 0 (式 24 积分器，无人工阻尼项 -2.28)

state_names_ac = {'d_delta', 'd_omega_DG', 'd_V_inv', ...
                  'd_I_line_D', 'd_I_line_Q', 'd_I_load_D', 'd_I_load_Q'};

w0 = op.wn0;
wc = op.wc;

% 1. 下垂滤波子块 (Ref.[35] 式 11-12)
A_w  = -wc;
A_wV = -op.m_P * wc * op.I_inv_d0;
B_wI = [-op.m_P * wc * op.V_inv0, 0];

A_V  = op.m_Q * wc * op.I_inv_q0 - wc;
B_VI = [0, op.m_Q * wc * op.V_inv0];

% 2. AC Line RL 支路 (严格采用 Ref.[35] Table I: 0.2 Ohm + 1.0 mH)
a_line    = -op.R_line / op.L_line;             % -0.2 / 1e-3 = -200 s^-1
A_Iline   = [a_line,  w0; ...
            -w0,      a_line];
B_Iline_V = diag([1 / op.L_line, 1 / op.L_line]);
B_Iline_w = [op.I_line_Q0; -op.I_line_D0];

% 3. AC Load 1 RL 支路 (严格采用 Ref.[35] Table I: 1.0 Ohm + 1.5 mH)
a_load    = -op.R_load / op.L_load;             % -1.0 / 1.5e-3 = -666.67 s^-1
A_Iload   = [a_load,  w0; ...
            -w0,      a_load];
B_Iload_V = diag([1 / op.L_load, 1 / op.L_load]);
B_Iload_w = [op.I_load_Q0; -op.I_load_D0];

% 4. 坐标变换矩阵 (Ref.[35] 式 25-26)
C_TV     = [cos(op.delta0); sin(op.delta0)];
C_Vbus_d = [-op.V_inv0 * sin(op.delta0); op.V_inv0 * cos(op.delta0)];
C_TI_inv = [cos(op.delta0),  sin(op.delta0); ...
           -sin(op.delta0),  cos(op.delta0)];
C_Iinv_d = [-op.I_inv_d0 * sin(op.delta0) - op.I_inv_q0 * cos(op.delta0); ...
             op.I_inv_d0 * cos(op.delta0) - op.I_inv_q0 * sin(op.delta0)];

% 5. 组装 7x7 A_AC 矩阵
A_AC = zeros(7, 7);

% 第 1 行: Δdot_δ = Δω_DG - Δω_r (Ref.[35] 式 24，纯粹物理积分关系，无人工阻尼)
A_AC(1, 1) = 0.0;
A_AC(1, 2) = 1.0;

% 第 2 行: Δdot_ω_DG
A_AC(2, 1)   = -B_wI * C_TI_inv * C_Iinv_d;
A_AC(2, 2)   = A_w;
A_AC(2, 3)   = A_wV;
A_AC(2, 4:5) = B_wI * C_TI_inv;
A_AC(2, 6:7) = B_wI * C_TI_inv;

% 第 3 行: Δdot_V_inv
A_AC(3, 1)   = -B_VI * C_TI_inv * C_Iinv_d;
A_AC(3, 3)   = A_V;
A_AC(3, 4:5) = B_VI * C_TI_inv;
A_AC(3, 6:7) = B_VI * C_TI_inv;

% 第 4~5 行: AC Line Δdot_I_line (公共参考系角频率为 w_r，耦合项在 A_AC_IC)
A_AC(4:5, 1)   = B_Iline_V * C_Vbus_d;
A_AC(4:5, 3)   = B_Iline_V * C_TV;
A_AC(4:5, 4:5) = A_Iline;

% 第 6~7 行: AC Load Δdot_I_load (公共参考系角频率为 w_r，耦合项在 A_AC_IC)
A_AC(6:7, 1)   = B_Iload_V * C_Vbus_d;
A_AC(6:7, 3)   = B_Iload_V * C_TV;
A_AC(6:7, 6:7) = A_Iload;

% 6. 构造 A_AC_IC (7x5，与 vam_converter_step 坐标 [isd; isq] <-> [I_D; I_Q] 一致)
alpha_dq = p.ac.alpha_dq;
C_TI_ic  = [-sin(op.delta_ic0), cos(op.delta_ic0); ...
             cos(op.delta_ic0), sin(op.delta_ic0)];

B_AC = zeros(7, 2);
B_AC(2, :) = B_wI * C_TI_inv;
B_AC(3, :) = B_VI * C_TI_inv;

A_AC_IC = zeros(7, 5);
A_AC_IC(:, 1:2) = alpha_dq * B_AC * C_TI_ic;
A_AC_IC(1, 4)   = -1.0;
A_AC_IC(4:5, 4) = B_Iline_w;
A_AC_IC(6:7, 4) = B_Iload_w;
end
