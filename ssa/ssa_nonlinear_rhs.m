function dX = ssa_nonlinear_rhs(X, p, op)
% SSA_NONLINEAR_RHS  12 阶全系统纯物理非线性微分方程 f(X) (路线 B: 零人工配平常数)
%
% 状态向量 X (12x1):
%   AC 侧 (1..7):  [delta; w_DG; V_inv; I_line_D; I_line_Q; I_load_D; I_load_Q]
%   IC 侧 (8..12): [i_sd; i_sq; psi_rd; w_r; u_dc]

delta    = X(1);
w_dg     = X(2);
V_inv    = X(3);
I_line_D = X(4);
I_line_Q = X(5);
I_load_D = X(6);
I_load_Q = X(7);

isd      = X(8);
isq      = X(9);
psi_rd   = X(10);
w_r      = X(11);
u_dc     = X(12);

% 1. 坐标变换 (Ref.[35] 式 25-28, 56-60)
V_bus_D = V_inv * cos(delta);
V_bus_Q = V_inv * sin(delta);

alpha_dq = p.ac.alpha_dq;
th_ic    = op.delta_ic0;
I_ic_D   = alpha_dq * (-isd * sin(th_ic) + isq * cos(th_ic));
I_ic_Q   = alpha_dq * ( isd * cos(th_ic) + isq * sin(th_ic));

I_inv_D  = I_line_D + I_load_D + I_ic_D;
I_inv_Q  = I_line_Q + I_load_Q + I_ic_Q;
I_inv_d  =  I_inv_D * cos(delta) + I_inv_Q * sin(delta);
I_inv_q  = -I_inv_D * sin(delta) + I_inv_Q * cos(delta);

% 2. AC 微网非线性状态方程 (Ref.[35] 式 5-24: delta = theta_DG - theta_r)
P_inst = V_inv * I_inv_d;
Q_inst = -V_inv * I_inv_q;

d_delta = w_dg - w_r;
d_w_dg  = -op.wc * (w_dg - op.wn0) - op.m_P * op.wc * (P_inst - op.P_star_ssa);
d_V_inv = -op.wc * (V_inv - op.V_star_ssa) - op.m_Q * op.wc * (Q_inst - op.Q_star_ssa);

% AC Line KVL 与 AC Load 1 KVL (处于以 VAM w_r 为基准的公共旋转 DQ 坐标系)
d_Iline_D = (-op.R_line * I_line_D + w_r * op.L_line * I_line_Q + V_bus_D - op.V_bus2_D0) / op.L_line;
d_Iline_Q = (-w_r * op.L_line * I_line_D - op.R_line * I_line_Q + V_bus_Q - op.V_bus2_Q0) / op.L_line;

d_Iload_D = (-op.R_load * I_load_D + w_r * op.L_load * I_load_Q + V_bus_D) / op.L_load;
d_Iload_Q = (-w_r * op.L_load * I_load_D - op.R_load * I_load_Q + V_bus_Q) / op.L_load;

% 3. VAM 变流器非线性状态方程 (主文献式 20-49, 严格无 K_sync)
V_ic_mag = (op.V_ic0 / op.V_inv0) * V_inv;
th_u     = (delta - op.delta0) - op.delta_ic0;
usd      = V_ic_mag * sin(th_u);
usq      = V_ic_mag * cos(th_u);

Rs  = p.vam.R_s;  Rr = p.vam.R_r;
Ls  = p.vam.L_s;  Lr = p.vam.L_r;  Lm = p.vam.L_m;
sig = Ls * Lr - Lm^2;
den = Lr * sig;
vr  = p.vam.vr;

a_is   = -(Rs * Lr^2 + Rr * Lm^2) / den;
d_isd  = a_is * isd + w_dg * isq + (Rr * Lm / den) * psi_rd + (Lr / sig) * (usd - op.esd0);
d_isq  = -w_dg * isd + a_is * isq - (Lm * w_r / sig) * psi_rd + (Lr / sig) * (usq - op.esq0);

d_psi  = (Lm / vr) * isd - (1 / vr) * psi_rd;

Te_nl  = (1.5 * Lm / Lr) * psi_rd * isq / p.vam.T_base;
d_wr   = (Te_nl - op.TL0_ssa - p.vam.D * (w_r - op.wr0) - p.vam.kw_pu * (w_dg - op.wn0)) / op.J;

% 式 (47) & (49) 直流电容非线性功率平衡 (零 io_trim 偏置常数)
P_ac_nl = 1.5 * (usd * isd + usq * isq);
i_o_nl  = u_dc / op.R_eb;
d_udc   = (P_ac_nl / u_dc - i_o_nl) / p.vam.C_dc;

dX = [d_delta; d_w_dg; d_V_inv; d_Iline_D; d_Iline_Q; d_Iload_D; d_Iload_Q; ...
      d_isd; d_isq; d_psi; d_wr; d_udc];
end
