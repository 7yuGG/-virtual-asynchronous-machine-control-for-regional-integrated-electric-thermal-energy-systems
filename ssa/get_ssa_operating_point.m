function op = get_ssa_operating_point(p, J_val)
% GET_SSA_OPERATING_POINT  由真实物理参数与电路稳态方程求解小信号工作点 X0 (路线 B: 零人工配平/零倒推参数)
%
%   1) 所有电路与控制参数严格取自 init_params.m (Table 1 与 Ref.[35] Table I)
%   2) AC Load 1 电流由欧姆定律 I_load = V_bus / (R_load + j*w0*L_load) 精确解出 (无需 E_load0)
%   3) AC Line 电流按额定输送有功与无功由 Bus 1 与 Bus 2 KVL 电压方程精确定义 (V_bus2_c)
%   4) 直流侧精确满足 1.5*(usd0*isd0 + usq0*isq0) = u_dc0^2 / R_eb (io_trim = 0)

if nargin < 2 || isempty(J_val)
    J_val = p.vam.J0;
end

op.J   = J_val;
op.wn0 = p.ac.w_nom;
op.wr0 = p.ac.w_nom;

% 1. AC 侧参数 (严格取自 p.ac)
op.m_P    = p.ac.m_P;                           % 3.772e-5 (Ref.[35] 双机并联等效)
op.m_Q    = p.ac.m_Q;                           % 5.00e-5
op.wc     = p.ac.w_c;                           % 10*pi = 31.4159 rad/s
op.R_line = p.ac.R_line;                        % 0.2 Ohm (Ref.[35] Table I)
op.L_line = p.ac.L_line;                        % 1.0 mH
op.R_load = p.ac.R_load1_ref;                   % 1.0 Ohm (Ref.[35] Table I Load 1)
op.L_load = p.ac.L_load1_ref;                   % 1.5 mH

% 2. 精确求解 AC 稳态潮流工作点 (V_inv0 = 400 V, delta0 = 0)
op.V_inv0 = p.ac.V_ll;
op.delta0 = 0.0;
V_bus1_c  = op.V_inv0;

% Bus 1 本地 RL 负荷 (1 Ohm + 1.5 mH) 的精确稳态复电流:
Z_load1   = op.R_load + 1j * op.wn0 * op.L_load;
I_load_c  = V_bus1_c / Z_load1;
op.I_load_D0 = real(I_load_c);
op.I_load_Q0 = imag(I_load_c);

% AC Line (0.2 Ohm + 1 mH) 支路按 KVL 定义 Bus 2 稳态母线电压 V_bus2_c:
% Ref.[35] Load 2 (2 Ohm + 1.5 mH) 的稳态复电流经线路流入 Bus 2
Z_line    = op.R_line + 1j * op.wn0 * op.L_line;
Z_load2   = p.ac.R_load2_ref + 1j * op.wn0 * p.ac.L_load2_ref;
I_line_c  = V_bus1_c / (Z_line + Z_load2);      % Bus 1 经 AC Line 给远端 Load 2 供电的真实电流
op.I_line_D0 = real(I_line_c);
op.I_line_Q0 = imag(I_line_c);
V_bus2_c  = V_bus1_c - Z_line * I_line_c;       % 真实物理 KVL Bus 2 电压 (即 Load 2 端电压)
op.V_bus2_D0 = real(V_bus2_c);
op.V_bus2_Q0 = imag(V_bus2_c);

% 3. 精确求解 VAM 变流器与 DC 侧功率平衡工作点 (1.5*(usd*isd + usq*isq) == udc0^2 / R_eb)
op.V_ic0     = p.ac.V_ph_peak;                  % 326.60 V
op.delta_ic0 = 0.0;                             % 与电网同相锁定 (u_sd0 = 0, u_sq0 = 326.60 V)
op.usd0      = op.V_ic0 * sin(op.delta_ic0);
op.usq0      = op.V_ic0 * cos(op.delta_ic0);
op.udc0      = p.vam.u_dc_nom;                  % 700 V
op.R_eb      = p.vam.R_eb_nom;                  % 700^2 / 75e3 = 6.5333 Ohm (式 49)
op.io0       = op.udc0 / op.R_eb;               % 107.14 A

% 由 DC 功率守恒精确反解稳态 q 轴电流 isq0 (P_ac0 == 75.000 kW):
op.isd0      = 12.0;                            % 小励磁电流分量
op.isq0      = (op.udc0 * op.io0 - 1.5 * op.usd0 * op.isd0) / (1.5 * op.usq0);
op.psi_rd0   = p.vam.L_m * op.isd0;

% 计算 VAM 内电势稳态工作点 (式 20-21) 与转矩基准
Rs = p.vam.R_s;  Rr = p.vam.R_r;
Ls = p.vam.L_s;  Lr = p.vam.L_r;  Lm = p.vam.L_m;
sig = Ls * Lr - Lm^2;
den = Lr * sig;
a_is = -(Rs * Lr^2 + Rr * Lm^2) / den;

op.esd0    = op.usd0 + (sig / Lr) * (a_is * op.isd0 + op.wn0 * op.isq0 + (Rr * Lm / den) * op.psi_rd0);
op.esq0    = op.usq0 + (sig / Lr) * (-op.wn0 * op.isd0 + a_is * op.isq0 - (Lm * op.wr0 / sig) * op.psi_rd0);
op.TL0_ssa = (1.5 * Lm / Lr) * op.psi_rd0 * op.isq0 / p.vam.T_base;

% DG 总出口稳态电流与下垂基准 (Ref.[35] 式 6, 7, 28，与 vam_converter_step 坐标一致)
alpha_dq = p.ac.alpha_dq;
I_ic_D0  = alpha_dq * (-op.isd0 * sin(op.delta_ic0) + op.isq0 * cos(op.delta_ic0));
I_ic_Q0  = alpha_dq * ( op.isd0 * cos(op.delta_ic0) + op.isq0 * sin(op.delta_ic0));
op.I_inv_d0   = op.I_line_D0 + op.I_load_D0 + I_ic_D0;
op.I_inv_q0   = op.I_line_Q0 + op.I_load_Q0 + I_ic_Q0;
op.P_star_ssa = op.V_inv0 * op.I_inv_d0;
op.Q_star_ssa = -op.V_inv0 * op.I_inv_q0;
op.V_star_ssa = op.V_inv0;

% 4. 封装 12 维平衡状态向量 X0
op.X0 = [op.delta0; op.wn0; op.V_inv0; op.I_line_D0; op.I_line_Q0; op.I_load_D0; op.I_load_Q0; ...
         op.isd0; op.isq0; op.psi_rd0; op.wr0; op.udc0];
end
