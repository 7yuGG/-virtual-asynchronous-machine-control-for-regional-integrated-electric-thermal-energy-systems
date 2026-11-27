function [A_IC, A_IC_AC] = build_A_IC(p, op)
% BUILD_A_IC  构造 VAM 变流器 5 阶小信号状态矩阵 A_IC 与耦合矩阵 A_IC_AC (路线 B: 严格按主文献式 43-51)
%
% 严格遵循主文献 §4.1 式 (43)-(51) 与 Table 1 原始物理参数:
%   - 状态向量 ΔX_IC = [Δi_sd, Δi_sq, Δψ_rd, Δω_r, Δu_dc]^T  (5x1)
%   - 无人工 K_sync=1714，row 4 仅保留主文献式 (51) 给出的 A_{wr, w_norm} * D_w 项

Rs  = p.vam.R_s;                    % 2.0 Ohm (Table 1)
Rr  = p.vam.R_r;                    % 2.0 Ohm (Table 1)
Ls  = p.vam.L_s;                    % 10 mH
Lr  = p.vam.L_r;                    % 10 mH
Lm  = p.vam.L_m;                    % 5 mH
sig = Ls * Lr - Lm^2;               % 7.5e-5 H^2
den = Lr * sig;
vr  = p.vam.vr;                     % 0.005 s (Table 1)

% 1. 定子电流子块 (式 43)
a_is     = -(Rs * Lr^2 + Rr * Lm^2) / den;
A_is     = [a_is,   op.wn0; ...
           -op.wn0, a_is];
A_is_psi = [ Rr * Lm / den; ...
            -Lm * op.wr0 / sig];
A_is_wr  = [ 0; ...
            -Lm * op.psi_rd0 / sig];
A_is_us  = diag([Lr / sig, Lr / sig]);
A_is_w   = [ op.isq0; ...
            -op.isd0];

% 2. 转子磁链子块 (式 44)
A_psi_is = [Lm / vr, 0];
A_psi    = -1 / vr;

% 3. 虚拟转子角频率子块 (式 45, 严格使用 Table 1 D=5 与 kw=1000 对应的标幺增益 kw_pu=3.1416)
k_pu     = 1 / p.vam.T_base;
A_wr_is  = [0, (3 * Lm * op.psi_rd0) / (2 * op.J * Lr) * k_pu];
A_wr_psi = (3 * Lm * op.isq0) / (2 * op.J * Lr) * k_pu;
A_wr     = -p.vam.D / op.J;
A_wr_w   = -p.vam.kw_pu / op.J;                 % 严格由 Table 1 kw=1000 换算，无倒推 2.28

% 4. 直流母线电容电压子块 (式 47-50，补齐 q 轴 3/2 系数)
C_dc      = p.vam.C_dc;
A_udc_is  = [1.5 * op.usd0 / (C_dc * op.udc0), ...
             1.5 * op.usq0 / (C_dc * op.udc0)];
A_udc_us  = [1.5 * op.isd0 / (C_dc * op.udc0), ...
             1.5 * op.isq0 / (C_dc * op.udc0)];
A_udc     = -op.io0 / (C_dc * op.udc0);
A_udc_io  = -1 / C_dc;
B_eb      = 1 / op.R_eb;
A_udc_tot = A_udc + A_udc_io * B_eb;

% 5. 组装 5x5 A_IC 与 5x7 A_IC_AC (严格按主文献式 51，不含任何附加 K_sync 项)
A_IC = [A_is,     A_is_psi,  A_is_wr,  zeros(2, 1); ...
        A_psi_is, A_psi,     0,        0; ...
        A_wr_is,  A_wr_psi,  A_wr,     0; ...
        A_udc_is, 0,         0,        A_udc_tot];

k_v    = op.V_ic0 / op.V_inv0;
th_u0  = op.delta0 - op.delta_ic0;
C_TV   = k_v * [sin(th_u0); cos(th_u0)];
C_us_d = [ op.V_ic0 * cos(th_u0); ...
          -op.V_ic0 * sin(th_u0)];

A_IC_AC = zeros(5, 7);
A_IC_AC(1:2, 1) = A_is_us * C_us_d;
A_IC_AC(1:2, 2) = A_is_w;
A_IC_AC(1:2, 3) = A_is_us * C_TV;
A_IC_AC(4, 2)   = A_wr_w;                       % 仅保留式 (51) 给出的 A_{wr,w}*D_w，无人为 K_sync
A_IC_AC(5, 1)   = A_udc_us * C_us_d;
A_IC_AC(5, 3)   = A_udc_us * C_TV;
end
