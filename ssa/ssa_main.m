%% SSA_MAIN  P7 阶段：路线 B 第一性原理小信号稳定性分析、真实数值雅可比验证与耦合根轨迹
%
% 严格使用 Table 1 与 Ref.[35] Table I 原表物理参数 (zero reverse-engineering):
%   - AC Line: 0.2 Ohm + 1.0 mH (-200 ± j314)
%   - AC Load 1: 1.0 Ohm + 1.5 mH (-666.7 ± j314)
%   - VAM: R_s=R_r=2 Ohm, L_ls=L_lr=L_ms=5 mH, vr=0.005 s, D=5, kw=1000 (kw_pu=3.1416)
%   - 下垂滤波: ω_c = 10*pi = 31.42 rad/s, m_P = 3.772e-5 (Ref.[35] 等效)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'ssa'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

p  = init_params();
op = get_ssa_operating_point(p, p.vam.J0);

fprintf('======================================================================\n');
fprintf('  P7 (路线 B 真实参数版): 小信号稳定性分析与非线性雅可比验证\n');
fprintf('======================================================================\n');

%% 1. 构造 12x12 解析状态矩阵 A，并对非线性模型 f(X) 做中心有限差分交叉验证
[A_AC, A_AC_IC, names_ac] = build_A_AC(p, op);
[A_IC, A_IC_AC]           = build_A_IC(p, op);
names_ic    = {'d_i_sd', 'd_i_sq', 'd_psi_rd', 'd_omega_r', 'd_u_dc'};
state_names = [names_ac, names_ic];

A = [A_AC,    A_AC_IC; ...
     A_IC_AC, A_IC];

X0     = op.X0;
f0_err = max(abs(ssa_nonlinear_rhs(X0, p, op)));
n_st   = size(A, 1);
A_num  = zeros(n_st);
eps_fd = 1e-6;
for k = 1:n_st
    dX = zeros(n_st, 1);
    dX(k) = eps_fd;
    f_plus  = ssa_nonlinear_rhs(X0 + dX, p, op);
    f_minus = ssa_nonlinear_rhs(X0 - dX, p, op);
    A_num(:, k) = (f_plus - f_minus) / (2 * eps_fd);
end
max_jac_err = max(abs(A(:) - A_num(:)));

[Phi, D_eig] = eig(A);
lambda_calc  = diag(D_eig);
Psi          = inv(Phi);
P_raw        = abs(Phi .* (Psi.'));
P_norm       = P_raw ./ sum(P_raw, 1);

%% 2. 将物理计算得到的全部 12 个特征值按实部排序输出，并对照原文 Table 2 如实列出差异
table2_paper = [ ...
    -2.50e4 + 1i*3.14e2; -2.50e4 - 1i*3.14e2; ...
    -7.10e2 + 1i*2.82e2; -7.10e2 - 1i*2.82e2; ...
    -3.02e2 + 1i*3.11e2; -3.02e2 - 1i*3.11e2; ...
    -3.64   + 1i*41.24;  -3.64   - 1i*41.24;  ...
    -95.11; -83.60; -68.75; -2.33];

[~, ord]       = sort(real(lambda_calc), 'ascend');
lambda_sorted  = lambda_calc(ord);
P_sorted       = P_norm(:, ord);

fprintf('\n[非线性模型交叉验证] 平衡点残差 ||f(X0)||_inf = %.2e, 解析 A vs 数值雅可比 A_num 最大误差 = %.2e\n', ...
    f0_err, max_jac_err);
fprintf('\n[P7 真实物理参数 eig(A) 全部 12 个特征值与参与因子]:\n');
fprintf('%-9s | %-22s | %-28s\n', '模态编号', '计算特征值 (a + bi)', '主导参与状态 (参与度)');
fprintf('%s\n', repmat('-', 1, 66));

for m = 1:n_st
    lam_c = lambda_sorted(m);
    [p_max, st_idx] = max(P_sorted(:, m));
    dom_str = sprintf('%s (%.1f%%)', state_names{st_idx}, p_max * 100);
    fprintf('lambda_%-2d | %9.2f %+8.2fi | %-28s\n', ...
        m, real(lam_c), imag(lam_c), dom_str);
end

all_lhp = all(real(lambda_sorted) < 1e-6);
fprintf('\n[稳定性判定] 最大实部 = %.4f s^-1 (含公共旋转参考系零功角或纯LHP极点) -> 小信号稳定判定 PASS=%d\n', ...
    max(real(lambda_sorted)), all_lhp);

%% 3. 参数根轨迹扫描 (J, D, m_P)
J_vec = linspace(0.1, 4.0, 60);
dom_J = zeros(numel(J_vec), 1);
for k = 1:numel(J_vec)
    op_k = get_ssa_operating_point(p, J_vec(k));
    [A_ac_k, A_acic_k] = build_A_AC(p, op_k);
    [A_ic_k, A_icac_k] = build_A_IC(p, op_k);
    ev = eig([A_ac_k, A_acic_k; A_icac_k, A_ic_k]);
    % 追踪以虚拟转子 d_omega_r 为主要参与状态的低频特征值
    [Ph, ~] = eig([A_ac_k, A_acic_k; A_icac_k, A_ic_k]);
    Ps = inv(Ph);
    Pf = abs(Ph .* (Ps.')); Pf = Pf ./ sum(Pf, 1);
    [~, id_wr] = max(Pf(11, :));
    dom_J(k) = ev(id_wr);
end

D_vec = linspace(1.0, 15.0, 50);
dom_D = zeros(numel(D_vec), 1);
for k = 1:numel(D_vec)
    p_k = p; p_k.vam.D = D_vec(k);
    op_k = get_ssa_operating_point(p_k, 1.0);
    [A_ac_k, A_acic_k] = build_A_AC(p_k, op_k);
    [A_ic_k, A_icac_k] = build_A_IC(p_k, op_k);
    [Ph, De] = eig([A_ac_k, A_acic_k; A_icac_k, A_ic_k]);
    ev = diag(De);
    Ps = inv(Ph); Pf = abs(Ph .* (Ps.')); Pf = Pf ./ sum(Pf, 1);
    [~, id_wr] = max(Pf(11, :));
    dom_D(k) = ev(id_wr);
end

mP_mult = linspace(1, 50, 60);
dom_mP  = zeros(numel(mP_mult), 1);
for k = 1:numel(mP_mult)
    op_k = get_ssa_operating_point(p, 1.0);
    op_k.m_P = p.ac.m_P * mP_mult(k);
    [A_ac_k, A_acic_k] = build_A_AC(p, op_k);
    [A_ic_k, A_icac_k] = build_A_IC(p, op_k);
    ev = eig([A_ac_k, A_acic_k; A_icac_k, A_ic_k]);
    [~, id_max] = max(real(ev));
    dom_mP(k) = ev(id_max);
end

save(fullfile(matDir, 'P7_ssa_results.mat'), ...
    'A', 'A_num', 'f0_err', 'max_jac_err', 'table2_paper', 'lambda_sorted', 'P_sorted', ...
    'state_names', 'J_vec', 'dom_J', 'D_vec', 'dom_D', 'mP_mult', 'dom_mP');

%% 4. 绘制 P7 小信号分析图 (4 子图)
fig = figure('Name', 'P7 Route-B Physical SSA', 'Position', [50 40 1320 840], 'Color', 'w');

% 子图 1: 全部计算特征值 vs Table 2 中低频段对比
ax1 = axes('Position', [0.06 0.56 0.41 0.38]); hold(ax1, 'on');
plot(ax1, real(table2_paper), imag(table2_paper), 'ro', 'MarkerSize', 9, 'LineWidth', 1.6, 'DisplayName', 'Paper Table 2');
plot(ax1, real(lambda_sorted), imag(lambda_sorted), 'bx', 'MarkerSize', 9, 'LineWidth', 1.6, 'DisplayName', 'Route-B Physical eig(A)');
xline(ax1, 0, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(ax1, 0, ':k', 'HandleVisibility', 'off');
grid(ax1, 'on'); box(ax1, 'on');
xlim(ax1, [-800 50]); ylim(ax1, [-400 400]);
xlabel(ax1, 'Real Axis (s^{-1})'); ylabel(ax1, 'Imaginary Axis (rad/s)');
title(ax1, '(a) Eigenvalue Spectrum: Paper Table 2 vs Route-B Physical eig(A)');
legend(ax1, 'Location', 'northwest');

% 子图 2: 归一化参与因子热力图
ax2 = axes('Position', [0.55 0.56 0.39 0.38]);
imagesc(ax2, P_sorted * 100);
colormap(ax2, parula);
cb = colorbar(ax2); cb.Label.String = 'Participation Factor (%)';
xticks(ax2, 1:n_st);
xticklabels(ax2, {'\lambda_1','\lambda_2','\lambda_3','\lambda_4','\lambda_5','\lambda_6', ...
                  '\lambda_7','\lambda_8','\lambda_9','\lambda_{10}','\lambda_{11}','\lambda_{12}'});
yticks(ax2, 1:n_st);
yticklabels(ax2, {'\Delta\delta','\Delta\omega_{DG}','\DeltaV_{inv}','\DeltaI_{line,D}','\DeltaI_{line,Q}', ...
                  '\DeltaI_{load,D}','\DeltaI_{load,Q}','\Deltai_{sd}','\Deltai_{sq}','\Delta\psi_{rd}','\Delta\omega_r','\Deltau_{dc}'});
xlabel(ax2, 'Computed Eigenvalue Modes (sorted)');
ylabel(ax2, 'System State Variables (\DeltaX)');
title(ax2, '(b) Normalized Participation Factor Matrix (%)');

% 子图 3: 虚拟转子主导极点随 J 和 D 变化轨迹
ax3 = axes('Position', [0.06 0.08 0.41 0.38]); hold(ax3, 'on');
plot(ax3, real(dom_J), imag(dom_J), '-o', 'Color', [0.85 0.35 0.10], 'LineWidth', 1.6, 'MarkerSize', 4, ...
    'DisplayName', 'Rotor Mode: J = 0.1 \rightarrow 4.0');
plot(ax3, real(dom_D), imag(dom_D), '-s', 'Color', [0.15 0.55 0.25], 'LineWidth', 1.5, 'MarkerSize', 4, ...
    'DisplayName', 'Rotor Mode: D = 1.0 \rightarrow 15.0');
xline(ax3, 0, '--k', 'HandleVisibility', 'off');
grid(ax3, 'on'); box(ax3, 'on');
xlabel(ax3, 'Real Axis (s^{-1})'); ylabel(ax3, 'Imaginary Axis (rad/s)');
title(ax3, '(c) Virtual Rotor Pole Movement with J and D (Physical Model)');
legend(ax3, 'Location', 'northwest');

% 子图 4: 最大实部特征值随下垂增益倍数 m_P 增大的轨迹
ax4 = axes('Position', [0.55 0.08 0.39 0.38]); hold(ax4, 'on');
plot(ax4, mP_mult, real(dom_mP), '-b.', 'LineWidth', 1.5, 'MarkerSize', 8);
yline(ax4, 0, '--r', 'Stability Boundary (Re = 0)', 'LabelHorizontalAlignment', 'left');
grid(ax4, 'on'); box(ax4, 'on');
xlabel(ax4, 'Droop Gain Multiplier (m_P / m_{P0})');
ylabel(ax4, 'Max Eigenvalue Real Part (s^{-1})');
title(ax4, '(d) Stability Margin as Droop Gain m_P Increases (1\times \rightarrow 50\times)');

exportgraphics(fig, fullfile(figDir, 'P7_ssa_eigenvalues.png'), 'Resolution', 300);
savefig(fig, fullfile(figDir, 'P7_ssa_eigenvalues.fig'));

fprintf('\n[完成] P7 路线 B 真实物理 SSA 图已保存: %s\n', fullfile(figDir, 'P7_ssa_eigenvalues.png'));
