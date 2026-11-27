%% RUN_P10_SENSITIVITY  P10 阶段：关键假设参数敏感性分析与稳健性验证 (纯 MATLAB)
% 对应工作大纲 §4 P10:
%   扫描核心工程假设参数 (m_P, tau_pos/tau_neg, u_dc_nom)，验证核心结论的稳健性:
%     1) 自适应惯量是否始终兼顾“低超调”与“快上升”
%     2) VESS 实时功率平衡是否始终有效恢复交流稳态频率

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
addpath(fullfile(projRoot, 'models'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

fprintf('======================================================================\n');
fprintf('  P10: 核心工程假设参数敏感性分析与稳健性验证\n');
fprintf('======================================================================\n');

%% 1. 敏感性扫描 A: 交流下垂系数 m_P 对有/无 VESS 频率支撑的稳健性 (围绕 Ref.[35] 双机原表 [6.3e-5, 9.4e-5])
mP_scales = [0.5, 1.0, 1.5];
mP_names  = {'0.5x Ref35', '1.0x Ref35 (orig)', '1.5x Ref35'};
res_mP    = zeros(numel(mP_scales), 4);         % [无VESS稳态f, 有VESS稳态f, 无VESS最低f, 有VESS最低f]

for k = 1:numel(mP_scales)
    pk = init_params('thermal_mode', 'fast_15s', 'ac_topology', 'two_dg');
    pk.ac.m_P = mP_scales(k) * pk.ac.m_P;
    r_no  = simulate_riet_15s(pk, struct('name', 'NoVESS',   'enable_vess', false, 'inertia_mode', 'nominal'));
    r_yes = simulate_riet_15s(pk, struct('name', 'Adaptive', 'enable_vess', true,  'inertia_mode', 'adaptive'));
    res_mP(k, :) = [r_no.metrics.f_ss_3_6s, r_yes.metrics.f_ss_3_6s, ...
                    r_no.metrics.f_nadir_3s, r_yes.metrics.f_nadir_3s];
end

fprintf('\n[扫描 A] 下垂系数 m_P 敏感性 (3-6 s 稳态频率 & 3 s 最低点):\n');
fprintf('%-18s | %10s | %10s | %10s | %10s\n', 'm_P 设定', '无VESS稳态', '有VESS稳态', '无VESS最低', '有VESS最低');
for k = 1:numel(mP_scales)
    fprintf('%-18s | %8.4fHz | %8.4fHz | %8.3fHz | %8.3fHz\n', ...
        mP_names{k}, res_mP(k,1), res_mP(k,2), res_mP(k,3), res_mP(k,4));
end

%% 2. 敏感性扫描 B: 对称自适应惯量补偿系数 tau_sym (基准 1.50) 缩放对动态性能的稳健性
tau_scales = [0.5, 1.0, 1.5];
res_tau    = zeros(numel(tau_scales), 4);       % [9s超调%, 上升时间ms, 3s峰值J, 6s谷值J]

for k = 1:numel(tau_scales)
    pk = init_params('thermal_mode', 'fast_15s', 'ac_topology', 'two_dg');
    pk.vam.tau_sym = 1.50 * tau_scales(k);
    rk = simulate_riet_15s(pk, struct('name', 'Adaptive', 'enable_vess', true, 'inertia_mode', 'adaptive'));
    res_tau(k, :) = [rk.metrics.overshoot_9s, rk.metrics.rise_time_ms, ...
                     rk.metrics.J_max_3s,     rk.metrics.J_min_6s];
end

fprintf('\n[扫描 B] 自适应惯量补偿系数缩放敏感性:\n');
fprintf('%-12s | %10s | %10s | %10s | %10s\n', '缩放倍数', '9s超调(%)', '上升时间(ms)', '3s峰值J', '6s谷值J');
for k = 1:numel(tau_scales)
    fprintf('%-12.1f | %9.2f%% | %11.1f | %10.3f | %10.3f\n', ...
        tau_scales(k), res_tau(k,1), res_tau(k,2), res_tau(k,3), res_tau(k,4));
end

%% 3. 敏感性扫描 C: 电锅炉固定电阻模式 (resistive, 主文献式 49) 下直流额定电压基准 u_dc_nom (600 / 700 / 800 V)
udc_vals = [600, 700, 800];
res_udc  = zeros(numel(udc_vals), 3);           % [直流电压波动极差 Δu_dc (V), 9s上升时间(ms), 3-6s稳态f]

for k = 1:numel(udc_vals)
    pk = init_params('thermal_mode', 'fast_15s', 'ac_topology', 'two_dg', 'boiler_mode', 'resistive');
    pk.vam.u_dc_nom = udc_vals(k);
    pk.vam.R_eb_nom = (udc_vals(k)^2) / pk.ac.P_exch_base;
    pk.vam.i_o_nom  = pk.ac.P_exch_base / udc_vals(k);
    rk = simulate_riet_15s(pk, struct('name', 'Adaptive', 'enable_vess', true, 'inertia_mode', 'adaptive'));
    udc_span = max(rk.u_dc) - min(rk.u_dc);
    res_udc(k, :) = [udc_span, rk.metrics.rise_time_ms, rk.metrics.f_ss_3_6s];
end

fprintf('\n[扫描 C] 固定电阻模式 (式 49) 下直流电压基准 u_dc_nom 敏感性:\n');
fprintf('%-10s | %14s | %10s | %12s\n', 'u_dc_nom', 'u_dc波动极差(V)', '上升时间(ms)', '3-6s稳态f');
for k = 1:numel(udc_vals)
    fprintf('%7d V  | %13.2fV | %11.1f | %10.4fHz\n', ...
        udc_vals(k), res_udc(k,1), res_udc(k,2), res_udc(k,3));
end

save(fullfile(matDir, 'P10_sensitivity_results.mat'), ...
    'mP_scales', 'mP_names', 'res_mP', 'tau_scales', 'res_tau', 'udc_vals', 'res_udc');

%% 4. 绘制 P10 敏感性分析汇总图 (3 子图，留足双纵轴标签间距)
fig = figure('Name', 'P10 Sensitivity Analysis', 'Position', [60 100 1360 440], 'Color', 'w');

% 子图 1: m_P 扫描下的稳态频率偏差与 3s 最低频率对比
ax1 = axes('Position', [0.06 0.16 0.22 0.72]); hold(ax1, 'on');
bar(ax1, [res_mP(:,3), res_mP(:,4)]);
yline(ax1, 50.0, ':k', '50 Hz', 'HandleVisibility', 'off');
grid(ax1, 'on'); box(ax1, 'on');
xticks(ax1, 1:3); xticklabels(ax1, {'0.5x', '1.0x (Ref35)', '1.5x'});
ylim(ax1, [49.4 50.1]);
xlabel(ax1, 'Droop Gain m_P'); ylabel(ax1, '3s Frequency Nadir (Hz)');
title(ax1, '(a) m_P Sensitivity: 3s Nadir');
legend(ax1, {'Without VESS', 'With VESS'}, 'Location', 'southwest');

% 子图 2: 对称自适应系数 tau_sym 缩放对 9s 上升时间与 3s 峰值 J 的影响
ax2 = axes('Position', [0.36 0.16 0.21 0.72]);
yyaxis(ax2, 'left');
plot(ax2, tau_scales, res_tau(:,2), '-o', 'LineWidth', 1.8, 'MarkerSize', 7);
ylabel(ax2, '10-90% Rise Time (ms)'); ylim(ax2, [100 200]);
yyaxis(ax2, 'right');
plot(ax2, tau_scales, res_tau(:,3), '-s', 'LineWidth', 1.8, 'MarkerSize', 7);
ylabel(ax2, '3s Peak J(t) (pu)'); ylim(ax2, [1.0 1.6]);
grid(ax2, 'on'); box(ax2, 'on');
xlabel(ax2, '\tau_{sym} Scale Factor (\tau_0 = 1.50)');
title(ax2, '(b) Adaptive Gain Sensitivity');

% 子图 3: 固定电阻模式下 u_dc_nom 对直流电压波动幅值 Δu_dc 与上升时间的影响
ax3 = axes('Position', [0.69 0.16 0.22 0.72]);
yyaxis(ax3, 'left');
bar(ax3, udc_vals, res_udc(:,1), 0.45);
ylabel(ax3, 'DC Voltage Swing \Deltau_{dc} (V)'); ylim(ax3, [0 650]);
yyaxis(ax3, 'right');
plot(ax3, udc_vals, res_udc(:,2), '-r^', 'LineWidth', 1.8, 'MarkerSize', 7);
ylabel(ax3, '10-90% Rise Time (ms)'); ylim(ax3, [100 200]);
grid(ax3, 'on'); box(ax3, 'on');
xlabel(ax3, 'Nominal DC Voltage u_{dc}^* (V)');
title(ax3, '(c) Resistive Boiler u_{dc}^* Sensitivity');

exportgraphics(fig, fullfile(figDir, 'P10_sensitivity_analysis.png'), 'Resolution', 300);
savefig(fig, fullfile(figDir, 'P10_sensitivity_analysis.fig'));
fprintf('\n[完成] P10 敏感性分析图已保存至: %s\n', fullfile(figDir, 'P10_sensitivity_analysis.png'));
