%% TEST_P1_THERMAL  P1 阶段：建筑热模型与 VESS 单元测试及标定验证 (纯 MATLAB)
% 对应工作大纲 §4 P1:
%   Test 1: 15 s 时间压缩等效模型 (对照 Fig.4(b), 检验 thermal_vess_step 离散步进与 ode45 一致性)
%   Test 2: 单栋建筑物理时标模型 (对照 Table 1 参数, 检验时间常数 tau = 0.76 h 及阶跃解析解)
%   Test 3: 24 h 冬季典型日聚合建筑热响应 (对照 Fig.6 / Fig.8 机理, 检验室温变化与 Q_VESS)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

fprintf('============================================================\n');
fprintf('  P1 建筑热模型与 VESS 单元测试 (纯 MATLAB)\n');
fprintf('============================================================\n');

%% ========================================================================
%  TEST 1: 15 s 时间压缩等效模型 (对照 Fig.4(b)) + ode45 交叉验证
% =========================================================================
p1 = init_params('thermal_mode', 'fast_15s');

% 与 Fig.4(a) 一致的电锅炉功率序列 (0-3s:75kW, 3-6s:25kW, 6-9s:75kW, 9-12s:117kW, 12-15s:75kW)
P_EB_fun = @(t) 75e3 - 50e3*(t >= 3 & t < 6) + 42e3*(t >= 9 & t < 12);

% 1A. 离散步进求解 (调用 lib/thermal_vess_step.m, 步长 1 ms，与后续 P5 多速率主循环一致)
Ts1   = p1.sim.Ts_th_15s;
t_15s = (0:Ts1:p1.sim.T_end_15s)';
N1    = numel(t_15s);
T_step1 = zeros(N1, 1);  dT_step1 = zeros(N1, 1);  Qv_step1 = zeros(N1, 1);
T_step1(1) = p1.th.T_init;

for k = 1:N1-1
    P_k = P_EB_fun(t_15s(k));
    [T_step1(k+1), dT_step1(k), Qv_step1(k)] = ...
        thermal_vess_step(T_step1(k), P_k, p1.th.T_out_nom, 0, p1.th, Ts1);
end
[~, dT_step1(N1), Qv_step1(N1)] = ...
    thermal_vess_step(T_step1(N1), P_EB_fun(t_15s(N1)), p1.th.T_out_nom, 0, p1.th, Ts1);

% 1B. MATLAB ode45 连续求解交叉验证
ode_fast = @(t, T) (p1.th.mu * P_EB_fun(t) - (T - p1.th.T_out_nom)/p1.th.R_eq) / p1.th.C_th;
[t_ode1, T_ode1] = ode45(ode_fast, [0, p1.sim.T_end_15s], p1.th.T_init, ...
    odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'MaxStep', 1e-2));

% 校验 Test 1 关键指标
T_at_6s  = interp1(t_15s, T_step1, 5.99);
T_at_12s = interp1(t_15s, T_step1, 11.99);
max_diff_ode = max(abs(T_step1 - interp1(t_ode1, T_ode1, t_15s)));

idx_3_6  = (t_15s >= 3) & (t_15s <= 6);
t_seg    = t_15s(idx_3_6) - 3;
err_seg  = abs(T_step1(idx_3_6) - T_at_6s) / abs(p1.th.T_norm - T_at_6s);
t_settle = t_seg(min(find(err_seg > 0.02, 1, 'last') + 1, numel(t_seg)));

fprintf('[Test 1 - 15s 快速模型]\n');
fprintf('  3-6 s 谷值温度: %.4f degC (目标 ~19.67 degC)\n', T_at_6s);
fprintf('  9-12 s 峰值温度: %.4f degC (目标 ~20.28~20.30 degC)\n', T_at_12s);
fprintf('  3 s 阶跃 2%% 调节时间: %.3f s (目标 ~1.0 s)\n', t_settle);
fprintf('  thermal_vess_step vs ode45 最大温差: %.3e degC\n', max_diff_ode);

%% ========================================================================
%  TEST 2: 单栋建筑物理时标模型 (检验 R_eq 单位换算与 tau = 0.76 h)
% =========================================================================
p2 = init_params('thermal_mode', 'physical_24h');
R_single   = p2.th.R_eq_SI_1;
C_single   = p2.th.C_th_SI_1;
tau_single = C_single * R_single;   % 理论值 2736.2 s (0.760 h)

% 单栋稳态 (T_out=-10, T_in=20) 下，t=0 施加 ΔP = -10 kW (ΔQ = -9.5 kW) 阶跃
T_out_c  = -10;
Q_step2  = (20 - T_out_c)/R_single - p2.th.mu * 10e3;
T_ss2    = T_out_c + Q_step2 * R_single;
t_s2_h   = linspace(0, 4, 400)';
t_s2_s   = t_s2_h * 3600;

[~, T_num2] = ode45(@(t, T) (Q_step2 - (T - T_out_c)/R_single)/C_single, t_s2_s, 20.0);
T_ana2    = T_ss2 + (20.0 - T_ss2) * exp(-t_s2_s / tau_single);
frac_1tau = (20.0 - interp1(t_s2_s, T_num2, tau_single)) / (20.0 - T_ss2);

fprintf('\n[Test 2 - 单栋物理参数校核 (Table 1)]\n');
fprintf('  单栋物理热阻 R_SI = %.4e degC/W, 热容 C_1 = %.3e J/degC\n', R_single, C_single);
fprintf('  理论时间常数 tau  = %.1f s (%.3f h)\n', tau_single, tau_single/3600);
fprintf('  t = 1*tau 完成稳态变化比例: %.4f (理论 1-e^-1 = 0.6321)\n', frac_1tau);
fprintf('  数值 ode45 vs 解析解最大偏差: %.3e degC\n', max(abs(T_num2 - T_ana2)));

%% ========================================================================
%  TEST 3: 24 h 聚合建筑热响应预演 (对照 Fig.6 / Fig.8 机理)
% =========================================================================
Ts_24h   = p2.sim.Ts_th_24h;                       % 60 s 步长
t_24h_s  = (0:Ts_24h:p2.sim.T_end_24h)';
t_24h_hr = t_24h_s / 3600;
N24      = numel(t_24h_s);

% 合成冬季典型日室外温度 (模仿 Fig.6: 02:00 约 -24 degC, 14:00 约 -11 degC)
T_out_24h = -17.5 + 6.5 * cos(2*pi*(t_24h_hr - 14)/24) + 0.6 * sin(2*pi*t_24h_hr/6);

% 合成 15 min 分辨率交换功率: 围绕维持 20 degC 的基准热负荷叠加电网波动
rng(42);
t_15m_hr = (0:0.25:24)';
T_out_15m = interp1(t_24h_hr, T_out_24h, t_15m_hr);
P_base_kW = ((p2.th.T_norm - T_out_15m) / p2.th.R_eq / p2.th.mu) / 1e3;
P_15m_kW  = min(max(P_base_kW + 8*sin(2*pi*t_15m_hr/4) + 6*randn(size(t_15m_hr)), 55), 90);

% 用 thermal_vess_step.m 离散推进 24 h (N_bld = 2.9 聚合模型)
T_in_24h   = zeros(N24, 1);
Q_vess_24h = zeros(N24, 1);
T_in_24h(1) = p2.th.T_init;

for k = 1:N24-1
    idx_slot = min(floor(t_24h_s(k)/900) + 1, numel(P_15m_kW));
    P_eb_k   = 1e3 * P_15m_kW(idx_slot);
    [T_in_24h(k+1), ~, Q_vess_24h(k)] = ...
        thermal_vess_step(T_in_24h(k), P_eb_k, T_out_24h(k), 0, p2.th, Ts_24h);
end
Q_vess_24h(N24) = Q_vess_24h(N24-1);

idx_15m      = 1:15:N24-1;
t_bar_hr     = t_24h_hr(idx_15m) + 0.125;
Qvess_bar_kW = Q_vess_24h(idx_15m) / 1e3;

fprintf('\n[Test 3 - 24h 聚合模型预演 (N_bld=%.1f)]\n', p2.th.N_bld);
fprintf('  24 h 室内温度范围: [%.2f, %.2f] degC (允许区间 [16, 24] degC)\n', ...
    min(T_in_24h), max(T_in_24h));
fprintf('  VESS 充/放热功率范围: [%.2f, %.2f] kW\n', min(Qvess_bar_kW), max(Qvess_bar_kW));

%% ========================================================================
%  保存结果与绘图
% =========================================================================
save(fullfile(matDir, 'P1_thermal_results.mat'), ...
    'p1', 'p2', 't_15s', 'T_step1', 'dT_step1', 'Qv_step1', ...
    't_ode1', 'T_ode1', 't_s2_h', 'T_num2', 'T_ana2', ...
    't_24h_hr', 'T_out_24h', 'T_in_24h', 't_bar_hr', 'Qvess_bar_kW');

fig = figure('Name', 'P1 Thermal & VESS Validation (Pure MATLAB)', 'Position', [80 80 1200 760], 'Color', 'w');

subplot(2,2,1);
plot(t_15s, T_step1, 'LineWidth', 1.8, 'Color', [0.85 0.33 0.10], 'DisplayName', 'thermal\_vess\_step (1 ms)');
hold on;
plot(t_ode1, T_ode1, '--', 'LineWidth', 1.3, 'Color', [0.00 0.45 0.74], 'DisplayName', 'MATLAB ode45');
yline(p1.th.T_norm, ':k', 'DisplayName', 'T_{norm}=20^\circC');
grid on; xlabel('Time (s)'); ylabel('Indoor Temperature (^\circC)');
title('Test 1: 15 s 时间压缩等效模型 (对照 Fig.4(b))');
legend('Location', 'best'); ylim([19.6 20.4]);

subplot(2,2,2);
plot(t_15s, dT_step1, 'LineWidth', 1.5, 'Color', [0.47 0.67 0.19]);
grid on; xlabel('Time (s)'); ylabel('dT_{in}/dt (^\circC/s)');
title('Test 1: 室内温变率 dT_{in}/dt (将驱动 P4 自适应惯量)');

subplot(2,2,3);
plot(t_s2_h, T_num2, 'LineWidth', 1.8, 'Color', [0.00 0.45 0.74], 'DisplayName', 'ode45 数值解');
hold on;
plot(t_s2_h, T_ana2, '--', 'LineWidth', 1.4, 'Color', [0.85 0.33 0.10], 'DisplayName', '解析解 (\tau=0.76 h)');
xline(tau_single/3600, ':k', sprintf('\\tau = %.2f h', tau_single/3600), ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
grid on; xlabel('Time (h)'); ylabel('Indoor Temperature (^\circC)');
title('Test 2: 单栋物理参数时间常数校验 (Table 1)');
legend('Location', 'best');

subplot(2,2,4);
yyaxis left;
bar(t_bar_hr, Qvess_bar_kW, 0.85, 'FaceColor', [0.65 0.82 0.55], 'EdgeColor', 'none', 'DisplayName', 'Q_{VESS} (正=充热)');
ylabel('VESS Power (kW)'); ylim([-25 35]);
yyaxis right;
plot(t_24h_hr, T_in_24h, 'LineWidth', 1.6, 'Color', [0.85 0.20 0.10], 'DisplayName', 'T_{in}');
hold on;
yline(p2.th.T_min, '--r', 'HandleVisibility', 'off');
yline(p2.th.T_max, '--r', 'DisplayName', '16~24^\circC 约束');
ylabel('Indoor Temperature (^\circC)'); ylim([14 26]);
grid on; xlabel('Time (h)'); xlim([0 24]);
title('Test 3: 24 h 聚合热响应与 VESS 充放热 (对照 Fig.8)');
legend('Location', 'best');

sgtitle('P1 建筑热负荷与 VESS 虚拟储能单元测试结果 (纯 MATLAB)', 'FontWeight', 'bold', 'FontSize', 13);

outPng = fullfile(figDir, 'P1_thermal_validation.png');
exportgraphics(fig, outPng, 'Resolution', 300);
savefig(fig, fullfile(figDir, 'P1_thermal_validation.fig'));
fprintf('\n[完成] 验证图已保存至: %s\n', outPng);
