%% TEST_P2_AC_MICROGRID  P2 阶段：交流微网建模与“无 VESS”对照组单元测试 (纯 MATLAB)
% 对应工作大纲 §4 P2:
%   1) 调用 lib/ac_microgrid_step.m 仿真 400 V / 50 Hz 交流微网 (下垂 DG + Bus1 负荷 + AC_Line + Bus2 虚设 75 kW 负荷)
%   2) 校验 0~15 s 负荷阶跃 (90 -> 140 -> 90 -> 40 -> 90 kW) 下的频率与功率响应，对照 Fig.5 灰线
%   3) 对比 Ref.[35] 并联等效下垂 (m_P=3.772e-5) 与 Fig.5 稳态标定下垂 (m_P=1.60e-5)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

p  = init_params('ac_topology', 'single_dg');
Ts = 5e-5;                                        % 电气小步长 [s] (20 kHz)
t  = (0:Ts:p.sim.T_end_15s)';
N  = numel(t);

% 15 s 交流侧负荷阶跃序列 (主文献 §5)
P_load_seq = 90e3 + 50e3*(t >= 3 & t < 6) - 50e3*(t >= 9 & t < 12);

% Bus 2 虚设 75 kW 阻性负荷 (无 VESS 对照组)，并按稳态工作点计算初始基准出力 P_star_0 使 f(0)=50 Hz
R_dum    = p.ac.V_ll^2 / p.ac.P_exch_base;        % 400^2 / 75e3 = 2.1333 Ohm
R_tot    = p.ac.R_line + R_dum;
X_l      = p.ac.w_nom * p.ac.L_line;
Z2       = R_tot^2 + X_l^2;
P_bus2_0 = p.ac.V_ll^2 * R_tot / Z2;              % 经 AC_Line 压降后的 Bus 2 + 线损有功
Q_line_0 = p.ac.V_ll^2 * X_l   / Z2;              % AC_Line 稳态吸收感性无功
P_star_0 = 90e3 + P_bus2_0;

% 计算初始线路 dq 电流 (幅值不变峰值)，确保 t=0 无启动冲击
v1d_0    = p.ac.V_ll * sqrt(2/3);
i_line_0 = (v1d_0 / Z2) * [R_tot; -X_l];

%% 运行两组下垂系数对照 (Ref.[35] 双机等效下垂 vs 0.5x 参考下垂)
cases = struct( ...
    'name', {'Ref.[35] 等效下垂 (m_P=3.77e-5)', '0.5x 参考下垂对照 (m_P=1.89e-5)'}, ...
    'm_P',  {p.ac.m_P,                         0.5 * p.ac.m_P});

% 降采样步幅 (每 1 ms 记录一点用于绘图与存盘，保持仿真精度同时加快后处理)
decim = round(1e-3 / Ts);
idx_log = 1:decim:N;
t_log = t(idx_log);

res = struct([]);
for c = 1:numel(cases)
    p_ac        = p.ac;
    p_ac.m_P    = cases(c).m_P;
    p_ac.P_star = P_star_0;

    % 初始化微网状态
    st.theta  = 0;
    st.P_f    = P_star_0;
    st.Q_f    = Q_line_0;
    st.i_line = i_line_0;

    f_log = zeros(numel(idx_log), 1);
    P_log = zeros(numel(idx_log), 1);
    Q_log = zeros(numel(idx_log), 1);
    j = 1;

    for k = 1:N
        [st, out] = ac_microgrid_step(st, P_load_seq(k), [0; 0], R_dum, p_ac, Ts);
        if mod(k - 1, decim) == 0
            f_log(j) = out.f_Hz;
            P_log(j) = out.P_dg / 1e3;            % kW
            Q_log(j) = out.Q_dg / 1e3;            % kVar
            j = j + 1;
        end
    end

    res(c).name = cases(c).name;
    res(c).t    = t_log;
    res(c).f    = f_log;
    res(c).P    = P_log;
    res(c).Q    = Q_log;

    % 打印关键稳态校核点
    f_0    = interp1(t_log, f_log, 2.9);
    f_3_6  = interp1(t_log, f_log, 5.9);
    f_9_12 = interp1(t_log, f_log, 11.9);
    P_3_6  = interp1(t_log, P_log, 5.9);
    Q_0    = interp1(t_log, Q_log, 2.9);
    fprintf('\n[%s]\n', res(c).name);
    fprintf('  0-3 s 基准频率: %.4f Hz (Q_DG = %.2f kVar)\n', f_0, Q_0);
    fprintf('  3-6 s (+50kW): %.4f Hz (DG 出力 %.2f kW) | 9-12 s (-50kW): %.4f Hz\n', ...
        f_3_6, P_3_6, f_9_12);
    fprintf('  理论 50 kW 稳态频偏: %.4f Hz\n', -cases(c).m_P * 50e3 / (2*pi));
end

%% 保存结果并绘图
save(fullfile(matDir, 'P2_ac_microgrid_results.mat'), 'p', 'cases', 'res');

fig = figure('Name', 'P2 AC Microgrid Without VESS (Pure MATLAB)', 'Position', [100 100 1050 620], 'Color', 'w');

subplot(2,1,1);
plot(res(1).t, res(1).f, 'LineWidth', 1.6, 'Color', [0.00 0.45 0.74], 'DisplayName', res(1).name);
hold on;
plot(res(2).t, res(2).f, 'LineWidth', 1.6, 'Color', [0.45 0.45 0.45], 'DisplayName', res(2).name);
yline(50, ':k', 'HandleVisibility', 'off');
grid on; xlabel('Time (s)'); ylabel('Frequency (Hz)'); ylim([49.5 50.5]);
title('P2 无 VESS 时交流微网频率响应 (纯 MATLAB，对照主文献 Fig.5 灰线)');
legend('Location', 'best');

subplot(2,1,2);
plot(res(2).t, res(2).P, 'LineWidth', 1.6, 'Color', [0.85 0.33 0.10], 'DisplayName', 'DG 有功出力 P_{DG} (kW)');
hold on;
plot(res(2).t, res(2).Q, '--', 'LineWidth', 1.3, 'Color', [0.47 0.67 0.19], 'DisplayName', 'DG 无功出力 Q_{DG} (kVar)');
grid on; xlabel('Time (s)'); ylabel('Power (kW / kVar)');
title('DG 实测输出有功与无功功率 (含 Bus 2 虚设 75 kW 负载)');
legend('Location', 'best');

outPng = fullfile(figDir, 'P2_ac_microgrid_validation.png');
exportgraphics(fig, outPng, 'Resolution', 300);
savefig(fig, fullfile(figDir, 'P2_ac_microgrid_validation.fig'));
fprintf('\n[完成] P2 纯 MATLAB 验证图已保存至: %s\n', outPng);
