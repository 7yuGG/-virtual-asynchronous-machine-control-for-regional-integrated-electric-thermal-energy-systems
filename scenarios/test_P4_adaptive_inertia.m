%% TEST_P4_ADAPTIVE_INERTIA  P4 阶段：自适应虚拟惯量控制与电-热闭环预演单元测试 (纯 MATLAB)
% 对应工作大纲 §4 P4:
%   Test 1: 验证 adaptive_J.m 在 15 s 温度波动下的 J(t) 变化曲线 (对照主文献 Fig.4(c) 与结论数值 J: 1 -> 1.27)
%   Test 2: VAM 变流器 + 电锅炉 + 建筑热负荷 + 自适应惯量 15 s 闭环联调，
%           完整对比 Large inertia (J=4) / Small inertia (J=0.1) / Adaptive inertia 的
%           交换功率 Fig.4(a)、室温响应 Fig.4(b) 与自适应惯量轨迹 Fig.4(c)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

p       = init_params('thermal_mode', 'fast_15s');
Ts_e    = 5e-5;                                 % 电气与 VAM 控制小步长 50 us
Ts_th   = p.sim.Ts_th_15s;                      % 热模型与自适应惯量大步长 1 ms
ratio   = round(Ts_th / Ts_e);                  % 多速率步长比 20:1
t_e     = (0:Ts_e:p.sim.T_end_15s)';
N_e     = numel(t_e);
idx_log = 1:ratio:N_e;
t_log   = t_e(idx_log);
N_log   = numel(t_log);

V_pk = p.ac.V_ph_peak;

% 15 s 功率平衡参考序列 (3-6s 减 50kW 至 25kW; 9-12s 增 42kW 至 117kW)
P_ref_seq = 75e3 - 50e3*(t_e >= 3 & t_e < 6) + 42e3*(t_e >= 9 & t_e < 12);

fprintf('============================================================\n');
fprintf('  P4 自适应虚拟惯量控制与电-热闭环对比测试 (纯 MATLAB)\n');
fprintf('============================================================\n');

%% ========================================================================
%  运行三种惯量控制模式: (1) Large J=4, (2) Small J=0.1, (3) Adaptive J(t)
% =========================================================================
modes = {'large', 'small', 'adaptive'};
names = {'Large inertia', 'Small inertia', 'Adaptive inertia'};

P_acdc_all = zeros(N_log, 3);
T_in_all   = zeros(N_log, 3);
J_all      = zeros(N_log, 3);

for m = 1:3
    st_vam  = struct();
    T_in    = p.th.T_init;
    dT_dt   = 0;
    dT_filt = 0;
    if strcmp(modes{m}, 'large')
        J_cur = p.vam.J_large;
    elseif strcmp(modes{m}, 'small')
        J_cur = p.vam.J_small;
    else
        J_cur = p.vam.J0;
    end

    th_grid = 0;
    w_grid  = p.ac.w_nom;
    j = 1;

    for k = 1:N_e
        % 1) 小步长 (50 us) 更新 VAM 变流器与电锅炉功率
        [st_vam, out_vam] = vam_converter_step( ...
            st_vam, [V_pk; 0], th_grid, w_grid, P_ref_seq(k), 0, J_cur, p, Ts_e);
        th_grid = mod(th_grid + Ts_e * w_grid, 2*pi);

        % 2) 大步长 (每 1 ms) 更新建筑热模型与自适应惯量 J(T_in, dT/dt)
        if mod(k - 1, ratio) == 0
            [T_next, dT_dt, ~] = thermal_vess_step( ...
                T_in, out_vam.P_ac_dc, p.th.T_out_nom, 0, p.th, Ts_th);
            if strcmp(modes{m}, 'adaptive')
                [J_cur, dT_filt] = adaptive_J(T_next, dT_dt, dT_filt, p, Ts_th);
            end

            P_acdc_all(j, m) = out_vam.P_ac_dc / 1e3; % kW
            T_in_all(j, m)   = T_in;                  % degC
            J_all(j, m)      = J_cur;                 % pu
            T_in = T_next;
            j = j + 1;
        end
    end
end

%% ========================================================================
%  定量校验 Fig.4(c) 特征点与 Fig.4(a) 三种惯量动态指标
% =========================================================================
J_adapt = J_all(:, 3);
J_peak_3s  = max(J_adapt(t_log >= 3.0 & t_log <= 5.5));
J_min_6s   = min(J_adapt(t_log >= 6.0 & t_log <= 8.5));
J_peak_9s  = max(J_adapt(t_log >= 9.0 & t_log <= 11.5));
J_min_12s  = min(J_adapt(t_log >= 12.0 & t_log <= 14.5));

fprintf('[Test 1 - 自适应惯量 J(t) 关键极值校核 (对照 Fig.4(c) & 结论第2条)]\n');
fprintf('  3 s 负荷突增 (+50kW, 室温下降偏离): J 峰值 = %.4f (原文结论 1.27)\n', J_peak_3s);
fprintf('  6 s 负荷恢复 (室温回升至 20 degC) : J 谷值 = %.4f (原图 Fig.4(c) ~0.35)\n', J_min_6s);
fprintf('  9 s 负荷突减 (-50kW, 室温上升偏离): J 峰值 = %.4f (原图 Fig.4(c) ~1.22)\n', J_peak_9s);
fprintf(' 12 s 负荷恢复 (室温回落至 20 degC) : J 谷值 = %.4f (原图 Fig.4(c) ~0.45)\n', J_min_12s);

fprintf('\n[Test 2 - 9 s 阶跃 (75 -> 117 kW) 三种惯量交换功率性能对比 (P-B 整改: metrics_step 实测稳态基准)]\n');
for m = 1:3
    sm = metrics_step(t_log, P_acdc_all(:, m), 9.0, 11.95);
    fprintf('  %-18s: 稳态 = %6.2f kW, 峰值 = %6.2f kW (超调 %5.2f%%), 10-90%% 上升时间 = %5.1f ms\n', ...
        names{m}, sm.y_ss, sm.y_peak, sm.overshoot_pct, sm.rise_time_ms);
end

fprintf('\n[Test 3 - 毫秒级控制框架下三种惯量的室温差异 (对照原文 §5.1(2))]\n');
max_T_diff = max(max(abs(T_in_all(:,1) - T_in_all(:,3))), max(abs(T_in_all(:,2) - T_in_all(:,3))));
fprintf('  三种惯量间最大室温差异: %.4e degC (原文结论: 毫秒控制尺度下室温曲线几乎重合)\n', max_T_diff);

%% ========================================================================
%  保存结果并按主文献 Fig.4(a)(b)(c) 布局绘图
% =========================================================================
save(fullfile(matDir, 'P4_adaptive_inertia_results.mat'), ...
    't_log', 'P_acdc_all', 'T_in_all', 'J_all', 'names', ...
    'J_peak_3s', 'J_min_6s', 'J_peak_9s', 'J_min_12s');

fig = figure('Name', 'P4 Adaptive Inertia & Fig.4 Preview', 'Position', [60 60 1260 800], 'Color', 'w');
cols = {[0.20 0.45 0.15], [0.68 0.78 0.25], [0.88 0.40 0.15]};

% (a) 左上: AC->DC 交换功率全程 (对应 Fig.4(a) 左半)
subplot(2,2,1);
for m = 1:3
    plot(t_log, P_acdc_all(:, m), 'LineWidth', 1.5, 'Color', cols{m}, 'DisplayName', names{m});
    hold on;
end
grid on; xlabel('Time (s)'); ylabel('Exchange power from AC to DC (kW)');
title('(a) Exchange power variation from AC to DC (对照 Fig.4(a))');
legend('Location', 'northwest'); ylim([0 140]);

% (a-zoom) 右上: 3 s 与 9 s 阶跃局部放大 (对应 Fig.4(a) 右侧放大框)
subplot(2,2,2);
idx_z = (t_log >= 8.95) & (t_log <= 9.65);
for m = 1:3
    plot(t_log(idx_z), P_acdc_all(idx_z, m), 'LineWidth', 1.8, 'Color', cols{m}, 'DisplayName', names{m});
    hold on;
end
grid on; xlabel('Time (s)'); ylabel('Exchange power (kW)');
title('(a-zoom) 9 s 阶跃放大: 自适应惯量兼具大惯量快上升与小惯量低超调');
legend('Location', 'southeast');

% (b) 左下: 建筑室内温度响应 (对应 Fig.4(b))
subplot(2,2,3);
for m = 1:3
    plot(t_log, T_in_all(:, m), 'LineWidth', 1.5, 'Color', cols{m}, 'DisplayName', names{m});
    hold on;
end
grid on; xlabel('Time (s)'); ylabel('Building indoor temperature (^\circC)');
title('(b) Building indoor temperature response (对照 Fig.4(b))');
legend('Location', 'northwest'); ylim([19.6 20.4]);

% (c) 右下: 自适应惯量系数变化过程 (对应 Fig.4(c))
subplot(2,2,4);
plot(t_log, J_adapt, 'LineWidth', 1.6, 'Color', [0.25 0.35 0.80]);
hold on;
yline(1.0, ':k', 'J_0 = 1.0', 'HandleVisibility', 'off');
grid on; xlabel('Time (s)'); ylabel('Adaptive inertia coefficient J');
title('(c) Adaptive inertia coefficient transformation process (对照 Fig.4(c))');
ylim([0.2 1.4]);

sgtitle('P4 自适应虚拟惯量控制及 Fig.4(a)(b)(c) 闭环验证 (纯 MATLAB)', 'FontWeight', 'bold', 'FontSize', 13);

outPng = fullfile(figDir, 'P4_adaptive_inertia_validation.png');
exportgraphics(fig, outPng, 'Resolution', 300);
savefig(fig, fullfile(figDir, 'P4_adaptive_inertia_validation.fig'));
fprintf('\n[完成] P4 验证图已保存至: %s\n', outPng);
