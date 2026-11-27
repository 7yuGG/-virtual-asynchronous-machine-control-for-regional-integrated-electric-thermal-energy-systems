%% TEST_P3_VAM  P3 阶段：VAM 变流器建模、锁相同步与双环功率跟踪单元测试 (纯 MATLAB)
% 对应工作大纲 §4 P3:
%   Test 1 (P3.4): 锁相同步与电网频率阶跃测试 (初始相角差 15 deg 锁相 + 电网频率 50 -> 49.8 Hz 阶跃)
%   Test 2 (P3.2 & P3.5): 功率平衡前馈 P* 下的三种惯量 (J=4 / J=0.1 / J=1) 交换功率动态对比 (对照 Fig.4(a))
%   Test 3 (P3.1): 直流母线电压与电锅炉功率平衡校验 (稳压斩波模式 vs 固定电阻模式)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

p  = init_params();
Ts = 5e-5;                                      % 离散仿真步长 50 us (20 kHz)
V_pk = p.ac.V_ph_peak;                          % 400 V 线电压对应的相电压峰值 326.60 V

fprintf('============================================================\n');
fprintf('  P3 VAM 变流器建模、锁相同步与功率跟踪单元测试 (纯 MATLAB)\n');
fprintf('============================================================\n');

%% ========================================================================
%  TEST 1: VAM 锁相同步能力与电网频率阶跃测试 (P3.4)
%    - t = 0: 给定 +15 deg 初始锁相角偏差，检验 δ -> 0 deg 与 ω_norm -> 50 Hz
%    - t = 1.5 s: 电网频率从 50.0 Hz 阶跃至 49.8 Hz，对比 J=0.1, J=1, J=4 的频率跟踪
% =========================================================================
T_end1 = 3.0;
t1     = (0:Ts:T_end1)';
N1     = numel(t1);
J_list1 = [0.1, 1.0, 4.0];
names1  = {'Small inertia (J=0.1)', 'Nominal inertia (J=1.0)', 'Large inertia (J=4.0)'};

f_vam_T1   = zeros(N1, numel(J_list1));
delta_T1   = zeros(N1, numel(J_list1));
f_grid_T1  = 50.0 - 0.2 * (t1 >= 1.5);

for c = 1:numel(J_list1)
    st = struct();
    th_grid = 0;
    for k = 1:N1
        w_g = 2 * pi * f_grid_T1(k);
        if k == 1
            % 首次调用先初始化至稳态平衡功角，再人为施加 +15 deg 扰动检验 Fig.3 自同步收敛
            [st, ~] = vam_converter_step(st, [V_pk; 0], th_grid, w_g, 75e3, 0, J_list1(c), p, Ts);
            delta_eq = wrapToPi(st.theta - th_grid) * (180/pi);
            st.theta = st.theta + 15 * (pi/180);
        end
        [st, out] = vam_converter_step(st, [V_pk; 0], th_grid, w_g, 75e3, 0, J_list1(c), p, Ts);
        f_vam_T1(k, c) = out.f_vam;
        delta_T1(k, c) = out.delta_deg - delta_eq;
        th_grid = mod(th_grid + Ts * w_g, 2*pi);
    end
end

fprintf('[Test 1 - VAM 锁相同步与电网频率阶跃]\n');
fprintf('  t = 1.4 s 锁相角误差 (J=1): %.4e deg (初始 +15 deg)\n', delta_T1(round(1.4/Ts), 2));
fprintf('  t = 2.9 s 频率跟踪值 (J=1): %.4f Hz (电网目标 49.8000 Hz)\n', f_vam_T1(end, 2));

%% ========================================================================
%  TEST 2: 15 s 功率平衡指令下的三种惯量交换功率与内环响应对比 (对照 Fig.4(a))
%    - 方案 A (P3.5): P* = P_EB0 - k_bal * ΔP_load_AC
%      0-3s: 75 kW | 3-6s (+50kW 负荷): 25 kW | 6-9s: 75 kW | 9-12s (-50kW): 117 kW | 12-15s: 75 kW
% =========================================================================
t2    = (0:Ts:p.sim.T_end_15s)';
N2    = numel(t2);
decim = round(1e-3 / Ts);                       % 1 ms 降采样记录
idx2  = 1:decim:N2;
t2_log = t2(idx2);

% 按主文献 Fig.4(a) 构造功率参考序列 (3-6s 减 50kW 至 25kW; 9-12s 增 42kW 至 117kW)
P_ref_seq = 75e3 - 50e3*(t2 >= 3 & t2 < 6) + 42e3*(t2 >= 9 & t2 < 12);

J_list2 = [4.0, 0.1, 1.0];
names2  = {'Large inertia (J=4)', 'Small inertia (J=0.1)', 'Nominal inertia (J=1)'};
P_acdc_T2 = zeros(numel(idx2), numel(J_list2));
udc_T2    = zeros(numel(idx2), numel(J_list2));
isq_T2    = zeros(numel(idx2), numel(J_list2));

for c = 1:numel(J_list2)
    st = struct();
    th_grid = 0;
    w_g = p.ac.w_nom;
    j = 1;
    for k = 1:N2
        [st, out] = vam_converter_step(st, [V_pk; 0], th_grid, w_g, P_ref_seq(k), 0, J_list2(c), p, Ts);
        th_grid = mod(th_grid + Ts * w_g, 2*pi);
        if mod(k - 1, decim) == 0
            P_acdc_T2(j, c) = out.P_ac_dc / 1e3; % kW
            udc_T2(j, c)    = out.u_dc;          % V
            isq_T2(j, c)    = out.is_dq(2);      % A
            j = j + 1;
        end
    end
end

% 提取 9 s 阶跃 (75 -> 117 kW) 的超调量与 10%~90% 上升时间 (P-B 整改: 统一调用 metrics_step)
fprintf('\n[Test 2 - 三种惯量下的交换功率动态特性 (9 s 阶跃: 75 -> 117 kW, 以实测稳态值为基准)]\n');
for c = 1:numel(J_list2)
    sm = metrics_step(t2_log, P_acdc_T2(:, c), 9.0, 11.95);
    fprintf('  %-24s: 稳态 = %6.2f kW, 峰值 = %6.2f kW (超调 %5.2f%%), 10-90%% 上升时间 = %5.1f ms\n', ...
        names2{c}, sm.y_ss, sm.y_peak, sm.overshoot_pct, sm.rise_time_ms);
end

%% ========================================================================
%  TEST 3: 直流侧两种电锅炉模型对比 (regulated_dc 稳压斩波 vs resistive 固定电阻)
% =========================================================================
p_res = init_params('boiler_mode', 'resistive');
st_res = struct();
th_grid = 0;
udc_res = zeros(numel(idx2), 1);
Peb_res = zeros(numel(idx2), 1);
j = 1;
for k = 1:N2
    [st_res, out_r] = vam_converter_step(st_res, [V_pk; 0], th_grid, p.ac.w_nom, P_ref_seq(k), 0, 1.0, p_res, Ts);
    th_grid = mod(th_grid + Ts * p.ac.w_nom, 2*pi);
    if mod(k - 1, decim) == 0
        udc_res(j) = out_r.u_dc;
        Peb_res(j) = out_r.P_eb / 1e3;
        j = j + 1;
    end
end
fprintf('\n[Test 3 - 直流侧母线电压范围 (25 ~ 117 kW 工况)]\n');
fprintf('  regulated_dc 稳压斩波模式 u_dc 范围: [%.2f, %.2f] V (额定 700 V)\n', ...
    min(udc_T2(:,3)), max(udc_T2(:,3)));
fprintf('  resistive    固定电阻模式 u_dc 范围: [%.2f, %.2f] V (按 sqrt(P*R) 变化)\n', ...
    min(udc_res), max(udc_res));

%% ========================================================================
%  保存结果与绘制综合验证图
% =========================================================================
save(fullfile(matDir, 'P3_vam_results.mat'), ...
    't1', 'f_vam_T1', 'delta_T1', 'f_grid_T1', ...
    't2_log', 'P_acdc_T2', 'udc_T2', 'isq_T2', 'udc_res', 'Peb_res', 'names2');

fig = figure('Name', 'P3 VAM Converter Validation (Pure MATLAB)', 'Position', [70 70 1240 780], 'Color', 'w');

% 子图 1: Test 2 交换功率全过程 (对照 Fig.4(a))
subplot(2,2,1);
colors2 = {[0.20 0.45 0.15], [0.68 0.78 0.25], [0.88 0.40 0.15]};
for c = 1:numel(J_list2)
    plot(t2_log, P_acdc_T2(:, c), 'LineWidth', 1.5, 'Color', colors2{c}, 'DisplayName', names2{c});
    hold on;
end
grid on; xlabel('Time (s)'); ylabel('Exchange Power AC to DC (kW)');
title('Test 2: 不同虚拟惯量下的 AC->DC 交换功率 (对照 Fig.4(a))');
legend('Location', 'best'); ylim([0 140]);

% 子图 2: Test 2 局部放大 (3 s 阶跃与 9 s 阶跃超调/上升时间对比)
subplot(2,2,2);
idx_zoom = (t2_log >= 8.95) & (t2_log <= 9.80);
for c = 1:numel(J_list2)
    plot(t2_log(idx_zoom), P_acdc_T2(idx_zoom, c), 'LineWidth', 1.7, 'Color', colors2{c}, 'DisplayName', names2{c});
    hold on;
end
yline(117, ':k', '117 kW Target', 'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
grid on; xlabel('Time (s)'); ylabel('Exchange Power (kW)');
title('Test 2 局部放大 (9.0~9.8 s): 大惯量快上升高超调 vs 小惯量无超调');
legend('Location', 'southeast');

% 子图 3: Test 1 锁相同步与电网频率阶跃跟踪
subplot(2,2,3);
yyaxis left;
plot(t1, f_grid_T1, ':k', 'LineWidth', 1.2, 'DisplayName', 'Grid Frequency');
hold on;
plot(t1, f_vam_T1(:, 2), 'LineWidth', 1.6, 'Color', [0.00 0.45 0.74], 'DisplayName', 'VAM f_{norm} (J=1)');
plot(t1, f_vam_T1(:, 3), '--', 'LineWidth', 1.3, 'Color', [0.20 0.45 0.15], 'DisplayName', 'VAM f_{norm} (J=4)');
ylabel('Frequency (Hz)'); ylim([49.65 50.25]);
yyaxis right;
plot(t1, delta_T1(:, 2), 'LineWidth', 1.4, 'Color', [0.85 0.33 0.10], 'DisplayName', 'Phase Error \delta (deg)');
ylabel('Phase Error \delta (deg)'); ylim([-5 18]);
grid on; xlabel('Time (s)');
title('Test 1: 初始 +15^\circ 自同步收敛与 1.5 s 电网频率阶跃跟踪');
legend('Location', 'best');

% 子图 4: Test 3 直流母线电压 u_dc 对比
subplot(2,2,4);
plot(t2_log, udc_T2(:, 3), 'LineWidth', 1.7, 'Color', [0.00 0.45 0.74], 'DisplayName', 'regulated\_dc (稳压斩波模式)');
hold on;
plot(t2_log, udc_res, '--', 'LineWidth', 1.5, 'Color', [0.85 0.33 0.10], 'DisplayName', 'resistive (固定电阻模式 u_{dc}=\surd(PR))');
yline(p.ac.V_ll*sqrt(2), ':r', 'SPWM 线性调制下限 566 V', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
grid on; xlabel('Time (s)'); ylabel('DC Bus Voltage u_{dc} (V)');
title('Test 3: 直流侧母线电压响应 (验证 P3.1 两种电锅炉接口)');
legend('Location', 'best'); ylim([350 950]);

sgtitle('P3 VAM 变流器：锁相同步、双环功率跟踪与虚拟惯量动态测试 (纯 MATLAB)', 'FontWeight', 'bold', 'FontSize', 13);

outPng = fullfile(figDir, 'P3_vam_validation.png');
exportgraphics(fig, outPng, 'Resolution', 300);
savefig(fig, fullfile(figDir, 'P3_vam_validation.fig'));
fprintf('\n[完成] P3 验证图已保存至: %s\n', outPng);
