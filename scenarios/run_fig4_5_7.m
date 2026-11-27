%% RUN_FIG4_5_7  P6 阶段：15 s 电-热耦合场景完整复现脚本 (Fig.4 / Fig.5 / Fig.7, 纯 MATLAB)
% 对应工作大纲 §4 P5 & P6:
%   - 调用 models/simulate_riet_15s.m 批量运行 4 组核心工况:
%       Case 1: 有 VESS + 大惯量 (J = 4.0)
%       Case 2: 有 VESS + 小惯量 (J = 0.1)
%       Case 3: 有 VESS + 自适应惯量 (J_0 = 1.0, tau_pos = 1.22, tau_neg = 3.26)
%       Case 4: 无 VESS 对照组 (P* = 75 kW 恒定)
%   - 生成与原文完全对应的三张高清复现图:
%       1) results/figs/Fig4_reproduction.png  (含 Fig.4(a) 及其 4 个局部放大框、Fig.4(b) 及内嵌放大框、Fig.4(c))
%       2) results/figs/Fig5_reproduction.png  (有/无 VESS 频率响应对比)
%       3) results/figs/Fig7_reproduction.png  (三种惯量频率响应及 4 个局部放大框)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
addpath(fullfile(projRoot, 'models'));
figDir = fullfile(projRoot, 'results', 'figs');
matDir = fullfile(projRoot, 'results', 'mat');

p = init_params('thermal_mode', 'fast_15s', 'ac_topology', 'two_dg');

fprintf('======================================================================\n');
fprintf('  P5 & P6: 15 s 电-热耦合多速率协同仿真与 Fig.4 / Fig.5 / Fig.7 复现\n');
fprintf('======================================================================\n');

%% 1. 批量运行 4 组核心工况
cfgs = [ ...
    struct('name', 'Large inertia (J=4)',    'enable_vess', true,  'inertia_mode', 'large'), ...
    struct('name', 'Small inertia (J=0.1)',  'enable_vess', true,  'inertia_mode', 'small'), ...
    struct('name', 'Adaptive inertia',       'enable_vess', true,  'inertia_mode', 'adaptive'), ...
    struct('name', 'Without VESS',           'enable_vess', false, 'inertia_mode', 'nominal')];

res = cell(numel(cfgs), 1);
for i = 1:numel(cfgs)
    res{i} = simulate_riet_15s(p, cfgs(i));
end

%% 2. 打印量化验收指标汇总表 (对照大纲 §1 验收标准)
fprintf('\n%-24s | %8s | %8s | %8s | %9s | %9s | %11s\n', ...
    'Case Name', '9s超调%', '上升(ms)', '3s最低f', '3-6s稳态f', '室温范围', 'J范围(3s/6s)');
fprintf('%s\n', repmat('-', 1, 92));
for i = 1:numel(cfgs)
    m = res{i}.metrics;
    fprintf('%-24s | %7.2f%% | %8.1f | %7.3fHz | %8.4fHz | [%.2f,%.2f] | [%.2f, %.2f]\n', ...
        cfgs(i).name, m.overshoot_9s, m.rise_time_ms, m.f_nadir_3s, m.f_ss_3_6s, ...
        m.T_min, m.T_max, m.J_min_6s, m.J_max_3s);
end

save(fullfile(matDir, 'P6_fig4_5_7_results.mat'), 'p', 'cfgs', 'res');

cols = {[0.22 0.45 0.16], [0.68 0.78 0.25], [0.88 0.40 0.15]}; % 原文深绿/浅黄绿/橙配色
t    = res{1}.t;

%% ========================================================================
%  图 1: 完整复现原文 Figure 4 (a: 交换功率 + 4个右侧放大框; b: 室温 + 内嵌放大框; c: 自适应惯量)
% =========================================================================
fig4 = figure('Name', 'Figure 4 Reproduction', 'Position', [50 40 1280 820], 'Color', 'w');

% --- Fig.4(a) 主图 (左上) ---
ax4a = axes('Position', [0.07 0.55 0.42 0.38]); hold(ax4a, 'on');
for i = 1:3
    plot(ax4a, t, res{i}.P_acdc, 'LineWidth', 1.5, 'Color', cols{i}, 'DisplayName', cfgs(i).name);
end
grid(ax4a, 'on'); box(ax4a, 'on');
xlabel(ax4a, 'Time (s)'); ylabel(ax4a, 'Exchange power from AC to DC (kW)');
title(ax4a, '(a) Exchange power variation from AC to DC');
legend(ax4a, 'Location', 'northwest'); xlim(ax4a, [0 15]); ylim(ax4a, [0 140]);

% --- Fig.4(a) 右侧 4 个局部放大框 (0s 冷启动, 3s, 6s, 9s, 1.0 s 窗长展示衰减振荡) ---
zoom_wins = {[0.00 1.00], [2.95 3.95], [5.95 6.95], [8.95 9.95]};
zoom_pos  = {[0.54 0.76 0.19 0.17], [0.76 0.76 0.19 0.17], ...
             [0.54 0.55 0.19 0.17], [0.76 0.55 0.19 0.17]};
zoom_ttls = {'Zoom 1: t = 0 s (Cold start)', 'Zoom 2: t = 3 s (+50 kW)', ...
             'Zoom 3: t = 6 s (Restore)',    'Zoom 4: t = 9 s (-50 kW)'};
for z = 1:4
    axz = axes('Position', zoom_pos{z}); hold(axz, 'on');
    idx_z = (t >= zoom_wins{z}(1)) & (t <= zoom_wins{z}(2));
    for i = 1:3
        plot(axz, t(idx_z), res{i}.P_acdc(idx_z), 'LineWidth', 1.6, 'Color', cols{i});
    end
    grid(axz, 'on'); box(axz, 'on');
    xlim(axz, zoom_wins{z}); title(axz, zoom_ttls{z}, 'FontSize', 9);
end

% --- Fig.4(b) 建筑室内温度响应 (左下) + 内嵌局部放大框 ---
ax4b = axes('Position', [0.07 0.08 0.42 0.38]); hold(ax4b, 'on');
for i = 1:3
    plot(ax4b, t, res{i}.T_in, 'LineWidth', 1.5, 'Color', cols{i}, 'DisplayName', cfgs(i).name);
end
grid(ax4b, 'on'); box(ax4b, 'on');
xlabel(ax4b, 'Time (s)'); ylabel(ax4b, 'Building indoor temperature (^\circC)');
title(ax4b, '(b) Building indoor temperature response');
legend(ax4b, 'Location', 'northwest'); xlim(ax4b, [0 15]); ylim(ax4b, [19.6 20.4]);

% 内嵌放大框 (对齐原文 Fig.4(b) 红框: 展示 0~1.2 s 冷启动室温微降及三种惯量差异)
ax4b_in = axes('Position', [0.27 0.13 0.18 0.13]); hold(ax4b_in, 'on');
idx_tb  = (t >= 0.00) & (t <= 1.20);
for i = 1:3
    plot(ax4b_in, t(idx_tb), res{i}.T_in(idx_tb), 'LineWidth', 1.4, 'Color', cols{i});
end
grid(ax4b_in, 'on'); box(ax4b_in, 'on');
xlim(ax4b_in, [0.00 1.20]); title(ax4b_in, 'Zoom: 0~1.2 s (Cold start)', 'FontSize', 8);

% --- Fig.4(c) 自适应惯量系数变化过程 (右下) ---
ax4c = axes('Position', [0.55 0.08 0.40 0.38]); hold(ax4c, 'on');
plot(ax4c, t, res{3}.J, 'LineWidth', 1.6, 'Color', [0.25 0.35 0.82]);
yline(ax4c, 1.0, ':k', 'HandleVisibility', 'off');
grid(ax4c, 'on'); box(ax4c, 'on');
xlabel(ax4c, 'Time (s)'); ylabel(ax4c, 'Adaptive inertia coefficient');
title(ax4c, '(c) Adaptive inertia coefficient transformation process');
xlim(ax4c, [0 15]); ylim(ax4c, [0.2 1.4]);

exportgraphics(fig4, fullfile(figDir, 'Fig4_reproduction.png'), 'Resolution', 300);
savefig(fig4, fullfile(figDir, 'Fig4_reproduction.fig'));

%% ========================================================================
%  图 2: 完整复现原文 Figure 5 (有/无 VESS 时的交流频率响应对比)
% =========================================================================
fig5 = figure('Name', 'Figure 5 Reproduction', 'Position', [100 100 880 540], 'Color', 'w');
ax5 = axes('Position', [0.10 0.13 0.84 0.78]); hold(ax5, 'on');
plot(ax5, t, res{4}.f_ac, 'LineWidth', 1.5, 'Color', [0.55 0.55 0.55], ...
    'DisplayName', 'Frequency response without VESS');
plot(ax5, t, res{3}.f_ac, 'LineWidth', 1.6, 'Color', [0.35 0.65 0.25], ...
    'DisplayName', 'Frequency response with VESS');
grid(ax5, 'on'); box(ax5, 'on');
xlabel(ax5, 'Time (s)'); ylabel(ax5, 'Frequency (Hz)');
title(ax5, 'Figure 5: Frequency response with/without VESS for power balance');
legend(ax5, 'Location', 'northwest');
xlim(ax5, [0 15]); ylim(ax5, [48.0 52.0]);

% 右下内嵌放大框 (展示 3~6 s 投入 VESS 后的频率恢复过程)
ax5_in = axes('Position', [0.53 0.20 0.36 0.26]); hold(ax5_in, 'on');
idx_f5 = (t >= 2.8) & (t <= 6.5);
plot(ax5_in, t(idx_f5), res{4}.f_ac(idx_f5), 'LineWidth', 1.4, 'Color', [0.55 0.55 0.55]);
plot(ax5_in, t(idx_f5), res{3}.f_ac(idx_f5), 'LineWidth', 1.5, 'Color', [0.35 0.65 0.25]);
yline(ax5_in, 50.0, ':k', '50.0 Hz', 'LabelHorizontalAlignment', 'right');
grid(ax5_in, 'on'); box(ax5_in, 'on');
xlim(ax5_in, [2.8 6.5]); ylim(ax5_in, [49.55 50.25]);
title(ax5_in, 'Zoom: 2.8~6.5 s (With VESS restores 50 Hz)', 'FontSize', 8.5);

exportgraphics(fig5, fullfile(figDir, 'Fig5_reproduction.png'), 'Resolution', 300);
savefig(fig5, fullfile(figDir, 'Fig5_reproduction.fig'));

%% ========================================================================
%  图 3: Figure 7 (三种惯量下的交流微网真实频率响应 f_ac + 右侧 4 个局部放大框)
% =========================================================================
fig7 = figure('Name', 'Figure 7 Reproduction', 'Position', [80 80 1260 480], 'Color', 'w');

ax7 = axes('Position', [0.06 0.15 0.42 0.74]); hold(ax7, 'on');
for i = 1:3
    plot(ax7, t, res{i}.f_ac, 'LineWidth', 1.4, 'Color', cols{i}, 'DisplayName', cfgs(i).name);
end
grid(ax7, 'on'); box(ax7, 'on');
xlabel(ax7, 'Time (s)'); ylabel(ax7, 'AC Microgrid Frequency (Hz)');
title(ax7, 'Figure 7: AC Microgrid Frequency response for three selected inertia');
legend(ax7, 'Location', 'northwest');
xlim(ax7, [0 15]); ylim(ax7, [49.75 50.25]);

z7_wins = {[2.95 3.95], [5.95 6.95], [8.95 9.95], [11.95 12.95]};
z7_pos  = {[0.54 0.56 0.19 0.33], [0.76 0.56 0.19 0.33], ...
           [0.54 0.15 0.19 0.33], [0.76 0.15 0.19 0.33]};
z7_ttls = {'Zoom 1: t = 3 s (+50 kW)', 'Zoom 2: t = 6 s (Restore)', ...
           'Zoom 3: t = 9 s (-50 kW)', 'Zoom 4: t = 12 s (Restore)'};
for z = 1:4
    axz = axes('Position', z7_pos{z}); hold(axz, 'on');
    idx_z = (t >= z7_wins{z}(1)) & (t <= z7_wins{z}(2));
    for i = 1:3
        plot(axz, t(idx_z), res{i}.f_ac(idx_z), 'LineWidth', 1.6, 'Color', cols{i});
    end
    yline(axz, 50.0, ':k', 'HandleVisibility', 'off');
    grid(axz, 'on'); box(axz, 'on');
    xlim(axz, z7_wins{z}); title(axz, z7_ttls{z}, 'FontSize', 9);
end

exportgraphics(fig7, fullfile(figDir, 'Fig7_reproduction.png'), 'Resolution', 300);
savefig(fig7, fullfile(figDir, 'Fig7_reproduction.fig'));

fprintf('\n[完成] Fig.4 / Fig.5 / Fig.7 复现图已全部保存至: %s\n', figDir);
