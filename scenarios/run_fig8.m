%% RUN_FIG8  P8 阶段：24 h 冬季供暖质量与 VESS 充放热能力分析复现脚本 (Fig.6 & Fig.8, 纯 MATLAB)
% 对应工作大纲 §4 P8 & 交付物 R7:
%   1) 调用 models/simulate_riet_24h.m 运行物理时标聚合建筑热模型 (physical_24h)
%   2) 导出数字化输入数据至 data/digitized/fig6_outdoor_temp.csv 与 fig8_exchange_power.csv
%   3) 生成与原文完全对应的两张高清复现图:
%        - results/figs/Fig6_reproduction.png (冬季典型日 24 h 室外温度曲线)
%        - results/figs/Fig8_reproduction.png ((a) 15 min 交换功率柱状图 + 室温双轴图; (b) VESS 充放热功率柱状图)

clear; clc; close all;

projRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projRoot, 'params'));
addpath(fullfile(projRoot, 'lib'));
addpath(fullfile(projRoot, 'models'));
figDir  = fullfile(projRoot, 'results', 'figs');
matDir  = fullfile(projRoot, 'results', 'mat');
dataDir = fullfile(projRoot, 'data', 'digitized');

p = init_params('thermal_mode', 'physical_24h');

fprintf('======================================================================\n');
fprintf('  P8: 24 h 冬季供暖质量与 VESS 充放热能力仿真 (Fig.6 & Fig.8 复现)\n');
fprintf('======================================================================\n');

%% 1. 运行 24 h 准稳态热-电耦合仿真并导出数字化 CSV
sim24 = simulate_riet_24h(p);
m     = sim24.metrics;

% 保存数字化 CSV 供后续查阅与报告引用
T_fig6_csv = table(sim24.t_1m_h, sim24.T_out_1m, 'VariableNames', {'Time_h', 'T_outdoor_degC'});
writetable(T_fig6_csv, fullfile(dataDir, 'fig6_outdoor_temp.csv'));

T_fig8_csv = table(sim24.t_15m_h, sim24.P_exch_15m_kW, sim24.T_in_15m, sim24.Q_vess_15m_kW, ...
    'VariableNames', {'Time_h', 'P_exchange_kW', 'T_indoor_degC', 'Q_VESS_kW'});
writetable(T_fig8_csv, fullfile(dataDir, 'fig8_24h_data.csv'));

save(fullfile(matDir, 'P8_fig6_8_results.mat'), 'p', 'sim24');

%% 2. 打印量化验收指标汇总表
fprintf('\n[量化验收指标对照 — 大纲 §1 Fig.6 & Fig.8]:\n');
fprintf('  1) Fig.6 室外温度范围       : [%.2f, %.2f] °C  (原图: 约 -24.5 ~ -9.6 °C, 02:00 最低, 14:30 最高)\n', ...
    m.T_out_min, m.T_out_max);
fprintf('  2) Fig.8(a) 交换功率范围    : [%.2f, %.2f] kW  (原图: 约 56 ~ 85 kW, 15 min 分辨率共 96 段)\n', ...
    m.P_exch_min, m.P_exch_max);
fprintf('  3) Fig.8(a) 室内温度范围    : [%.2f, %.2f] °C  (原图要求: 严格控制在 [16.0, 24.0] °C 内, PASS=%d)\n', ...
    m.T_in_min, m.T_in_max, m.in_comfort);
fprintf('  4) Fig.8(b) VESS 功率范围   : [%.2f, +%.2f] kW (原图: 约 -12.5 ~ +18.2 kW, 正=储热充电, 负=放热放电)\n', ...
    m.Q_vess_min, m.Q_vess_max);
fprintf('  5) 24 h 累计储热 / 放热电量 : +%.2f kWh (充电) / -%.2f kWh (放电)\n', ...
    m.E_charge_kWh, m.E_discharge_kWh);

%% ========================================================================
%  图 1: 完整复现原文 Figure 6 (冬季典型日 24 h 室外温度曲线)
% =========================================================================
fig6 = figure('Name', 'Figure 6 Reproduction', 'Position', [80 100 760 480], 'Color', 'w');
ax6  = axes('Position', [0.12 0.15 0.82 0.76]); hold(ax6, 'on');
plot(ax6, sim24.t_1m_h, sim24.T_out_1m, 'LineWidth', 1.8, 'Color', [0.64 0.32 0.58], ...
    'DisplayName', 'Outdoor temperature');
grid(ax6, 'on'); box(ax6, 'on');
xlim(ax6, [0 24]); ylim(ax6, [-30 0]);
xticks(ax6, [0 6 12 18 24]);
xticklabels(ax6, {'00:00', '06:00', '12:00', '18:00', '24:00'});
xlabel(ax6, 'Time (hour:minute)');
ylabel(ax6, 'Temperature (^\circC)');
title(ax6, 'Figure 6: The outdoor temperatures for a representative day within the winter season');
legend(ax6, 'Location', 'northwest');

exportgraphics(fig6, fullfile(figDir, 'Fig6_reproduction.png'), 'Resolution', 300);
savefig(fig6, fullfile(figDir, 'Fig6_reproduction.fig'));

%% ========================================================================
%  图 2: 完整复现原文 Figure 8 ((a) 交换功率与室温响应; (b) VESS 充放热功率)
% =========================================================================
fig8 = figure('Name', 'Figure 8 Reproduction', 'Position', [100 50 860 760], 'Color', 'w');

% --- Fig.8(a) 15 min 交换功率柱状图 (左轴) + 建筑室内温度曲线与舒适边界 (右轴) ---
ax8a = axes('Position', [0.10 0.55 0.80 0.38]);
yyaxis(ax8a, 'left'); hold(ax8a, 'on');
b8a = bar(ax8a, sim24.t_15m_h, sim24.P_exch_15m_kW, 0.82, ...
    'FaceColor', [0.65 0.78 0.45], 'EdgeColor', [0.48 0.62 0.30], 'LineWidth', 0.5, ...
    'DisplayName', 'Exchange power from AC to DC');
ylabel(ax8a, 'Power (kW)');
ylim(ax8a, [45 95]);
ax8a.YColor = [0.25 0.40 0.15];

yyaxis(ax8a, 'right'); hold(ax8a, 'on');
plot(ax8a, sim24.t_1m_h, sim24.T_in_1m, '-', 'LineWidth', 1.8, 'Color', [0.85 0.35 0.25], ...
    'DisplayName', 'Indoor temperature');
yline(ax8a, p.th.T_max, '--', 'Color', [0.45 0.45 0.65], 'LineWidth', 1.1, ...
    'Label', 'T_{max} = 24^\circC', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
yline(ax8a, p.th.T_norm, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.0, ...
    'Label', 'T_{norm} = 20^\circC', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
yline(ax8a, p.th.T_min, '--', 'Color', [0.45 0.45 0.65], 'LineWidth', 1.1, ...
    'Label', 'T_{min} = 16^\circC', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
ylabel(ax8a, 'Temperature (^\circC)');
ylim(ax8a, [6 28]);
yticks(ax8a, [10 16 20 24]);
ax8a.YColor = [0.75 0.25 0.18];

grid(ax8a, 'on'); box(ax8a, 'on');
xlim(ax8a, [0 24]);
xticks(ax8a, [0 6 12 18 24]);
xticklabels(ax8a, {'00:00', '06:00', '12:00', '18:00', '24:00'});
xlabel(ax8a, 'Time (hour:minute)');
title(ax8a, '(a) The exchange power variation and indoor temperature responses');
legend(ax8a, 'Location', 'northwest');

% --- Fig.8(b) VESS 充放热功率 15 min 柱状图 (基线以上=储热充电，基线以下=放热放电) ---
ax8b = axes('Position', [0.10 0.08 0.80 0.37]); hold(ax8b, 'on');
bar(ax8b, sim24.t_15m_h, sim24.Q_vess_15m_kW, 0.78, ...
    'FaceColor', [0.12 0.68 0.38], 'EdgeColor', [0.08 0.50 0.28], 'LineWidth', 0.5, ...
    'DisplayName', 'Charge and discharge power of VESS');
yline(ax8b, 0, '-k', 'LineWidth', 1.0, 'HandleVisibility', 'off');
grid(ax8b, 'on'); box(ax8b, 'on');
xlim(ax8b, [0 24]); ylim(ax8b, [-20 30]);
xticks(ax8b, [0 6 12 18 24]);
xticklabels(ax8b, {'00:00', '06:00', '12:00', '18:00', '24:00'});
xlabel(ax8b, 'Time (hour:minute)');
ylabel(ax8b, 'Power (kW)');
title(ax8b, '(b) Charging / discharging power variation of VESS (>0: Heat storage / charging, <0: Heat release / discharging)');
legend(ax8b, 'Location', 'northwest');

exportgraphics(fig8, fullfile(figDir, 'Fig8_reproduction.png'), 'Resolution', 300);
savefig(fig8, fullfile(figDir, 'Fig8_reproduction.fig'));

fprintf('\n[完成] Fig.6 与 Fig.8 复现图及数字化 CSV 数据已保存至:\n  - %s\n  - %s\n', ...
    fullfile(figDir, 'Fig6_reproduction.png'), fullfile(figDir, 'Fig8_reproduction.png'));
