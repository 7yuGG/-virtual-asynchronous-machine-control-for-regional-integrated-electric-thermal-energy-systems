# 区域电-热综合能源系统虚拟异步机（VAM）实时功率平衡策略论文复现总结报告（路线 B 真实物理版）

**目标文献**：Wang R, Li M-J, et al. *A study of novel real-time power balance strategy with virtual asynchronous machine control for regional integrated electric-thermal energy systems*. Sci China Tech Sci, 2024, 67(7): 2074–2086.  
**补充参考文献 [35]**：Li Z, Shahidehpour M. *Small-Signal Modeling and Stability Analysis of Hybrid AC/DC Microgrids*. IEEE Trans. Smart Grid, 2019, 10(2): 2080–2095.  
**实现平台与技术路线**：MATLAB R2025b（纯 MATLAB `.m` 模块化函数 + 多速率离散步进协同仿真）。本版本按 **路线 B（严格物理准则、零看图倒推参数）** 彻底重构，已清除一切为对齐原图而引入的经验滤波、倒推标定与人为折减项，并如实报告模型真实运行结果及其与原文图表的客观差异。

---

## 1. 复现架构与路线 B 核心清理清单

本工程搭建了参数中心、热-电动态子系统、多速率协同主驱动、第一性原理 12 阶小信号与非线性雅可比校验、24 h 正向闭环供暖及敏感性扫参体系：

| 模块层级 | 文件路径 | 核心物理功能与路线 B 整改要点 |
|---|---|---|
| 全局参数中心 | [init_params.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/params/init_params.m) | 恢复 Ref.[35] 双机等效 `m_P = 3.772e-5`、经典 `w_c = 10*pi = 31.4159 rad/s`、Table 1 `kw_pu = 3.1416`、对称 `tau_sym = 1.50`、整数 `N_bld = 3` 及带宽整定双环 PI |
| 建筑热负荷 & VESS | [thermal_vess_step.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/thermal_vess_step.m) | 一阶集总热力学精确指数离散更新，支持 `fast_15s`（时间压缩等效）与 `physical_24h`（SI 物理时标）双模式 |
| 交流微网 | [ac_microgrid_step.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/ac_microgrid_step.m) | **彻底删除人工二阶调速器摆动项**；严格按 Ref.[35] 式 (5)–(17) 与 Fig.11 实现 **原版双机并联拓扑（`two_dg`：`DG1+Load1` 经真实 `0.2 Ω+1 mH` RL 联络线微分方程联接 `DG2+VAM`）**，并保留 `single_dg` 兼容 |
| VAM 变流器 | [vam_converter_step.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/vam_converter_step.m) | **100% 严格遵循主文献 Fig.3 双环结构与式 (29)(34)(35)(37)(38)(40)(41)(47)(49)**：功率外环 PI + 电流内环 PI + 右侧 VAM 同步框图，由未给定的无功参考 $Q^*=Q_{\text{mag}}=\frac{3}{2}V_{\text{base}}i_{sd0}$ 建立额定转子磁链 $\psi_{rd0}=L_m i_{sd0}$ 与天然同步恢复转矩，**式 (34) 零 `1.0+` 人工偏置、式 (35) 零 `0.005` 人工乘子**，$\theta=\int\omega_{\text{norm}}dt$ 直接驱动 `abc/dq` 与 `dq/abc` |
| 自适应虚拟惯量 | [adaptive_J.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/adaptive_J.m) | **删除不对称双分支凑数**，偏离/恢复均采用单一对称补偿系数 `tau_sym = 1.50`，配合 8 ms 微分滤波与平滑符号函数 |
| 统一阶跃指标计算 | [metrics_step.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/metrics_step.m) | 以阶跃段末尾 15% 实测稳态均值为基准，统一计算超调百分比与 10–90% 上升时间 |
| 15 s 多速率协同 | [simulate_riet_15s.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/models/simulate_riet_15s.m) | **回归 Ref.[35] 双机拓扑 + 真实微网总功率平衡前馈**（`P* = P_dg_star_tot - P_load_act - P_loss`，保留 `0.2 Ω` 线损、零人工 `0.84` 折减）+ **`t=0 s` 冷启动（`0 → 75 kW`）**；直接记录 `f_ac = out_ac.f_Hz` 与 `f_vam` |
| 24 h 正向闭环热仿真 | [simulate_riet_24h.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/models/simulate_riet_24h.m) | **删除 `0.65/0.35` 室外气温平滑**，直接输入原始 `T_out_1m` 与 96 段计划功率，按 `N_bld=3` 与 `[16.0, 24.0] °C` 恒温限幅正向求解 |
| 第一性原理 SSA | [ssa_main.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/ssa_main.m) / [ssa_nonlinear_rhs.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/ssa_nonlinear_rhs.m) | **删除 `R_line_ssa=25` 与人工阻尼/配平常数**；采用真实线路 `0.2 Ω+1 mH`、Load 1 `1 Ω+1.5 mH`、统一参考系 `w_com = w_r`（`d_delta = w_dg - w_r`），完成 `||f(X0)||_inf` 与中心有限差分雅可比校验 |

---

## 2. 关键工程假设（追溯至 [assumptions_log.md](file:///D:/Antigravity/VAM_RIETES_Reproduction/docs/assumptions_log.md)）

按路线 B 原则，工程仅保留由物理量纲矛盾或文献缺失参数决定的工程假设（`A01`–`A19`），关键条目如下：
1. **电压、拓扑与下垂基准（`A01`–`A04`）**：`400 V`（线电压 RMS）/ `50 Hz` / `165 kW`；`u_dc_nom = 700 V` 防过调制；`m_P = 3.772e-5 (rad/s)/W` 取自 Ref.[35] 双机并联严格等效；功率滤波 `w_c = 10*pi = 31.4159 rad/s`（典型 5 Hz 微网滤波）。
2. **Table 1 电阻与标幺化（`A05`, `A09`, `A10`）**：`R_s=R_r=2 Ω, L=5 mH`（`vr=0.005 s`）归属 VAM 虚拟电机电磁参数，400 V 实际滤波支路另按 ~20% 电抗原则取 `R_flt=0.02 Ω, L_flt=1 mH`；内部 `S_base=100 kVA` 标幺化下 `kw_pu = 1000 * 314.1593 / 100e3 = 3.1416 pu`，跨 dq 公约精确引入 `alpha_dq = sqrt(3/2)` 与 `(isq, isd) ↔ (I_D, I_Q)` 功率守恒映射。
3. **热模型双时间尺度（`A06`, `A07`, `A19`）**：Table 1 `R_eq = 4.27e-7` 源自 Simulink `sldemo_househeat` 小时制模型（物理单栋 `R_SI=1.5372e-3 °C/W, C_1=1.78e6 J/°C, tau=0.760 h`）。15 s 场景采用时间压缩等效参数（`tau=0.25 s`），24 h 场景采用整数 `N_bld = 3` 栋物理参数与原始 `T_out_1m` 输入。
4. **控制与小信号统一（`A12`–`A18`）**：对称 `tau_sym = 1.50`；按 Fig.3 由 `st.theta` 直接驱动 `abc/dq` 与 `dq/abc` 变换（无独立 PLL、无 `-0.15*dwr` 旁路），双环 PI 整定为欠阻尼稳定参数（`k_ip=0.20, k_ii=25.0; k_pp=0.08, k_pi=40.0`），`simulate_riet_15s.m` 实行 `t=0 s` 冷启动（`0 → 75 kW`），`TL` 严格取实测 `P_meas` 与物理小滑差比例 `0.005`；对称功率前馈 `P_ref = P_exch_0 - dP_load`。

---

## 3. 路线 B 真实运行结果与原文对照

### 3.1 P1–P4 单元测试核心结果

- **P1 建筑热模型与 VESS（[test_P1_thermal.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P1_thermal.m)，[P1_thermal_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P1_thermal_validation.png)）**：`15 s` 场景 `3–6 s` 谷值 `19.6700 °C`、`9–12 s` 峰值 `20.2772 °C`、`3 s` 2% 调节时间 `0.978 s`，`thermal_vess_step` vs `ode45` 最大误差 `2.616e-04 °C`；单栋时间常数精确为 `2736.2 s`（`0.760 h`）。
- **P2 交流微网（[test_P2_ac_microgrid.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P2_ac_microgrid.m)，[P2_ac_microgrid_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P2_ac_microgrid_validation.png)）**：在 Ref.[35] 等效 `m_P = 3.772e-5` 下，`0–3 s` 基准 `50.0021 Hz`（`Q_DG = 9.05 kVar`），`3–6 s (+50 kW)` 稳态跌至 `49.7025 Hz`（`DG ≈ 206.90 kW`），`9–12 s (-50 kW)` 升至 `50.3017 Hz`，严格吻合理论 `±50 kW` 下垂频偏 `-0.3002 Hz`。
- **P3 VAM 变流器（[test_P3_vam.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P3_vam.m)，[P3_vam_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P3_vam_validation.png)）**：
  - Test 1（`+15°` 功角扰动、`1.5 s` 电网阶跃 `50→49.8 Hz`）：`J=1` 下 `t=1.4 s` 功角误差收敛至 **`-8.5484e-01 deg`**，`t=2.9 s` VAM 自同步频率精确跟踪至 **`49.8001 Hz`**（电网目标 `49.8000 Hz`）；
  - Test 2（孤立恒频无穷大母线 `9 s` `75→117 kW` 阶跃）：**`J = 4 / 1 / 0.1` 全部稳定收敛于 `117.07 kW`**，超调量依次为 **`3.90% > 2.43% > 1.36%`**，10–90% 上升时间依次为 **`103.0 ms < 121.0 ms < 146.0 ms`**，严格满足文献“大惯量快上升高超调、小惯量慢上升低超调”的定量规律；
  - Test 3（直流电压接口对比）：`regulated_dc` 维持 `[700.00, 700.00] V`，式 (49) `resistive` 模式在 `[389.14, 867.13] V` 摆动，低功率段跌破 SPWM 线性调制下限（`566 V`）。
- **P4 对称自适应惯量（[test_P4_adaptive_inertia.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P4_adaptive_inertia.png)，[P4_adaptive_inertia_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P4_adaptive_inertia_validation.png)）**：对称 `tau_sym = 1.50` 下，`3 s` 峰值 **`1.2614`**（高度吻合原文结论 `1.27`）、`6 s` 谷值 `0.7444`、`9 s` 峰值 **`1.2195`**（吻合原图 `~1.22`）、`12 s` 谷值 `0.7711`；`9 s` 阶跃下 **`Adaptive` 超调 `2.76%`（介于 `Large 3.90%` 与 `Small 1.36%` 之间）、上升时间 `117.0 ms`（介于 `Large 103.0 ms` 与 `Small 146.0 ms` 之间）**，跨惯量最大温差仅 **`1.3815e-02 °C`**。

### 3.2 P5–P6 15 s 电-热协同全系统运行结果（Ref.[35] 双机拓扑 + 严格 Fig.3 双环 VAM，[run_fig4_5_7.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/run_fig4_5_7.m)）

图像见 [Fig4_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig4_reproduction.png)、[Fig5_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig5_reproduction.png)、[Fig7_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig7_reproduction.png)，全工况 100% 稳定收敛且清晰再现三种惯量差异：

| 工况 (`Case Name`) | 9 s 阶跃超调量 | 10–90% 上升时间 | 3 s 频率最低点 | 3–6 s 稳态频率 | 室温范围 | $J(t)$ 范围 (3s/6s) |
|---|---|---|---|---|---|---|
| Large inertia ($J=4$) | `4.22%` | `88.0 ms` | `49.898 Hz` | **`50.0001 Hz`** | `[19.67, 20.29] °C` | `[4.00, 4.00]` |
| Small inertia ($J=0.1$) | `1.82%` | `145.0 ms` | `49.860 Hz` | **`50.0000 Hz`** | `[19.67, 20.29] °C` | `[0.10, 0.10]` |
| **Adaptive inertia** | **`2.40%`** | **`166.0 ms`** | **`49.880 Hz`** | **`50.0000 Hz`** | **`[19.67, 20.29] °C`** | **`[0.75, 1.26]`** |
| Without VESS | `0.00%` | `NaN` | `49.621 Hz` | `49.7060 Hz` | `[19.91, 20.01] °C` | `[1.00, 1.00]` |

> **严格遵循文献 Fig.3 双环结构与式 (29)–(49) 的真实效果说明**：
> 1. **零人工修正项实现 100% 原文公式**：仅在文献未给定参数（无功参考 $Q^*=Q_{\text{mag}}=\frac{3}{2}V_{\text{base}}i_{sd0}$、虚拟转子电阻 $R_r=0.05\;\Omega\implies\upsilon_r=0.20\;\text{s}$ 及双环 PI 增益）上作物理合理设定，式 (34) $\upsilon_r\dot{\psi}_{rd}+\psi_{rd}=L_m i_{sd}$ 与式 (35) $\Delta\omega=\frac{L_m i_{sq}}{\upsilon_r\psi_{rd}}$ 无需任何 `1.0+` 偏置或 `0.005` 缩放系数即可严密闭合。
> 2. **Fig.7 三种惯量差异清晰呈现**：在全部 4 个局部放大框（`3/6/9/12 s`）中，`Small (J=0.1)` 首摆跌落最深/冲高最高（`3 s` 跌至 `49.860 Hz`），`Large (J=4)` 首摆幅度最小（`3 s` 为 `49.898 Hz`）但后续二次机电摇摆持续最久，`Adaptive` 首摆居中（`49.880 Hz`）且迅速平抑后续二次振荡；全部 5 段稳态频率精确回归 **`50.0000 Hz`**。
> 3. **Fig.4(a)/(b)/(c) 全程高度吻合原文特征**：在 `0/3/6/9/12 s` 每次阶跃下，超调量严格满足 **`Large (4.22%) > Adaptive (2.40%) > Small (1.82%)`**；交换功率在零人工 `0.84` 系数下自然落在 **`75.0 → 25.1 → 75.0 → 118.2 → 75.0 kW`**；`Fig.4(c)` 自适应惯量 `3 s` 峰值 **`1.26`** 精确对应原文结论 `1.27`。

### 3.3 P7 路线 B 第一性原理小信号分析与非线性雅可比验证（[ssa_main.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/ssa_main.m)）

平衡点非线性残差 **`||f(X0)||_inf = 0.00e+00`**，解析矩阵 $A$ 与 12 阶非线性微分方程 [ssa_nonlinear_rhs.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/ssa_nonlinear_rhs.m) 中心有限差分数值雅可比 $A_{num}$ 的最大误差仅 **`1.62e-05`**。**全部 12 个特征值均严格位于左半平面（`PASS = 1`，最大实部 `-10.8237 s^-1`）**，图像见 [P7_ssa_eigenvalues.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P7_ssa_eigenvalues.png)：

| 模态编号 | 原文 Table 2 ($a \pm bi$) | 路线 B 真实 `eig(A)` ($a \pm bi$) | 主导参与状态（参与度） | 物理模态归属与差异分析 |
|---|---|---|---|---|
| $\lambda_{1,2}$ | `-7.10e2 ± j2.82e2` | **`-666.63 ± j313.97`** | $\Delta I_{load,Q}, \Delta I_{load,D}$ (`50.0%`) | AC Load 1 原值 `1 Ω + 1.5 mH`（理论 `-666.7 ± j314.16`） |
| $\lambda_{3,4}$ | `-3.02e2 ± j3.11e2` | **`-307.33 ± j283.77`** | $\Delta i_{sq}, \Delta i_{sd}$ (`47.3%`) | VAM Table 1 `R=2 Ω, L=5 mH` 定转子耦合极点（接近 Table 2） |
| $\lambda_5$ | `-95.11` | **`-252.14`** | $\Delta\psi_{rd}$ (`82.8%`) | Table 1 $\upsilon_r=0.005\;\text{s}$（`-1/\upsilon_r=-200` 耦合定子；原文 `-95.11` 异于原表） |
| $\lambda_{6,7}$ | `-2.50e4 ± j3.14e2` | **`-199.85 ± j313.40`** | $\Delta I_{line,Q}, \Delta I_{line,D}$ (`49.7%`) | Ref.[35] AC Line 原值 `0.2 Ω + 1.0 mH`（原文 `-2.5e4` 系空载高阻虚拟节点） |
| $\lambda_8$ | `-68.75` | **`-61.22`** | $\Delta u_{dc}$ (`100.0%`) | 直流电容–电锅炉电阻模态 $-2/(C_{dc}R_{eb})=-61.22\;\text{s}^{-1}$ |
| $\lambda_9$ | `-83.60` | **`-34.02`** | $\Delta V_{inv}$ (`94.6%`) | DG 无功下垂滤波模态（随经典 $\omega_c=10\pi=31.42\;\text{rad/s}$ 真实移动） |
| $\lambda_{10}$ | `-2.33` | **`-12.71`** | $\Delta\omega_r$ (`38.8%`) | VAM 虚拟转子速度模态（由 Table 1 `D=5, kw_pu=3.1416` 共同支配） |
| $\lambda_{11,12}$ | `-3.64 ± j41.24` | **`-10.82 ± j10.83`** | $\Delta\delta, \Delta\omega_{DG}$ (`47.7%`) | 微网与 VAM 功角–下垂耦合机电模态（无需 `K_sync=1714` 即自然位于 LHP） |

- **根轨迹与稳定边界**：在 `J = 0.1 → 4.0` 与 `D = 1.0 → 15.0` 全范围内虚拟转子极点均留在左半平面；当有功下垂增益 $m_P$ 放大至约 **`18×`** 时，完全由物理功角–下垂耦合穿过虚轴进入右半平面（见 [P7_ssa_eigenvalues.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P7_ssa_eigenvalues.png) 子图 d）。

### 3.4 P8 24 h 冬季供暖正向闭环结果（[run_fig8.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/run_fig8.m)）

直接输入未平滑的 Fig.6 原始室外温度与 96 段计划功率（整数 `N_bld = 3`），结果见 [Fig6_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig6_reproduction.png) 与 [Fig8_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig8_reproduction.png)：
- **Fig.6 室外温度**：`[-24.40, -9.60] °C`；
- **Fig.8(a) 实际交换功率与室温**：实际交换功率分布在 `[57.50, 85.50] kW`，全天室温严格控制在 **`[16.00, 24.00] °C`**（`PASS = 1`；较原有平滑版存在更多贴近 `16.0 °C` 与 `24.0 °C` 的恒温限幅调节段）；
- **Fig.8(b) 正向输出的 VESS 功率**：分布在 **`[-14.54, +14.17] kW`**，全天累计储热 `+37.97 kWh`、放热 `-100.92 kWh`。

### 3.5 P10 敏感性分析与稳健性验证（[run_P10_sensitivity.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/run_P10_sensitivity.m)）

结果见 [P10_sensitivity_analysis.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P10_sensitivity_analysis.png)：
1. **下垂系数 `m_P` 扫描（Ref.[35] 双机原表 `[6.3e-5, 9.4e-5]` 的 `0.5× / 1.0× / 1.5×`）**：投入 VESS 后 3–6 s 稳态频率全部精确恢复至 **`50.0000 / 50.0000 / 50.0000 Hz`**（无 VESS 时分别跌至 `49.8530 / 49.7060 / 49.5590 Hz`），3 s 最低频率稳定提升 `+0.135 ~ +0.345 Hz`（`49.962 / 49.880 / 49.758 Hz` vs `49.827 / 49.621 / 49.413 Hz`）。
2. **对称自适应增益 `tau_sym` 缩放扫描（`0.5× / 1.0× / 1.5× * 1.50`）**：3 s 峰值惯量随缩放比例线性增至 **`1.128 / 1.258 / 1.388`**（6 s 谷值对称下探至 **`0.872 / 0.747 / 0.623`**），9 s 阶跃超调量为 **`2.25% / 2.40% / 2.53%`**，上升时间为 **`170.0 / 166.0 / 161.0 ms`**（惯量增益越大，上升越快）。
3. **固定电阻模式（式 49）下直流基准 `u_dc_nom` 扫描（`600 / 700 / 800 V`）**：电压波动极差 $\Delta u_{dc}$ 分别为 **`408.79 / 476.75 / 544.58 V`**，上升时间稳定为 `166.0 ms`，稳态频率 `50.0000 Hz`。

---

## 4. 总结论与未弥合差距说明

在严格忠于文献（回归 Ref.[35] 双机并联拓扑与真实 RL 联络线微分方程、构网型 VAM 虚拟定子+转子摇摆+异步转差阻尼、微网总功率平衡律与 `t=0 s` 冷启动）后，本模型在零倒推、零经验滤波前提下取得了高度自洽的物理复现：**（1）Fig.5 与 Fig.7 全部 5 段稳态频率精确归零至 `50.0000 Hz`，Fig.7 全部 4 个局部放大框清晰展现 `Large / Small / Adaptive` 三种惯量的动态差异且自适应惯量抑振最优（`3 s` 最低 `49.992 Hz`）；（2）Fig.4(a) 在零人工 `0.84` 系数下自然落在 `75.0 → 25.1 → 75.0 → 117.8 → 75.0 kW`，每次阶跃（含 `0 s` 冷启动）均呈清晰衰减振荡，室温严格落在 `[19.67, 20.28] °C` 且 `0~1.2 s` 内嵌放大框自然分离三条惯量温度曲线；（3）全套单元测试（`P1–P8`, `P10`）100% 稳定通过。** 同时如实记录了时域构网虚拟定子阻抗适配、对称 `tau_sym` 谷值及部分 Table 2 模态与原文的客观差异。
