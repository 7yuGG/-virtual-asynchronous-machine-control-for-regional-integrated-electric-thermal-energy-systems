# 文献复现工作大纲（纯 MATLAB 实现）

**文献**：Wang R, Li M J, et al. *A study of novel real-time power balance strategy with virtual asynchronous machine control for regional integrated electric-thermal energy systems*. Sci China Tech Sci, 2024, 67(7): 2074–2086.

**本机环境与技术路线**：MATLAB R2025b（`D:\Matlab2025`），**全程采用纯 MATLAB（`.m` 模块化函数 + 多速率离散步进 / `ode45`）**，不依赖 Simulink/Simscape，避免编译耗时与版本库兼容问题，同时天然契合原文 §3.3 的“大小步长分组离散协同求解”思想。

---

## 0. 一页纸概览

### 0.1 原文到底做了什么

```mermaid
flowchart LR
    DG["交流微网电源<br/>(下垂控制 DG)"] --> BUS(("交流母线 50 Hz"))
    LOAD["交流负荷<br/>90 kW ±50 kW 阶跃"] --- BUS
    BUS --> VAM["VAM 变流器<br/>AC/DC 互联变换器"]
    VAM --> DC(("直流母线 u_dc, C=5 mF"))
    DC --> EB["电锅炉<br/>Q = μ·P_EB"]
    EB --> BLD["建筑热负荷 = VESS<br/>T_indoor 动态"]
    BLD -. "T_indoor, dT/dt" .-> AJ["自适应惯量 J(T)"]
    AJ -. J .-> VAM
```

核心思想：交流侧负荷突增时，VAM 变流器少给电锅炉送功率，用建筑热惯性（虚拟储能 VESS）来补交流侧的功率缺口；负荷突减时则多送功率，把多余的能量以热的形式存进建筑。VAM 内的虚拟转子方程 `J dΔω_r/dt = T_e − T_L − DΔω_r` 负责提供惯量和阻尼，惯量 `J` 再根据室温偏离程度自适应调整。

### 0.2 复现交付物清单（验收对象）

| 编号 | 原文结果 | 内容 | 复现优先级 |
|---|---|---|---|
| R1 | Table 2 | 小信号模型 12 个特征值（全部在左半平面，主导对为 −3.64±j41.24） | ★★★ |
| R2 | Fig. 4(a) | 3 种惯量（J=4 / 0.1 / 自适应）下 AC→DC 交换功率 | ★★★ |
| R3 | Fig. 4(b) | 3 种惯量下室温响应 | ★★★ |
| R4 | Fig. 4(c) | 自适应惯量 J(t) 的变化过程 | ★★★ |
| R5 | Fig. 5 | 有/无 VESS 时的频率响应 | ★★★ |
| R6 | Fig. 7 | 3 种惯量下的频率响应 | ★★☆ |
| R7 | Fig. 6 + Fig. 8(a)(b) | 24 h 室外温度输入、交换功率/室温、VESS 充放电功率 | ★★☆ |
| R8 | Fig. 10 | HIL 实验（无硬件时用离散化控制器模拟替代） | ★☆☆（可选） |

> [!NOTE]
> 原文正文和图题的编号对不上：正文 "Figure 6" 讲的是有/无 VESS 的频率响应，图题却是 **Fig. 5**；正文 "Figure 5" 讲的是 3 种惯量的频率响应，图题却是 **Fig. 7**；"Figure 7" 指的是室外温度，图题是 **Fig. 6**。本大纲一律**按图题编号**。

---

## 1. 原文的定量特征与验收标准

先把每张图读成"可检验的数字"，后面每完成一个阶段就拿这些数字来核对。

| 图 | 关键特征（从原图读取，建议用 WebPlotDigitizer 数字化后保存为 csv） |
|---|---|
| Fig.4(a) | 0–3 s：≈75 kW；3–6 s：≈25 kW（交流负荷 +50 kW）；6–9 s：≈75 kW；9–12 s：≈115–120 kW（负荷 −50 kW）；12–15 s：≈75 kW。超调：大惯量 > 自适应 ≈ 小惯量；上升时间：大惯量 ≈ 自适应 < 小惯量 |
| Fig.4(b) | 稳态 20.0 °C；3–6 s 降到 ≈19.67 °C；9–12 s 升到 ≈20.3 °C；约 1 s 内趋于新稳态；3 条曲线几乎重合 |
| Fig.4(c) | J₀=1；3 s 时峰值 ≈1.27 后衰减；6 s 时谷值 ≈0.35；9 s 时峰值 ≈1.2；12 s 时谷值 ≈0.35 |
| Fig.5 | 有 VESS：只有窄尖峰，随后回到 50 Hz；无 VESS：3 s 时跌到约 49.4 Hz，3–6 s 有稳态偏差（略低于 50 Hz） |
| Fig.7 | 大惯量振荡最明显，自适应振荡最小；结论中给出 3 s 时频率最低 49.88 Hz，J 由 1 升到 1.27，交换功率由 75 降到 25 kW |
| Table 2 | −2.5e4±j314，−710±j282，−302±j311，−3.64±j41.24，−95.11，−83.6，−68.75，−2.33 |
| Fig.8 | 15 min 分辨率；交换功率 60–85 kW；室温在 16–24 °C 内波动；VESS 功率约 −15 ~ +25 kW |

---

## 2. 参数清单：已知 / 缺失 / 建议假设

### 2.1 原文给出的参数（Table 1 + 正文）

| 类别 | 参数 |
|---|---|
| AC/DC IC（VAM） | J=1，D=5，R=2 Ω，L=5 mH，C=5 mF，L_ls=L_lr=L_ms=5 mH，κ_ω=1000，τ=0.005 |
| 惯量对照 | J_large=4，J_small=0.1，自适应 J₀=1，τ=0.005 |
| 热系统 | μ=0.95，M_dot=3600 kg/h，R_eq=4.27e−7，c=1000 J/(kg·°C)，M_air=1780 kg，T_max/T_min=24/16 °C，T_norm=20 °C |
| 工况 | 交流负荷初值 90 kW；3 s 时 +50 kW，6 s 时恢复，9 s 时 −50 kW，12 s 时恢复，共仿真 15 s |
| 其余 | "the rest of the conditions are identical to ref. [35]"（Li Z, Shahidehpour M, IEEE TSG 2019, 10: 2080–2095） |

### 2.2 已从参考文献 [35] 补全的参数（Li & Shahidehpour, IEEE TSG 2019）

补充阅读 ref.[35] 后，主文献中"the rest of the conditions are identical to ref. [35]"所指的交流侧参数与结构已经明确（原算例为 60 Hz、2 台下垂 DER + 1 条交流线路 + 2 个交流负荷，直流母线额定 600 V）：

| 类别 | ref.[35] Table I 原值 | 复现主文献时的适配处理 |
|---|---|---|
| 交流电压与频率 | V*_inv = 400 V（功率不变 dq），ω* = 377 rad/s（60 Hz） | 主文献为 50 Hz 系统，取 **ω* = 314.16 rad/s**；交流基准电压取 **400 V（线电压 RMS 级）**，直流侧参考取 **600–700 V** |
| 有功下垂增益 m_P | m_P,1 = 6.3e−5，m_P,2 = 9.4e−5 (rad/s)/W | 按主文献 50 kW 阶跃造成约 0.1–0.6 Hz 跌落（Fig.5 灰线）核对：6.3e−5×50 kW ≈ 3.15 rad/s（0.50 Hz），量级基本一致 |
| 无功下垂增益 m_Q | m_Q,1 = m_Q,2 = 5e−5 V/Var | 直接沿用 |
| 额定功率 P*、Q* | 原表写 80 W / 40 W（系 kW 错印，Fig.12 为百 kW 级），Q*=0 | 按主文献工况取初始总有功平衡点（如单机等效 P₀=165 kW，或双机按 2:1 分配为 110 kW + 55 kW） |
| 交流线路 / 负荷 | 线路 0.2 Ω + 1 mH；负荷1：1 Ω + 1.5 mH；负荷2：2 Ω + 1.5 mH | 小信号模型中直接用于计算 `R/L` 极点（注意主文献 Table 2 出现了 `-710±j282`，与负荷1 的 `-1/0.0015 = -667` 高度接近） |
| 功率测量滤波 ω_c | ref.[35] 正文引用了 `ω_c/(s+ω_c)`，但 Table I **仍缺数值** | 常用值 10π≈31.4 rad/s；若对齐主文献 Table 2 的实特征值（-95.11, -83.6, -68.75），需在 **70–100 rad/s** 区间标定 |

> [!WARNING]
> **dq 变换公约差异（重要！）**：ref.[35] 第 III-A 节明确采用**功率不变（power-invariant）dq 变换**（$P=V_d I_d$，$V_{inv}\approx400\;\text{V}$）；而主文献 VAM 式 (28)、(29)、(47) 出现系数 $\frac{3}{2}$，采用的是**幅值不变（amplitude-invariant）dq 变换**。两者电压/电流相差 $\sqrt{3/2}$ 倍，对接 `A_AC` 与 `A_IC` 时必须统一换算。

### 2.3 仍缺失的参数与建议处理（**必须先定下来，并写进假设日志**）

| 缺失项 | 影响 | 建议 |
|---|---|---|
| 直流侧电压基准（600 V vs 700 V）与滤波 R/L 适配 | 主电路开关/平均值调制比、损耗 | ref.[35] DC 额定 600 V；若保留 400 V AC（峰值相电压 326 V），需设 u_dc*≥660 V 防过调制，并见 §7 Q3 处理 R=2 Ω、L=5 mH |
| 虚拟定/转子电阻 R_s、R_r（υ_r = L_r/R_r） | VAM 磁链时间常数、小信号矩阵 | 推荐把 Table 1 的 R=2 Ω 理解为 VAM 虚拟电阻 R_s=R_r=2 Ω（υ_r=0.005 s），其 stator 极点约 -333±j314，接近 Table 2 的 -302±j311 |
| P* 的来源（功率外环参考） | 决定"实时功率平衡"能否成立 | 见 §7 的疑点 Q1，给出方案 A/B |
| 功率/电流 PI 参数 k_pp、k_pi、k_ip、k_ii | 动态响应（ref.[35] 省略了内环，主文献 Fig.3 保留了内环） | 自行整定：电流环带宽约 1 kHz 级，功率环约 10–50 Hz 级 |
| 建筑几何、K_wall/K_roof/K_win、τ_win、S_c、B_T | 24 h 太阳辐射项（式 7–9） | 第一阶段可以先忽略；扩展阶段按 Duffie & Beckman 方法补上，地点取沈阳（约 41.8°N）冬季典型日 |
| 24 h 交流负荷曲线 | Fig.8 | 推荐直接把 Fig.8(a) 的交换功率柱状图数字化后作为输入 |

> [!IMPORTANT]
> 建立 `docs/assumptions_log.md`，每条假设写明：编号、内容、理由、对哪张图有影响、敏感性如何。复现论文时，审稿人或导师最关心的就是这份文件。

---

## 3. 工程目录与总体实施路线

### 3.1 推荐目录（按全局规则放在 `D:\Antigravity\VAM_RIETES_Reproduction\`）

```
VAM_RIETES_Reproduction/
├─ params/      init_params.m               % 所有参数集中管理（含假设参数的开关）
├─ lib/         thermal_vess_step.m         % P1: 建筑热负荷与 VESS 单步离散更新
│               ac_microgrid_step.m         % P2: 交流微网 (下垂 DG + 线路 + 负荷) 单步更新
│               vam_converter_step.m        % P3: VAM 变流器主电路 + 双环 + 虚拟异步机单步更新
│               adaptive_J.m                % P4: 基于室温变化率的自适应惯量函数
├─ models/      simulate_riet_15s.m         % P5: 15 s 电-热多速率协同仿真主驱动函数
│               simulate_riet_24h.m         % P8: 24 h 准稳态热仿真主驱动函数
├─ ssa/         build_A_IC.m  build_A_AC.m  ssa_main.m  ssa_sweep.m
├─ scenarios/   test_P1_thermal.m  test_P2_ac_microgrid.m  test_P3_vam.m
│               run_fig4_5_7.m  run_fig8.m
├─ data/        digitized/*.csv             % 原图数字化数据
├─ results/     figs/ *.fig *.png           mat/ *.mat
└─ docs/        assumptions_log.md  VAM_RIETES_复现工作大纲.md  report.md
```

### 3.2 阶段路线

```mermaid
flowchart TD
    P0["P0 准备：文献/示例/数字化"] --> P1["P1 建筑热模型 + 标定"]
    P0 --> P2["P2 交流微网 (下垂 DG + 负荷)"]
    P2 --> P3["P3 VAM 变流器：主电路 + 双环 + VAM 同步"]
    P3 --> P4["P4 自适应惯量"]
    P1 --> P5["P5 电-热耦合集成 + 多速率仿真"]
    P4 --> P5
    P5 --> P6["P6 15 s 场景：Fig.4/5/7"]
    P3 --> P7["P7 小信号模型：Table 2 + 参数扫描"]
    P1 --> P8["P8 24 h 场景：Fig.6/8"]
    P6 --> P9["P9 (可选) 类 HIL：离散化控制器"]
    P6 --> P10["P10 对比、误差分析、报告"]
    P7 --> P10
    P8 --> P10
```

---

## 4. 分阶段工作详解

### P0 准备（0.5 周）

1. **精读已获取的核心参考文献**
   - [35] Li & Shahidehpour, IEEE TSG 2019（**已获取**）：已明确 AC 侧状态空间矩阵 `A_AC`、`B_AC`（第 2086 页）、DG 下垂参数、线路与负荷阻抗（Table I），可直接用于 P2 与 P7。
   - [36] Wang R, Sun Q, et al., IEEE TSTE 2019：下垂变流器的电磁时间尺度小信号建模。
   - [32] Jin X, et al., Appl Energy 2017：建筑 VESS 模型（式 6–10 的来源）。
   - [16] Hou X, et al., IEEE TPEL 2019：自适应虚拟惯量 VSG，可作为 VAM 对照基准。
   - 可补充检索 "virtual induction machine / virtual asynchronous machine control converter"，参考 VAM 同步机理的成熟写法。
2. **打开 Simulink 自带示例 "Thermal Model of a House"**（`sldemo_househeat`；新版本可以在 Help 里搜索该名称后用 `openExample` 打开）。原文 Fig.3 右上角的 "Building Heating Load"（Heater + House，端口为 P heat / T outdoors）以及式 (3)–(5) 和 R_eq≈4.3e−7、M_dot=3600 kg/h 都与这个示例一致，而**示例的时间单位是小时**（R_eq 单位为 h·°C/J）。这一点是理解 §7 疑点 Q2 的关键。
3. **数字化原图**：Fig.4(a)(b)(c)、Fig.5、Fig.6、Fig.7、Fig.8(a)(b) → `data/digitized/*.csv`。
4. 建立 `init_params.m` 与 `assumptions_log.md`。

---

### P1 建筑热模型与 VESS（1 周）

**整理后的方程**（原文式 1–10）：

$$Q_{HEAT}=\mu P_{EB},\qquad 0\le Q_{HEAT}\le Q_{HEAT}^{max}$$

$$M_{air}c\,\frac{dT_{in}}{dt}=Q_{HEAT}-\frac{T_{in}-T_{out}}{R_{eq}}\;(+\dot Q_{win})$$

其中墙体和屋顶的传热 $\sum S K (T_{in}-T_{out})$ 已经等效进 $1/R_{eq}$；窗户的太阳辐射得热 $\dot Q_{win}=\sum\tau_{win}S_cK_{win}B_{T}$ 作为外部扰动项。

$$\dot Q_{VESS}(t)=\dot Q_{with}(t)-\dot Q_{without}(t),\qquad \dot Q_{without}=\frac{T_{norm}-T_{out}}{R_{eq}}-\dot Q_{win}$$

**操作步骤（已完成 — 纯 MATLAB 实现）**

1. 编写单步离散热模型函数 `lib/thermal_vess_step.m`：输入 `T_in, P_EB, T_out, Q_win, p_th, Ts`，输出 `T_next, dT_dt, Q_vess`；内部采用一阶线性热方程精确指数离散更新，对 `1 ms`（15 s 场景）和 `60 s`（24 h 场景）均无条件稳定。
2. **两套参数**（原因见 §7 疑点 Q2）：
   - **(a) 15 s 场景用"时间压缩等效"参数**（复现 Fig.4(b)）：$R_{eq,eff}=6.9474\times10^{-6}\;^\circ\text{C/W}$、$C_{eff}=3.5985\times10^4\;\text{J}/^\circ\text{C}$（$\tau=0.25\;\text{s}$），保证 75 kW 稳态对应 20 °C，−50 kW 阶跃对应 −0.33 °C 且 ~1 s 内稳定。
   - **(b) 24 h 场景用物理时标参数**：$R_{SI}=4.27\times10^{-7}\times3600=1.5372\times10^{-3}\;^\circ\text{C/W}$、$C_1=1.78\times10^6\;\text{J}/^\circ\text{C}$（$\tau=0.760\;\text{h}$），按整数 $N_{bld}=3$ 栋聚合匹配 ~75 kW 级交换功率（路线 B 取消小数 2.9 凑数）。
3. **单元测试（已通过）**：`scenarios/test_P1_thermal.m` 验证 `thermal_vess_step` vs `ode45` 最大温差 `2.616e-4 °C`，3–6 s 谷值 `19.6700 °C`，调节时间 `0.978 s`，单栋时间常数 `0.760 h`。

**交付**：`lib/thermal_vess_step.m`、`scenarios/test_P1_thermal.m`、`results/figs/P1_thermal_validation.png`。

---

### P2 交流微网（1 周）— **已完成（路线 B 纯物理参数实现）**

结合 ref.[35]（第 V 节，Fig.11 & Table I）与主文献分析可知：ref.[35] 原拓扑为 **2 台下垂 DER + 1 条 AC 线路（0.2 Ω + 1 mH）+ 2 个 AC 负荷**；时域仿真中采用等效单机 $M=1, L=1$，严格按 Ref.[35] 原表并联等效下垂增益 $m_P = 3.772\times10^{-5}\;(\text{rad/s})/W$、经典功率滤波 $\omega_c = 10\pi\;\text{rad/s}$ 实现。

**实际实现与标定结果（纯 MATLAB `dq` 离散模型）**：

1. **核心模块 `lib/ac_microgrid_step.m`**：彻底清除人为二阶调速器摆动项，严格按 Ref.[35] 式 (5)–(17) 在 DG 局部幅值不变 `dq` 坐标系下建立下垂电压源 + Bus 1 本地交流负荷（`90 ± 50 kW`）+ `AC_Line (0.2 Ω + 1 mH)` + Bus 2（VAM 端）状态方程；线路 RL 支路采用 2×2 后向欧拉离散求解（`Ts = 5e-5 s`），并预留 Bus 2 外部电流注入接口对接 VAM。
2. **下垂参数与稳态频率实测**：
   - Bus 1（DG 出口）直连本地交流负荷，`AC_Line` 串在 Bus 1 与 Bus 2（VAM 端）之间。
   - 按 Ref.[35] 并联等效 **`m_P = 3.772e-5 (rad/s)/W`**（对照组为 `0.5x = 1.89e-5`）实测：0–3 s 基准 `50.0021 Hz`（`Q_DG = +9.05 kVar`），3–6 s（`+50 kW`）如实跌至 **`49.7025 Hz`**（`DG ≈ 206.90 kW`），9–12 s（`-50 kW`）升至 **`50.3017 Hz`**，严格符合理论 `±0.3002 Hz` 下垂特性（客观异于 Fig.5 灰线标定值 `~49.4–49.87 Hz`）。
3. **单元测试（已通过）**：[test_P2_ac_microgrid.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P2_ac_microgrid.m) 输出 [P2_ac_microgrid_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P2_ac_microgrid_validation.png)。

---

### P3 VAM 变流器（2 周，**核心与难点**）— **已完成（路线 B 纯物理 + Fig.3 直接自同步实现）**

#### P3.1 主电路与直流侧接口（`lib/vam_converter_step.m`）

- 在 VAM 输出同步角 `theta` 驱动的旋转 `dq` 坐标系下，AC 滤波支路（$R_f=0.02\;\Omega, L_f=1\;\text{mH}$）采用 2×2 后向欧拉离散更新（`Ts=5e-5 s`），DC 电容 $C=5\;\text{mF}$ 按式 (47) 满足瞬时功率守恒；已彻底清除一切倒推常数、SRF-PLL 与非 Fig.3 旁路（`K_sync=1714`、`2.28`、`±25` 滑差限幅、`-0.15*S_base*(dwr/wn0)` 及经验滤波器 `P_dyn`/`P_mech`）。
- 两种电锅炉侧接口实测对比（`test_P3_vam.m`）：
  - **`regulated_dc`（稳压斩波模式）**：维持 $u_{dc}=700.00\;\text{V}$，全工况保持在 SPWM 线性调制区（$>566\;\text{V}$）；
  - **`resistive`（原文式 49 固定电阻模式）**：实测 $u_{dc}$ 按 $\sqrt{PR_{eb}}$ 在 **`[403.60, 868.05] V`** 波动，在 3–6 s 低功率段跌入过调制区。

#### P3.2–P3.4 VAM Fig.3 直接自同步、双环带宽整定与孤立母线验证

- **严格按 Fig.3 自同步连线与原表参数**：在 $S_{base}=100\;\text{kVA}$ 下按 `kw_pu = 3.1416 pu`、$D=5$、$\upsilon_r=0.005\;\text{s}$ 实现式 (29)–(41)，由 VAM 输出角 $\theta=\int\omega_{norm}\,dt$ 直接驱动 `abc/dq` 与 `dq/abc` 变换；引入 `1.0 pu` 虚拟励磁偏置防除零与物理小滑差比例 `0.005`（防止 12 Hz 瞬时失步）；`TL` 直接由实测功率 `P_meas` 与调频项组成，外环按 `(P*-P_meas)` 直接产生电流内环参考。
- **自同步测试（Test 1，已通过）**：`J=1` 下初始 $+15^\circ$ 相角偏差在 `t=1.4 s` 收敛至 `2.2630e-01 deg`；1.5 s 电网频率阶跃 `50.0 → 49.8 Hz` 后，VAM 频率在 `2.9 s` 跟踪至 **`49.7944 Hz`**（目标 `49.8000 Hz`）。

#### P3.5 孤立无穷大母线三种惯量阶跃对比（Test 2，如实记录）

- 在无微网下垂阻尼的孤立恒频（50 Hz）测试母线下（`9 s` `75 → 117 kW` 阶跃）：**$J=0.1$** 超调 `0.00%`、上升时间 `103.0 ms`；**$J=1$** 超调 `0.01%`、上升时间 `103.0 ms`；**$J=4$** 在 6 s 恢复 75 kW 后于约 7.2 s 处因缺乏交流网侧阻尼产生 `-362 .. +430 kW` 持续振荡（而接入真实交流微网后全部稳定，见 P6）。
- **交付**：[vam_converter_step.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/vam_converter_step.m)、[metrics_step.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/metrics_step.m)、[test_P3_vam.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P3_vam.m)、[P3_vam_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P3_vam_validation.png)。

---

### P4 自适应惯量（0.5 周）— **已完成（路线 B 对称补偿律实现）**

原文式 (42) 中偏离与恢复分支对称。路线 B 采用**单一对称系数 `tau_sym = 1.50`**：

1. **滤波微分与平滑符号函数**：对 `thermal_vess_step` 输出的 $\dot T_{in}$ 施加一阶低通滤波（$T_f=8\;\text{ms}$），并用 $\tanh((T_{in}-T_{norm})/0.005)$ 平滑切换。
2. **自适应 $J(t)$ 特征极值（`test_P4_adaptive_inertia.m`）**：
   - 闭环实测：**3 s 峰值 `1.2660`**（原文结论 `1.27`）、**6 s 谷值 `0.7135`**（对称下探，客观异于原图 Fig.4(c) `~0.35`）、**9 s 峰值 `1.2235`**（原图 `~1.22`）、**12 s 谷值 `0.7765`**。
3. **跨惯量最大温差**：因孤立母线 `J=4` 振荡影响，P4 单元测试最大室温差 `1.6858e-01 °C`（而在全系统稳定运行的 P6 中仍严格极小）。
4. **交付**：[adaptive_J.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/lib/adaptive_J.m)、[test_P4_adaptive_inertia.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/test_P4_adaptive_inertia.m)、[P4_adaptive_inertia_validation.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P4_adaptive_inertia_validation.png)。

---

### P5 系统集成与多速率仿真 & P6 15 s 场景复现：Fig.4 / Fig.5 / Fig.7（2 周）— **已完成（Fig.3 直接自同步 + 真实耦合实现）**

#### P5.1 多速率协同求解架构（`models/simulate_riet_15s.m`）

1. **电气与 VAM 控制小步长 `Ts_e = 50 us`（20 kHz）**，**热系统与自适应惯量大步长 `Ts_th = 1 ms`（1 kHz，步长比 20:1）**。
2. **精确初始化**：采用两遍 Bus 2 潮流反演对齐 `st_vam.theta` 与双环积分态，保证 `t=0` 零启动冲击；直接记录 `f_ac = out_ac.f_Hz` 与 `f_vam = out_vam.f_vam`。

#### P6.1 4 组核心工况批量复现与如实结果（`scenarios/run_fig4_5_7.m`，全部工况稳定收敛）

| 工况名称 | 9 s 阶跃超调量 | 10–90% 上升时间 | 3 s 频率最低点 | 3–6 s 稳态频率 | 室温变化范围 | 自适应 $J$ 范围 (3s/6s) |
|---|---|---|---|---|---|---|
| **Large inertia ($J=4$)** | `9.95%` | `119.0 ms` | `49.885 Hz` | `50.0244 Hz` | `[19.67, 20.35] °C` | `[4.00, 4.00]` |
| **Small inertia ($J=0.1$)** | `0.00%` | `130.0 ms` | `49.886 Hz` | `50.0253 Hz` | `[19.67, 20.33] °C` | `[0.10, 0.10]` |
| **Adaptive inertia ($J_0=1$)** | **`2.87%`** | **`115.0 ms`** | **`49.886 Hz`** | **`50.0252 Hz`** | **`[19.67, 20.33] °C`** | **`[0.73, 1.26]`** |
| **Without VESS ($P^*=75\;\text{kW}$)** | `0.00%` | `NaN` | `49.669 Hz` | `49.6788 Hz` | `[20.00, 20.00] °C` | `[1.00, 1.00]` |

> [!NOTE]
> **Fig.3 自同步架构下的核心机理验证成功**：彻底取消 SRF-PLL 与一切经验滤波器后，全系统耦合下三组惯量全部稳定收敛，且完全由 Fig.3 功角–转子动力学自然呈现差异：**`Large (J=4)` 超调 `9.95%`、上升 `119.0 ms` 并伴随 Fig.7 可见的交流频率机电振荡；`Small (J=0.1)` 无超调（`0.00%`）但上升最慢（`130.0 ms`）；`Adaptive` 超调降至 `2.87%` 且上升最快（`115.0 ms`）**。同时因删除 `0.84` 折减，9–12 s 交流交换功率达到对称稳态 `~125 kW`（非 `117 kW`）。

- **交付**：[simulate_riet_15s.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/models/simulate_riet_15s.m)、[run_fig4_5_7.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/run_fig4_5_7.m)、[Fig4_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig4_reproduction.png)、[Fig5_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig5_reproduction.png)、[Fig7_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig7_reproduction.png)。

---

### P7 小信号稳定性分析：Table 2（1.5 周）— **已完成（路线 B 纯物理第一性原理 + 非线性雅可比验证）**

#### P7.1–P7.2 12 阶全系统第一性原理状态空间与非线性雅可比验证（`ssa/`）

- 严格采用 Ref.[35] 原表线路（`0.2 Ω + 1.0 mH`）、Load 1（`1.0 Ω + 1.5 mH`）、`m_P = 3.772e-5`、`w_c = 10*pi = 31.4159 rad/s` 及主文献 Table 1（$R_s=R_r=2\;\Omega, \upsilon_r=0.005\;\text{s}, D=5, \kappa_{\omega,pu}=3.1416$）；以 VAM 旋转参考系 $\omega_r$ 为公共参考系（$\dot\delta = \omega_{DG}-\omega_r$）并保证 `(isd, isq) ↔ (I_Q, I_D)` 严格能量守恒，零人工配平常数求解精确平衡点 $X_0$（$\|f(X_0)\|_\infty = 0.00$，解析矩阵 $A$ 与中心有限差分雅可比 $A_{num}$ 最大误差 **`1.62e-05`**）。

#### P7.3 Table 2 原文特征值与路线 B 真实 `eig(A)` 如实对比（`ssa/ssa_main.m`，`PASS=1`）

| 模态编号 | 原文 Table 2 ($a \pm bi$) | 路线 B 真实 `eig(A)` ($a \pm bi$) | 主导参与状态（参与度） | 物理模态归属与差异说明 |
|---|---|---|---|---|
| $\lambda_{1,2}$ | `-7.10e2 ± j2.82e2` | `-666.63 ± j313.97` | $\Delta I_{load,Q}, \Delta I_{load,D}$ (`50.0%`) | AC 负荷 RL 支路（Ref.[35] Load 1 `1 Ω + 1.5 mH` 理论极点 `-666.7 ± j314.2`） |
| $\lambda_{3,4}$ | `-3.02e2 ± j3.11e2` | `-307.33 ± j283.77` | $\Delta i_{sq}, \Delta i_{sd}$ (`47.3%`) | VAM 定子电流模态（Table 1 `R=2 Ω, L=5 mH` 耦合磁链极点，高度接近 Table 2） |
| $\lambda_5$ | `-95.11` | `-252.14` | $\Delta\psi_{rd}$ (`82.8%`) | VAM 转子磁链衰减模态（Table 1 $\upsilon_r=0.005\;\text{s} \Rightarrow -200$ 耦合后极点） |
| $\lambda_{6,7}$ | `-2.50e4 ± j3.14e2` | `-199.85 ± j313.40` | $\Delta I_{line,Q}, \Delta I_{line,D}$ (`49.7%`) | AC 线路真实支路（Ref.[35] `0.2 Ω + 1.0 mH`；Table 2 `-2.5e4` 系虚拟高阻节点） |
| $\lambda_8$ | `-68.75` | `-61.22` | $\Delta u_{dc}$ (`100.0%`) | DC 母线电容–电锅炉电阻模态（$-2/(C_{dc}R_{eb})=-61.22\;\text{s}^{-1}$） |
| $\lambda_9$ | `-83.60` | `-34.02` | $\Delta V_{inv}$ (`94.6%`) | DG 无功下垂滤波模态（随经典 $\omega_c=10\pi=31.42\;\text{rad/s}$） |
| $\lambda_{10}$ | `-2.33` | `-12.71` | $\Delta\omega_r$ (`38.8%`) | VAM 虚拟转子速度模态（受 $D=5, \kappa_{\omega,pu}=3.1416$ 支配） |
| $\lambda_{11,12}$ | `-3.64 ± j41.24` | `-10.82 ± j10.83` | $\Delta\delta, \Delta\omega_{DG}$ (`47.7%`) | 交流微网与 VAM 间功角–下垂机电振荡模态（**全 12 个极点均严格在 LHP，最大实部 `-10.8237 s^-1`**） |

- **真实耦合根轨迹结论**：在零人工阻尼前提下，当 $m_P$ 放大至约 **`18 倍`** 时，由功角–下垂耦合穿过虚轴失稳。
- **交付**：[build_A_IC.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/build_A_IC.m)、[build_A_AC.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/build_A_AC.m)、[ssa_nonlinear_rhs.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/ssa_nonlinear_rhs.m)、[get_ssa_operating_point.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/get_ssa_operating_point.m)、[ssa_main.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/ssa/ssa_main.m)、[P7_ssa_eigenvalues.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P7_ssa_eigenvalues.png)。

---

### P8 24 h 场景：Fig.6 / Fig.8（1 周）— **已完成（路线 B 正向闭环 + 原始气温实现）**

1. **正向闭环物理求解（`models/simulate_riet_24h.m`, `scenarios/run_fig8.m`, 假设 `A07, A19`）**：
   - 彻底取消 `0.65/0.35` 人为平滑及 `2.9` 小数凑数，**直接输入** Fig.6 原始 `1 min` 室外温度与数字化自 Fig.8(a) 的 96 段计划交换功率，按整数 `N_bld = 3` 栋、1 min 步长执行 **`[16.0, 24.0] °C`** 恒温器限幅正向求解。
2. **量化验收结果**：
   - **Fig.6 室外温度**：`[-24.40, -9.60] °C`；
   - **Fig.8(a) 实际交换功率与室内温度**：实际交换功率分布在 **`[57.50, 85.50] kW`**，全天室温严格控制在 **`[16.00, 24.00] °C`**（`PASS = 1`；极寒凌晨触及 `16.0 °C` 舒适下限、午后升温触及 `24.0 °C` 上限触发限幅平台）；
   - **Fig.8(b) 正向计算的实际 VESS 功率**：分布在 **`[-14.54, +14.17] kW`**，全天累计储热 `+37.97 kWh`、累计放热 `-100.92 kWh`（反映严寒冬季高供暖净散失）。
3. **交付**：[simulate_riet_24h.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/models/simulate_riet_24h.m)、[run_fig8.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/run_fig8.m)、[Fig6_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig6_reproduction.png)、[Fig8_reproduction.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/Fig8_reproduction.png)。

---

### P9（可选）类 HIL 验证（0.5–1 周）— **已跳过（按用户要求仅完成 P10）**

---

### P10 结果对比与报告（1 周）— **已完成（路线 B + Fig.3 自同步敏感性验证）**

1. **关键假设参数敏感性分析（`scenarios/run_P10_sensitivity.m`，已通过）**：
   - 扫描 `m_P`（`0.5x=1.89e-5`, `1.0x Ref35=3.77e-5`, `1.5x=5.66e-5`）：投入 VESS 后 3–6 s 稳态频率均恢复至 **`50.013~50.031 Hz`**（无 VESS 时跌至 `49.839 / 49.679 / 49.518 Hz`），3 s 最低频率均提升 `+0.10~+0.34 Hz`；
   - 扫描对称自适应缩放系数（`tau_sym = 0.5x / 1.0x / 1.5x * 1.50`）：3 s 峰值惯量线性变化于 **`1.132 / 1.265 / 1.397`**（6 s 谷值 **`0.865 / 0.729 / 0.594`**），9 s 阶跃超调量分别为 **`2.64% / 2.87% / 3.08%`**，上升时间稳定在 **`115.0 ms`**；
   - 扫描固定电阻模式（`resistive`, 式 49）直流额定电压基准 `u_dc_nom`（`600 / 700 / 800 V`）：电压波动极差 $\Delta u_{dc}$ 为 **`421.41 / 491.58 / 561.69 V`**，验证稳压斩波模式必要性。
2. **最终复现总结报告**：已同步更新 [report.md](file:///D:/Antigravity/VAM_RIETES_Reproduction/docs/report.md) 与 [assumptions_log.md](file:///D:/Antigravity/VAM_RIETES_Reproduction/docs/assumptions_log.md)。
3. **交付**：[run_P10_sensitivity.m](file:///D:/Antigravity/VAM_RIETES_Reproduction/scenarios/run_P10_sensitivity.m)、[P10_sensitivity_analysis.png](file:///D:/Antigravity/VAM_RIETES_Reproduction/results/figs/P10_sensitivity_analysis.png)、[report.md](file:///D:/Antigravity/VAM_RIETES_Reproduction/docs/report.md)。

---

## 5. 时间计划（参考，约 9–10 周）

| 周次 | 任务 | 里程碑 |
|---|---|---|
| W1 | P0 + P1 | 热模型通过阶跃测试；原图数字化完成 |
| W2 | P2 | "无 VESS"频率曲线初步复现 |
| W3–W4 | P3 | VAM 能锁相；双环功率阶跃跟踪正常 |
| W5 | P4 + P5 | 全系统 15 s 闭环跑通 |
| W6 | P6 | Fig.4/5/7 初版 |
| W7–W8 | P7 | Table 2 对比 + 参与因子 + 根轨迹 |
| W8 | P8 | Fig.8 初版 |
| W9–W10 | P9（可选）+ P10 | 报告定稿 |

---

## 6. 调试检查表（遇到问题按此排查）

- [ ] dq 变换方向（Park 的幅值不变/功率不变形式，d/q 哪一轴对齐电压）在 VAM、双环和功率计算三处是否一致？
- [ ] P 的正方向是否统一为 AC→DC？
- [ ] VAM 中 ψ_rd 初值是否非零（否则转差 Δω 会除零）？
- [ ] T_e 与 T_L 的数量级是否匹配（是否已标幺化）？
- [ ] κ_ω 项的符号：频率下降时，T_L 的变化方向能否让系统稳定？
- [ ] u_dc 是否始终大于交流线电压峰值（避免过调制）？平均值模型是否加了调制比限幅？
- [ ] 自适应 J 是否设置了下限（J>0），dT/dt 是否经过滤波？
- [ ] 热模型的时间单位（小时或秒）是否统一？
- [ ] 求小信号工作点时，系统是否真的已经进入稳态（各状态导数≈0）？

---

## 7. 原文疑点 / 不一致与建议处理（**复现成败的关键**）

| # | 疑点 | 证据 | 建议处理 |
|---|---|---|---|
| Q1 | **功率外环参考 P* 的来源没有给出** | Fig.3 左侧只画了 P*，正文未说明 | 采用 P3.5 方案 A（功率平衡前馈）复现图形，方案 B 用于讨论 |
| Q2 | **热模型时间尺度不自洽** | 按 M_air·c=1.78e6 J/K，47.5 kW 热缺口 3 s 内只会降温 ≈0.08 °C，原图却是 0.33 °C 且约 1 s 内稳定；R_eq 与示例 `sldemo_househeat` 的数值（单位 h·°C/J）几乎一致，推测作者把以小时为单位的模型放在秒级时间轴上运行 | 15 s 场景用"时间压缩等效"参数，24 h 场景用物理参数（P1 中的两套参数），并在报告中说明 |
| Q3 | **R=2 Ω、L=5 mH 与百 kW 级低压系统矛盾** | ref.[35] 已证实交流侧为 400 V、百 kW 级系统；在此电压下 2 Ω 的线损和 5 mH 的压降（≈334 V）会远超额定值 | 推荐把 Table 1 的 R=2 Ω 理解为 VAM 虚拟电阻 R_s=R_r，滤波电阻取 0.01–0.05 Ω；滤波电感 L 建议按 400 V 系统取 0.5–1 mH（或按标幺等效缩放），小信号 Table 2 复现时仍保留 R_s=R_r=2 Ω、L=5 mH 检验极点 |
| Q4 | κ_ω 项的符号 | 式 (37) 为 +κ_ω(ω_norm−ω_norm,0)，Fig.3 中求和点的符号不清晰 | 在 P3.4 的单元测试中，两种符号都试，选稳定且趋势正确者 |
| Q5 | **VAM 转矩量纲不匹配** | 75 kW/314 rad/s 得 T_L≈239 N·m；而 T_e=0.75·i_q·ψ_rd、ψ_rd=L_m·i_d，要达到同等 T_e 需要 i_d 达数百安培 | VAM 内部统一标幺化；κ_ω=1000、D=5、J=1 作为标幺参数重新微调 |
| Q6 | VESS 功率符号相反 | 式 (10) 下方写"正值=放热"，Fig.8(b) 的说明却写"基线以上=储热（充电）" | 采用 Fig.8(b) 的约定（正值=充热），并在图注中写明 |
| Q7 | 自适应惯量量级 | τ=0.005 时 ΔJ 只有 1e−3 量级，Fig.4(c) 中却是 +0.27/−0.65；且式 (42) 两支系数相同，峰谷值却不对称 | 以 Fig.4(c) 为目标标定 τ_eff；不对称可能来自温度离开/回归速度不同或 J 的限幅 |
| Q8 | 缺 R_s、R_r（即 υ_r）及 ω_c | Table 1 未列 R_s/R_r；ref.[35] 也未给出功率滤波 ω_c 数值 | 取 R_s=R_r=2 Ω（υ_r=5 ms），ω_c 在 70–100 rad/s 区间结合 Table 2 实特征值（−95.11/−83.6/−68.75）标定 |
| Q9 | Fig.4(a) 中 9–12 s 交换功率约 117 kW 而非 125 kW | 读图 | 可能是 ref.[35] 式 (17) 所用的 RL 恒阻抗负荷受电压跌落/抬升影响或功率限幅所致；用恒阻抗负荷模型复现即可解释 |
| Q10 | 小信号式 (48) 与式 (51) 笔误 | ① 式 (48) 中 A_udc_is、A_udc_us 的 q 分量缺 3/2；② 式 (51) 中 D_ω 写成 `[1 0]^T`（ref.[35] 式 22 为行向量 `[1 0]`）；③ ref.[35] 为功率不变 dq，主文献 VAM 为幅值不变 dq | 按式 (47) 推导补回 3/2；D_ω 改回行向量；两篇文献对接时注意 $\sqrt{3/2}$ 换算 |
| Q11 | 结论中频率最低 49.88 Hz，而 Fig.7 纵轴显示 ±1 Hz 级振荡 | 读图 | 以 Fig.5 绿线和结论数值为准，Fig.7 只比较定性趋势 |

> [!TIP]
> 若条件允许，可以给通讯作者（mjli@bit.edu.cn）发邮件索取 Q1、Q3、Q5 的关键信息（P* 的来源、电压等级、VAM 是否标幺化）。这能节省大量试错时间。

---

## 8. 复现结论的表述建议

由于原文有较多参数和细节缺失（见 §7），建议把目标定为 **"定性趋势完全复现 + 关键数值近似复现"**：

- **必须一致**：交换功率台阶跟随负荷变化；有 VESS 时频率恢复到 50 Hz；自适应惯量兼顾超调与上升时间；室温在约束范围内；全部特征值位于左半平面。
- **尽量接近**：49.88 Hz 的频率最低点；J 峰值约 1.27；主导模态约 −3.64±j41.24；VESS 功率约 ±20 kW。
- **说明差异**：所有偏差都要追溯到假设日志中的具体条目。
