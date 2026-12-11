# Multi-probe-Anechoic-Chamber-MPAC-Simulation

**多探头暗室（MPAC）OTA 信道仿真与探头选择研究工程**

一套 MATLAB 代码，三条研究主线：静态 PFS 信道重构引擎 → 动态探头选择的时间平滑（论文核心）→ 定向天线多普勒重构复现。

> 这是本仓库**唯一**的文档。原 5 篇论文长文档、各版本 README 与复现说明、版本变更日志，已全部整合进本文件；原文完整备份见 §8.5。

- 环境：MATLAB R2022a+（Optimization Toolbox 必需；Statistics / Signal 可选）
- 版本控制：不用 Git，采用**项目内快照目录 + 本文件 §8 的变更加日志**
- 规模：`.m` 源码 307 个（含备份快照）；活跃代码约 167 个；文献 24 篇

---

## 0. 快速导航

| 我想…… | 去哪 |
|---|---|
| 复现学位论文图 2-10 ~ 图 2-16 | [`pfs_engine/v5/main.m`](pfs_engine/v5/main.m) |
| 跑论文核心算法、出 Pareto 前沿 | [`dynamic_smooth/run_dynamic_smooth.m`](dynamic_smooth/run_dynamic_smooth.m) |
| 做正确性自检（11 项数学断言） | [`dynamic_smooth/verification/verify_core.m`](dynamic_smooth/verification/verify_core.m) |
| 复现 Xin 2023 的多普勒结论 | [`xin2023_repro/main_reproduce.m`](xin2023_repro/main_reproduce.m) |
| 查文献 PDF | [`ref/papers/`](ref/papers) |
| 查某次改动的关键数值 / 回滚点 | §8.2 表格 |
| 看论文公式与代码的对应关系 | §3.3（静态）、§4.4（动态）、§5.4（多普勒） |
| 知道还差什么才能投稿 | §9 |

---

## 1. 研究背景与术语

### 1.1 OTA 测试与 MPAC

5G 终端/基站使用大规模阵列，性能依赖信道的**空间特性**。有线传导测试无法复现角度信息，因此需要在暗室中合成可控无线信道，即 **OTA（Over-The-Air）测试**。

**MPAC（Multi-Probe Anechoic Chamber）** 在被测设备（DUT）周围布置一圈或多圈**探头天线**，由信道模拟器控制各探头的功率权重，在 DUT 所在**静区（Quiet Zone）**内合成与目标信道统计特性一致的空间环境。

### 1.2 角度功率谱 PAS 与空间相关性

**PAS** 描述功率随来波方向的分布。常用截断拉普拉斯与截断高斯（论文式 2.19~2.21）：

$$
P(\varphi)=\frac{Q_L}{2\pi\sigma}\exp\!\left(-\frac{\sqrt{2}\,|\varphi-\varphi_p|}{\sigma}\right),
\qquad
P(\varphi)=\frac{Q_G}{2\pi\sigma}\exp\!\left(-\frac{(\varphi-\varphi_p)^2}{2\sigma^2}\right)
$$

其中 $\varphi_p$ 为功率中心角、$\sigma$ 为角度扩展（即 ASA/ESA），$Q_L,Q_G$ 为归一化常数。所谓"截断"指 PAS 集中在 $[\varphi_p-\pi,\varphi_p+\pi]$，俯仰取物理范围 $[-90°,90°]$。

**空间相关性**（全向天线、2D，论文式 2.27）：

$$
\rho(d,\varphi_a)=\int_{-\pi}^{\pi} e^{-j\frac{2\pi}{\lambda}d\,\sin(\varphi-\varphi_a)}\,P(\varphi)\,d\varphi
$$

3D 情形把相位差换成矢量点积 $\frac{2\pi}{\lambda}\Delta\mathbf r\cdot\boldsymbol\Omega$，PAS 换成 $P(\theta,\varphi)=P(\theta)P(\varphi)$ 并满足球面归一化 $\int P\cos\theta\,d\theta\,d\varphi=1$（$\cos\theta$ 是立体角雅可比）。

### 1.3 PFS：预衰落合成

**PFS（Prefaded Signal Synthesis）** 在 $Q$ 个探头位置 $\theta_q$ 上分配**实数功率权重** $w_q\ge 0,\ \sum_q w_q=1$，使合成空间相关性逼近目标。与需要逐探头相位控制的平面波合成（PWS）相比，PFS 硬件成本低，是业界主流。

模拟相关性（论文式 2.28）与权重优化（式 2.29）：

$$
\hat\rho(d,\varphi_a)=w^{\top}\Big[e^{-j\frac{2\pi}{\lambda}d\sin(\theta_1-\varphi_a)},\dots,e^{-j\frac{2\pi}{\lambda}d\sin(\theta_Q-\varphi_a)}\Big]^{\top}
$$

$$
\min_{w}\ \|\hat{\boldsymbol\rho}(w)-\boldsymbol\rho\|_2^2
\quad\text{s.t.}\quad \sum_i w_i=1,\ \ 0\le w_i\le 1
$$

这是带等式与边界约束的**凸二次规划**，MATLAB `quadprog`（interior-point-convex）全局最优可解。

### 1.4 动态测试与"时间平滑"问题

真实信道随时间变化，动态 MPAC 把测试时长切成 $T$ 段、逐段重构。现有做法是**逐段独立求解**，导致激活探头集在段间剧烈跳变。而每次换探头都要付出物理代价（开关矩阵继电器动作、建立时间、寿命损耗），这个代价此前**从未被量化建模**。

本文研究空白与定位（5 条空白，论文 §1.4）：

| 空白 | 说明 |
|---|---|
| ① 逐段独立求解，无时间一致性 | 激活集可剧烈跳变 |
| ② 切换代价无量化 | 没有工作计算"换几个探头、换得多勤"的成本 |
| ③ 预测与平滑割裂 | CCI 类方法只做预测，缺平滑约束 |
| ④ 无统一动态基准与指标 | 各论文场景、指标各异 |
| ⑤ 硬件代价未纳入算法 | 开关寿命、切换延迟未建模 |

**定位**：首次把"激活集时间一致性"形式化为**可优化的切换代价**，给出两阶段平滑算法（逐段独立求解 + 单段坐标下降），给出单调收敛、统一 Lipschitz 常数与暖启动近优性理论，并给出"重构误差 vs 切换次数"的 Pareto 权衡。

### 1.5 定向天线带来的多普勒缺陷

PFS 只匹配**空间二阶统计量**（空间相关性），探头被视为无方向性的点源、权重为实数功率。当 DUT 是**定向天线**（波束宽 30°/65°/90°）时，其方向图 $|F(\Omega)|^2$ 会对不同入射角的来波施加不同加权，于是**时间维度（多普勒谱/时间相关）无法被 PFS 正确重构**；波束越窄缺陷越明显，全向（360°）时几乎无差别。这是主线 C 的问题来源（§5）。

### 1.6 术语表

| 术语 | 含义 |
|---|---|
| OTA | Over-The-Air，空口测试 |
| MPAC | Multi-Probe Anechoic Chamber，多探头暗室 |
| DUT | Device Under Test，被测设备 |
| 静区 QZ | Quiet Zone，DUT 所在测试区域 |
| PAS | Power Angular Spectrum，角度功率谱 |
| SC | Spatial Correlation，空间相关性 |
| PFS | Prefaded Signal Synthesis，预衰落合成 |
| PWS | Plane Wave Synthesis，平面波合成 |
| RMS | Root Mean Square，均方根误差 |
| ASA / ESA | 方位角 / 俯仰角角度扩展 |
| 虚拟天线对 | 静区内两个用于评估相关性的位置点 |
| 切换次数 $a_t$ | $a_t=|S_t\setminus S_{t+1}|$（等基数下即物理换探头个数） |

---

## 2. 仓库总览

### 2.1 目录结构

```
MPACsim/
├─ README.md                     ← 本文件（仓库唯一文档）
│
├─ pfs_engine/                   ← 主线 A：静态 PFS 信道重构引擎
│  ├─ v5/                        ← 现行版本（21 个 .m；main.m 一键复现图 2-10~2-16）
│  │  ├─ main.m  config/  src/{channel,geometry,pfs,metrics,utils}/
│  │  ├─ simulations/  plot/  verification/（Python 交叉校验）
│  │  └─ results/{results.mat, figs/（7 张图）}
│  └─ backup/                    ← 历史版本归档（即该项目的备份）
│     ├─ v1/  v2/  v3/  v4/      （共 66 个 .m）
│
├─ dynamic_smooth/               ← 主线 B：动态 MPAC 探头选择的时间平滑（论文核心）
│  ├─ run_dynamic_smooth.m       ← 主入口（三档信道 + β 扫描 + Pareto）
│  ├─ run_sigma_compare.m  run_superiority.m  run_T_trend.m
│  ├─ run_theory_check.m  demo_scale.m
│  ├─ src/（13）  plot/（4）  verification/（1）
│  ├─ results/{results.mat, theory_check.mat, figs/（6 张图）}
│  └─ backup/                    ← V01~V09 快照（8 个目录，见 §8.2）
│
├─ xin2023_repro/                ← 主线 C：Xin 2023 定向天线多普勒重构复现
│  ├─ main_reproduce.m           ← 7 步驱动，产出 12 张图 + Table II
│  ├─ config/  src/{geometry,channel,pfs,optimize,selection,metrics,plot,utils}/
│  ├─ simulations/               ← 单簇调试 + Step2 诊断
│  ├─ results/{results.mat, figs/（12 张图）}
│  └─ backup/V01_20260824_160045/（35 个 .m 的完整快照）
│
└─ ref/                          ← 文献库（独立）
   ├─ papers/                    ← 24 篇 PDF
   └─ notes/                     ← 4 份全文摘录 txt + MPACletters.htm 文献库
```

### 2.2 三条主线的关系

```
                    ┌──────────────────────────────────────────┐
   静态空间重构      │            pfs_engine/v5                 │
   （地基）          │  PAS → A 矩阵 → quadprog 权重 → RMS       │
                    └───────────────┬──────────────────────────┘
                                    │ addpath 复用 5 个函数
                                    │ (getProbeLayout / sampleVirtualPairs /
                                    │  generateClusterSubpaths / buildPFSMatrix /
                                    │  computeWavelength)
                                    ▼
                    ┌──────────────────────────────────────────┐
   时间一致性        │          dynamic_smooth                  │   → 论文（AWPL/会议）
   （论文核心）      │  时不变 A + 逐段 b_t → 平滑选择 + β 扫描  │
                    └──────────────────────────────────────────┘

                    ┌──────────────────────────────────────────┐
   时间维度另一视角   │          xin2023_repro                   │
   （文献复现）      │  射线级加权 + 两步凸优化 → 多普勒/时间相关 │
                    └──────────────────────────────────────────┘
```

三者共享同一套物理约定（3.5 GHz、2D 单环 16 探头、静区 2λ、192 虚拟天线对），但**代码相互独立**：`xin2023_repro` 自带全套实现，只复用接口风格；`dynamic_smooth` 显式 `addpath` 引用 `pfs_engine/v5`（唯一的跨项目依赖，已固定为 7 行路径，见 §7.2）。

### 2.3 规模与约定

| 项目 | 活跃 `.m` | 备份快照 | 产物 |
|---|---:|---|---|
| `pfs_engine/v5` | 21 | v1~v4（66 个 .m） | 7 张图 + `results.mat` |
| `dynamic_smooth` | 24 | V01~V09（8 目录） | 6 张图 + 2 个 `.mat` |
| `xin2023_repro` | 35 | V01（35 个 .m） | 12 张图 + `results.mat` |

命名约定：备份目录统一 `Vxx_yyyymmdd_hhmmss`；结果图统一 `fig*.png`；每个入口脚本用 `mfilename('fullpath')` 自定位，**不依赖启动脚本**。

---

## 3. 主线 A：`pfs_engine`（静态 PFS 引擎）

### 3.1 复现对象

汪占源《5G OTA 性能测试关键技术研究》第 **2.2.1 节**全部图片（式 2.25~2.34，**图 2-10 ~ 图 2-16**）。

### 3.2 模块分层

| 层 | 目录 | 职责 |
|---|---|---|
| 配置 | `config/` | `setupConfig.m` 集中所有参数 |
| 信道 | `src/channel/` | `generateClusterSubpaths.m`（单簇等功率确定性子径）、`getCDLchannel.m`（TR 38.901 CDL-A~E 工具） |
| 几何 | `src/geometry/` | `getProbeLayout.m`（16 单环 / 16_3R / P1~P4）、`sampleVirtualPairs.m`（静区虚拟天线对，方案 B 确定性网格） |
| 核心 | `src/pfs/` | `buildPFSMatrix.m`（字典 $A$ 与目标 $\rho$）、`optimizePFSWeights.m`（quadprog）、`compute2DCorrelationMap.m`、`computeAngleCorrelationSurfaces.m` |
| 指标 | `src/metrics/` | `computeRMS.m`（式 2.30 / 2.34） |
| 工具 | `src/utils/` | 波长、角度换算 |
| 驱动 | `simulations/` | 四张图的复现脚本 + `runSection221All.m` 主控 |
| 绘图 | `plot/` | 六联图、三维曲面、仰角曲线 |
| 校验 | `verification/` | Python 参考实现（`pfs_reference.py`、`verify_figures.py`、`verify_fig2_11.py`） |

### 3.3 公式 ↔ 函数对照

| 论文公式 | 内容 | 实现 |
|---|---|---|
| (2.27) | 2D 目标相关性 | `buildPFSMatrix` 2D 分支 |
| (2.28) | 2D 模拟相关性（$A$ 矩阵） | `buildPFSMatrix` 2D 分支 |
| (2.31) | 3D 目标相关性 | `buildPFSMatrix` 3D 分支 |
| (2.32) | 3D 模拟相关性（$A$ 矩阵） | `buildPFSMatrix` 3D 分支 |
| (2.29)/(2.33) | 权重优化 | `optimizePFSWeights`（quadprog） |
| (2.30)/(2.34) | RMS | `computeRMS` |
| (2.19)~(2.24) | PAS 模型 | `generateClusterSubpaths`（分位点采样） |
| 表 2-2 | 探头布局 P1~P4 | `getProbeLayout` |
| 图 2-10 | 2D 相关性映射 | `compute2DCorrelationMap` + `plotSixPanelMaps` |
| 图 2-12~16 | 3D 角度域曲面 | `computeAngleCorrelationSurfaces` + `plotCorrelationSurfaces` |
| 图 2-11 | 仰角扫描 | `fig2_11_RingElevationSweep` + `plotRingElevationSweep` |

### 3.4 复现参数与数值对标

**公共设置**

| 项 | 取值 |
|---|---|
| 载波 | 3.5 GHz |
| 静区（2D） | 圆盘半径 $2\lambda$，确定性网格 **192** 对 |
| 静区（3D） | 球半径 $0.8\lambda$，约 **1750** 对；图 2-11 用椭球 $0.8\lambda\times0.8\lambda\times0.9\lambda$ |
| 静区采样 | 方案 B：参考天线固定中心，第二根在 `nShells=4` 个半径壳层按等立体角遍历（完全确定性、无随机种子） |
| 信道 | 单簇等功率确定性子径，角度取 PAS 等概率分位点 $F^{-1}\!\big(\tfrac{m-0.5}{M}\big)$；2D 20 条，3D $10\times2$ |
| 权重 | `quadprog`，$\sum w_i=1,\ 0\le w_i\le1$ |
| 3D 曲面间距 | $d=0.5\lambda$（论文未披露，按色标范围校准） |

**数值对标**（Python 参考实现，确定性网格下 MATLAB 与 Python 一致）

| 场景 | 论文 RMS | 本工程 | 偏差 |
|---|---:|---:|---:|
| 图 2-10 2D 拉普拉斯 | 0.0589 | 0.0524 | −11.0% |
| 图 2-10 2D 高斯 | 0.0362 | 0.0210 | −42.1% |
| 图 2-12 3D 信道Ⅰ（拉普拉斯） | 0.0434 | 0.0176 | −59.4% |
| 图 2-12 3D 信道Ⅱ（高斯） | 0.1817 | 0.1228 | −32.4% |
| 图 2-13~16 P1 / P2 | 0.0087 / 0.0082 | 0.0026 / 0.0025 | −70% 量级 |
| 图 2-13~16 P3 | 0.0175 | 0.0334 | **+90.6%** |
| 图 2-13~16 P4 | 0.0077 | 0.0010 | −87.3% |
| 图 2-11 仰角扫描 | 低值区约 30° | 信道Ⅰ 30°~35°，信道Ⅱ 20° | 趋势一致 |

**偏差归因**（必须在论文中如实说明）：子径离散化（20 条尖峰 vs 连续 PAS）、论文未披露的子径/静区细节、P3 探头角域覆盖对离散尖峰不友好（故偏高）、P4 密集中环对离散目标更有效（故偏低）。**结论可用的部分是趋势与排序，不是绝对数值**。

### 3.5 版本演进（v1 → v5）

| 版本 | 状态 | 相对上一版的实质改动 |
|---|---|---|
| v1 | 归档 `backup/v1` | 用户提供的原始 V2（CDL + PFS 原型：`getCDLchannel`、`optimizePFSWeights`、16_3R 布局） |
| v2 | 归档 `backup/v2` | 静区优化：PFS 改为针对静区（方案 B 思路） |
| v3 | 归档 `backup/v3` | 静区改为确定性等面积网格采样；按论文 2.2.1 重构；新增 PSP 指标 |
| v4 | 归档 `backup/v4` | 图 2-10~2-16 全量复现；3D 角度域曲面；曲面纵轴 LaTeX 标签修复；Python 交叉校验 |
| **v5** | **现行** | 信道由"连续 PAS 数值积分"改为"单簇等功率确定性子径"；`sampleVirtualPairs` 确定性网格默认；静区半径按对标校准（2D 2λ / 3D 0.8λ） |

> 原 v6 已删除：其 `.m` 与 v5 **逐字节相同**，仅多出文献 PDF 与一次复跑结果（文献已抽入 `ref/`）。

### 3.6 运行

```matlab
cd pfs_engine/v5
main            % 依次复现图 2-10 / 2-11 / 2-12 / 2-13~2-16
```

输出：控制台数值对标表；`results/figs/fig2_10_*.png` … `fig2_16_*.png`；`results/results.mat`。
Python 交叉校验：`python verification/verify_figures.py`（仅需 numpy）。

---

## 4. 主线 B：`dynamic_smooth`（论文核心）

### 4.1 问题形式化

**建模记号**：探头总数 $P$、静区虚拟天线对数 $M$、分段数 $T$、每段活跃预算 $K$、$S_t\subseteq[P]$ 为第 $t$ 段激活集（等基数 $|S_t|=K$）、$A\in\mathbb C^{M\times P}$ 字典、$b_t\in\mathbb C^M$ 第 $t$ 段目标相关向量、$w_t\succeq0$ 权重、$a_t=|S_t\setminus S_{t+1}|$ 切换次数、$B=\max_t\|b_t\|_2$。

**关键澄清（必须在论文建模处显式写出）**：字典元素 $A_{mq}=e^{jk\Delta\mathbf r_m\cdot\mathbf u_q}$ 只依赖探头位置与静区天线对位置差，二者都是暗室硬件与采样结果，**不随时间变化**：

$$A_t\equiv A,\qquad \forall t$$

动态性全部来自目标向量 $b_t$。这是后文 Lipschitz 常数与 $S$ 无关的根本原因。

**逐段误差可分离**：$\varepsilon_t(S)=\min_{w\succeq0}\|A_Sw-b_t\|_2^2$，只依赖本段 $S_t$，故 $E=\sum_t\varepsilon_t$ 逐段可分离；唯一耦合各段的是切换代价 $C$。这决定了"坐标下降"是天然结构。

**联合目标**：

$$
F(\{S_t\})=\underbrace{\sum_{t=1}^{T}\varepsilon_t(S_t)}_{E}
+\beta\underbrace{\sum_{t=1}^{T-1}\phi(a_t)}_{C},
\qquad \phi(0)=0,\ \phi\ \text{严格递增}
$$

$\beta$ 是"精度 ↔ 切换"的权衡系数；$\beta=0$ 退化为逐段独立求解。

### 4.2 引理 1（Jaccard ↔ 切换次数）

设 $|S_t|=|S_{t+1}|=K$，则

$$
J(S_t,S_{t+1})=\frac{K-a_t}{K+a_t},\qquad 1-J=\frac{2a_t}{K+a_t}
$$

映射 $a\mapsto 1-J=\frac{2a}{K+a}$ 在 $[0,K]$ 上严格递增（导数 $\frac{2K}{(K+a)^2}>0$），把 $[0,K]$ 双射到 $[0,1]$，故"最小化 $1-J$"与"最小化切换数"在极小元集合意义下等价。**这是换算关系，不是核心理论贡献。**

### 4.3 广义切换代价族 $\phi(a)$ 与设计准则

| 代价 | $\phi(a)$ | 边际成本 $\phi(a)-\phi(a-1)$ | 形状 |
|---|---|---|---|
| 线性（物理忠实） | $a$ | $1$（常数） | 线性 |
| Jaccard（归一化） | $\frac{2a}{K+a}$ | $\frac{2K}{(K+a-1)(K+a)}$（随 $a$ 递减） | 凹 / 饱和 |

**设计洞见**：开关矩阵的物理代价（每次切换 = 继电器动作 + 固定建立时间）关于切换次数是**线性**的；而 Jaccard 的边际代价递减（凹），对"已经切了很多次后再加一次"惩罚过轻，与物理事实相悖。因此：

> **优化用线性切换计数** $\phi(a)=a$；**Jaccard 仅作归一化一致性度量** $\bar J=\frac{1}{T-1}\sum_t J(S_t,S_{t+1})$ 用于**报告**。

代码中 `phiCost.m` 支持 `'linear'` / `'jaccard'` 两种可插拔实现，默认 `linear`。

### 4.4 算法：单段坐标下降 + 对齐翻转

**为什么原方案"一对一互换"不成立**：对相邻段做 $p\in S_t\setminus S_{t+1}$、$q\in S_{t+1}\setminus S_t$ 的互换，只是交换两个独占探头的归属，$|S_t\setminus S_{t+1}|$ 不变 → $C$ 在平滑阶段是**全局不变量**，切换次数根本降不下来。

**正确的原子操作**：单段翻转 $p\to r$（$p\in S_t,\ r\notin S_t$），保持 $|S_t'|=K$，只影响 $\varepsilon_t$ 与两个相邻切换项：

$$
S_t'=(S_t\setminus\{p\})\cup\{r\}
$$

切换计数增量用精确的指示函数公式（**必须同时更新两侧，否则单调性被破坏**）：

$$
\Delta a_{t-1}=\mathbf 1[p\in S_{t-1}]-\mathbf 1[r\in S_{t-1}],\qquad
\Delta a_t=\mathbf 1[p\in S_{t+1}]-\mathbf 1[r\in S_{t+1}]
$$

**翻转类型总表**（$\alpha=\mathbf1[p\in S_{t-1}],\ \alpha'=\mathbf1[r\in S_{t-1}],\ \beta=\mathbf1[p\in S_{t+1}],\ \beta'=\mathbf1[r\in S_{t+1}]$）：

| 情形 | 条件 | $\Delta a_{t-1}$ | $\Delta a_t$ | 净切换变化 |
|---|---|---|---|---|
| 对齐 | $p$ 独占、$r$ 共享 | $-1$ | $-1$ | $-2$ |
| 半对齐 | 一侧改善一侧恶化 | $\pm1$ | $\mp1$ | $0$ |
| 中性 | $p,r$ 归属相同 | $0$ | $0$ | $0$ |
| 反对齐 | $p$ 共享、$r$ 独占 | $+1$ | $+1$ | $+2$ |

**接受准则**：$\Delta F=\Delta E+\beta\,\Delta C<0$。对齐翻转时 $\phi$ 递增 $\Rightarrow\Delta C<0$ 严格成立，因此切换次数**确实可被降低**（这正是修正原方案的关键）。

```text
算法 1：动态 MPAC 探头选择时间平滑
输入: A（时不变）, b[1..T], 预算 K, 代价 φ, 权衡系数 β
输出: 选择轨迹 {S_t}, 权重 {w_t}, F, 指标 (E, C, J̄, N̄_sw)

1. 初始化（逐段独立）
   for t = 1..T: (S_t, w_t) ← Solve(A, b_t, K);  ε_t ← ‖A_{S_t} w_t − b_t‖²
   for t = 1..T-1: a_t ← |S_t \ S_{t+1}|

2. 坐标下降
   repeat
     improved ← false
     for t = 1..T:
       for p ∈ S_t, r ∉ S_t:                      # K(P−K) 个候选
         S_t' ← (S_t \ {p}) ∪ {r}
         ε_t' ← min_{w≥0} ‖A_{S_t'} w − b_t‖²     # 一次 NNLS
         Δa_{t-1} ← 1[p∈S_{t-1}] − 1[r∈S_{t-1}]   # t=1 省略
         Δa_t     ← 1[p∈S_{t+1}] − 1[r∈S_{t+1}]   # t=T 省略
         ΔC ← φ(a_{t-1}+Δa_{t-1}) + φ(a_t+Δa_t) − φ(a_{t-1}) − φ(a_t)
         if (ε_t' − ε_t) + β·ΔC < 0:
             S_t ← S_t'; ε_t ← ε_t'; a_{t-1} += Δa_{t-1}; a_t += Δa_t
             improved ← true
   until not improved

3. 后处理：对最终 {S_t} 重解各段权重（NNLS）
4. return {S_t}, {w_t}, F, 指标
```

**实现层的两个扩展**（超出论文伪代码，写在代码注释里）：

1. **采纳邻居集**移动：整段 $S_t$ 直接换成 $S_{t-1}$ 或 $S_{t+1}$，用同一 $\Delta F<0$ 准则判定。这是"非单翻转"的宏观移动，高 $\beta$ 时被接受，用于向"零切换/一致解"靠拢，从而撑出完整权衡曲线。
2. **双初始化 β 扫描**：每个 $\beta$ 分别从"独立初值"和"一致解初值"各跑一次，两点合并求 Pareto 前沿。经验上**低切换端来自一致解分支、高精度端来自独立分支**。

### 4.5 理论结果

**定理 1（单调下降与收敛）**：每次接受的翻转 $\Delta F<0$，$F\ge0$ 有下界，故有限步收敛到翻转邻域内的局部最优，且

$$
F(\{S_t^*\})\le F(\{S_t^{(0)}\})=F_{\mathrm{ind}}
$$

即联合目标意义下**不差于独立初值**。这是收敛性保证，**不是误差上界**。

**定理 2（统一 Lipschitz 常数）**：对任意固定 $S$，$\varepsilon_t(S)=\mathrm{dist}(b_t,C_S)^2$（$C_S$ 为凸锥），用"到闭凸集距离 1-Lipschitz + 平方差分解"得

$$
\big|\varepsilon_S(b)-\varepsilon_S(b')\big|\le\big(\|b\|+\|b'\|\big)\|b-b'\|\le 2B\|b-b'\|
$$

常数与 $S$ **无关**（原稿"与 $A_S$ 最小奇异值有关"是权重灵敏度的量，不是误差值函数的常数）。

**推论（暖启动近优性）**：若 $\|b_{t+1}-b_t\|\le\delta$ 且 $S_t$ 最优，则把 $S_t$ 直接用于段 $t+1$（零切换）的次优性

$$
\varepsilon_{t+1}(S_t)-\varepsilon_{t+1}^*\le 4B\delta
$$

三段拼接：$2B\delta+0+2B\delta$。含义：信道变化越小，零切换暖启动的精度损失越小（$O(\delta)$、显式常数 $4B$）——定量支撑"缓变信道下平滑几乎免费"。

**数值验证**（`run_theory_check.m`，slow σ=8 场景）：$B=11.93$；Lipschitz 实际最大 $|\Delta\varepsilon|/\text{界}=0.443$（界 $2B$ 对应 0.538，余量 2~2.5×）；$4B\delta$ 界在最坏情况下的实际次优性仅为其 **1/30 左右**（暖启动损失极小）；$\beta=0$ 与独立解一致（$E=285.1358$ vs $285.1358$）。

### 4.6 代码结构与数据流

```
setupDynamicConfig ──► specToParams ──► dynamicScenarioGen
（参数/信道档位）      （规格→参数）      （A 时不变；b_t 逐段由簇中心漂移决定）
                                              │
              ┌───────────────────────────────┴──────────────────────┐
      segmentIndependentSolve                        baselineFixedSet / baselineFullNNLS
      （阶段一：逐段 NNLS）                            （零切换端点 / 精度上界）
              │
      dynamicSelectionSmooth  ◄── β 双初始化扫描（独立初值 / 一致解初值）
      （阶段二：单段坐标下降 + 对齐翻转 + 采纳邻居集）
              │
      computeSwitchingMetrics ──► analyzeScenario
                                   （β* = E₀/C₀ 标定、Pareto 前沿、优越性度量）
                                              │
                              plot{ParetoOverlay, SelectionTrajectory, Convergence}
```

| 文件 | 作用 |
|---|---|
| `src/setupDynamicConfig.m` | 统一配置（唯一改参数的地方） |
| `src/specToParams.m` | 信道档位规格 → 生成器参数 |
| `src/dynamicScenarioGen.m` | 生成时不变 $A$ 与逐段 $b_t$（复用 v5 的 5 个函数） |
| `src/segmentIndependentSolve.m` | 阶段一逐段求解（薄封装） |
| `src/dynamicSelectionSmooth.m` | **核心算法**（阶段二，含邻居集移动） |
| `src/nnlsWeight.m` / `src/phiCost.m` | 非负最小二乘 / 切换代价族 |
| `src/baselineFixedSet.m` / `baselineFullNNLS.m` | 两个基线端点 |
| `src/computeSwitchingMetrics.m` | $\bar J$、$\overline{N_{sw}}$、平均/最坏 RMS、$E$、$C$、$F$ |
| `src/analyzeScenario.m` | 单场景完整分析（基线 + β 扫描 + 前沿 + 优越性） |
| `src/theoryCheckConstants.m` | 定理 2 / 推论常数的数值验证 |
| `verification/verify_core.m` | 11 项数学断言（可单独运行） |

### 4.7 关键参数

| 参数 | 值 | 说明 |
|---|---|---|
| $P$ | 16 | 2D 单环探头（`build2DRingLayout` 可扩到 48） |
| $K$ | 6 | 每段活跃预算（主实验）；规模演示 $K=12$ |
| $T$ | 20 | 分段数（演示 $T=10$） |
| $M$ | 192 | 静区虚拟天线对（圆盘 2λ，`nShells=4, nElRings=12, nPhi0=48`） |
| $f_c$ | 3.5 GHz | 载波 |
| 子径 | 20 | 方位向（`laplacian`，$\sigma=8°$ 默认） |
| $\beta$ 集 | $\{0,\frac18,\frac14,\frac12,1,2,4,8,16\}\times\beta^*$ | $\beta^*=E_0/C_0$ |
| $\phi$ | `linear` | 物理忠实；`jaccard` 仅报告 |
| 信道档位 | `slow100` / `slow300` / `violent500` / `freq5` | 扫程 100°/300°/500°（线性漂移）、5 周期三角振荡（峰值 90°） |
| 随机种子 | 2026 | 确定性可复现 |

### 4.8 实验结果（主演示，`results.mat` / `results/figs/`）

**三档信道的权衡幅度**

| 信道档 | 特征 | 平滑带来的免费降切换 | 相对固定集的精度优势 |
|---|---|---:|---:|
| `slow100` | 缓变（扫 100°），对照组 | ~23% | 小 |
| `violent500` | 剧烈（扫 500°） | **64.9%** | **0.289** |
| `freq5` | 频繁（5 周期三角） | **78%** | 精度代价 $\le 4\times10^{-4}$ |

**基线端点（V02 场景，σ=8 / 扫程 300°）**：全探头 RMS 0.2531；固定集（零切换）RMS 0.6054；独立求解切换 3.32、RMS 0.2532；本文方法（β*）切换 1.47、RMS 0.2535 → **切换 −56%、精度几乎不变，且远优于固定集**。

**敏感性**

- **簇宽 σ**（`run_sigma_compare`）：σ=8 切换最多、优势最大（降 65%、超固定集 0.29）；σ=32 切换少、优势趋近 0 → **优越性在窄簇最明显**。
- **信道暴力度**（`run_superiority`）：扫程 100°→500°，降幅与超固定集优势由 0.0005 升到 0.305；周期 1→5，降幅 6%→78% 且精度代价 $<4\times10^{-4}$ → **信道越剧烈/频繁，算法越有优势**。
- **规模**（`demo_scale`）：$P=48,K=12,T=10$ 时独立切换 6.78 → 本文 3.56，RMS 0.00037（注：此档目标可近完美重建，$\beta^*\to0$ 退化，权衡失义）。
- **切片数 T**（`run_T_trend`）：T 增大 → 前沿更"平/更免费"，低切换端 RMS 更贴近独立解 → 证实定理 2，且说明"停在某切换数而 RMS 不变"不是 T 太小的假象。

**核心结论（诚实版）**：PFS 对探头集不匹配**鲁棒**（权重自适应），因此降切换在多数缓变/中等场景下是"便宜"的；真正陡峭的权衡区出现在 `violent500` 这类剧烈信道的低切换端。理论（定理 2 / 推论 $4B\delta$）与实验一致：平滑的代价随信道变化率 $O(\delta)$ 增长。

### 4.9 复杂度与已知边界

复杂度：初始化 $O(T\,C_{\text{solve}})$；每轮 $T\,K(P-K)$ 次 NNLS，总计 $O\big(T C_{\text{solve}}+R\,T\,K(P-K)\,C_{\text{nnls}}\big)$，$R$（轮数）通常很小。加速手段：优先评估对齐/半对齐候选、$r$ 取自角度邻域候选池。

**三条必须在论文中声明的边界**：

1. **邻居不相交时无对齐翻转**：若 $S_{t-1}\cap S_{t+1}=\emptyset$，单段翻转无法降切换（局部搜索固有停滞）。但定理 2 保证缓变信道下邻居重叠，故此时"本就该切换"，不是 bug。
2. **$\Delta C$ 必须同时更新 $a_{t-1}$ 与 $a_t$**：只更新单侧会破坏单调性（代码用指示函数公式，并有 `a_tracked` vs `a_true` 断言）。
3. **$A$ 时不变**是定理 2 常数与 $S$ 无关的前提，须在建模处显式写出。

### 4.10 运行入口与产物

```matlab
cd dynamic_smooth
run_dynamic_smooth    % 主演示：三档信道 + β 扫描 + 前沿 + 优越性（先跑 verify_core 自检）
run_sigma_compare     % 簇宽 σ 扫描 → fig_sigma_compare.png
run_superiority        % 暴力度趋势 → fig_superiority.png
run_T_trend            % 切片数 T 趋势 → fig_trend_T.png
run_theory_check       % 定理常数数值验证 → theory_check.mat
demo_scale             % P=48 规模演示
verify_core            % 单独跑 11 项自检（输出 PASS/FAIL）
```

产物：`results/figs/{fig1_pareto, fig2_traj_violent, fig3_conv_violent, fig_sigma_compare, fig_superiority, fig_trend_T}.png`、`results/results.mat`、`results/theory_check.mat`。

---

## 5. 主线 C：`xin2023_repro`（多普勒重构复现）

### 5.1 被复现论文

> L. Xin, Y. Li, C.-X. Wang, J. Huang, R. Zhang, **"Improvement on Doppler Reconstruction in Multiprobe OTA Setups for Directional-Antenna Devices,"** *IEEE Trans. Veh. Technol.*, vol. 72, no. 12, pp. 15142–15152, Dec. 2023. DOI: 10.1109/TVT.2023.3299257
> （PDF：[`ref/papers/Xin 等 - 2023 - Improvement on Doppler Reconstruction in Multiprobe OTA Setups for Directional-Antenna Devices.pdf`](ref/papers)）

**一句话目标**：常规 PFS 在定向天线 DUT 场景下无法正确重构多普勒/时间相关；作者提出**射影子集加权**改进模型，用**两步凸优化**在**不损失空间相关精度**的前提下提升时间相关精度。

### 5.2 PFS 的多普勒缺陷（定性）

PFS 的探头是**无方向性点源**、权重是**实数功率**，优化目标只含空间相关 $\rho(\Delta r)$。虽然空间相关的傅里叶变换对应 PAS，但**时间相关是另一个维度**：同一 PAS 在不同 DUT 方向图 $|F(\Omega)|^2$ 下会给出不同的多普勒谱。PFS 无法表达"方向图对来波角的加权"，所以：

- 波束越窄（30°），缺陷越明显；90° 时减弱；360° 全向时几乎无差别；
- PFS 的时间相关 RMSE 不随簇角/波束宽度自适应 —— 这正是论文指出的缺陷。

### 5.3 改进模型与两步凸优化

改进思路：不再只用 $Q$ 个探头的功率权重，而是对**每条射线**赋权 $G$，即射影子集加权（式 (4)(5)(11)）：

- Step 1（式 13）：求探头功率权重 $w$，凸 QP：$\min_w\|R-\hat R^{\text{PFS}}(w)\|_F^2$ s.t. $\sum w=1,0\le w\le1$（`quadprog`）
- Step 2（式 14）：求射影子集权重 $G$，凸 QP：$\min_G\|R_u-\hat R_u^{\text{ota}}(G)\|^2$ s.t. $G\xi=\eta,\ G\ge0$（`lsqlin`）
- 关键约束（Constraint 1）：$\sum_m \alpha_{k,m}Q_m/Q=1$（$\forall k$）—— 保证**空间相关不被破坏**

### 5.4 公式 ↔ 函数对照

| 论文 | 意义 | 实现 |
|---|---|---|
| Eq.(2) | 目标 GBSM 信道 | `generateClusterRays`（AoA/EoA/Doppler/方向矢量） |
| Eq.(4)(5) | 改进模型（射影子集加权） | `getRayPartition` + `buildTemporalDictionary` |
| Eq.(6) | 目标空间协方差 $R$ | `buildTargetSpatialCov` |
| Eq.(7) | PFS 空间协方差 $\hat R^{\text{PFS}}(w)$ | `buildProbeSpatialBasis` |
| Eq.(9) | 目标时间协方差 $R_u(\Delta t)$ | `computeTargetTemporalCov` |
| Eq.(10) | PFS 时间协方差 $\hat R_u^{\text{PFS}}(\Delta t)$ | `computePFSTemporalCov` |
| Eq.(11) | 改进时间协方差 $\hat R_u^{\text{ota}}(\Delta t;G)$ | `computeImprovedTemporalCov` |
| Eq.(13) | Step1 探头功率权重 $w$ | `solveSpatialWeights`（quadprog） |
| Eq.(14) | Step2 射影子集权重 $G$ | `buildTemporalDictionary` + `solveRayWeights`（lsqlin） |
| Eq.(15) | 时间相关 RMSE | `computeTemporalRMSE` |
| Constraint 1 | $\sum_m\alpha_{k,m}Q_m/Q=1$ | `buildTemporalDictionary` 的 `Aeq/g=b` |

### 5.5 复现结论对照（8 条全部一致）

| 复现结论 | 论文 | 一致 |
|---|---|---|
| PFS 时间相关 RMSE 不随簇角/波束宽度自适应（缺陷） | 同 | ✅ |
| 波束越窄（30°）缺陷越明显，90° 越小 | 同 | ✅ |
| M=Q 优于 M=K 优于 PFS | 同 | ✅ |
| 全向 360° 三种方法 RMSE 很小但非 0 | 同（≈1.4e-4~6.3e-3） | ✅ |
| Doppler 频谱（Fig.3）目标随入射角方向图衰减、PFS 均匀 | 同 | ✅ |
| 空间相关 RMSE 随探头数增加而下降（Fig.12） | 同 | ✅ |
| 时间相关 RMSE 几乎不随簇内射线数变化（Fig.13） | 同 | ✅ |
| Doppler PSD：PFS 谱形偏差，改进法更贴近目标（Fig.11） | 同 | ✅ |

**Table II 示例**（cluster #3，30° 波束）：PFS **0.248** > M=K **0.223** > M=Q **0.039**；全向 360° 三者均 ≈0.002~0.004（非零）。

### 5.6 建模假设与归一化约定（摘要）

1. **坐标与速度**：DUT 面板在原点、波束指向 +X；方向 $\Omega=(\varphi,\theta)$，$\hat\Omega=[\cos\theta\cos\varphi,\cos\theta\sin\varphi,\sin\theta]$；速度 $\hat v=[0,1,0]$。
2. **逐射线多普勒**：$\nu_q=f_m(\hat\Omega_q\cdot\hat v)=f_m\cos\theta_q\sin\varphi_q$（替换早期工程里 $f_d\cos(2\pi\,\text{rand})$ 的各向同性简写），$f_m=v/\lambda$。
3. **DUT 方向图**：3GPP TR 38.901 标准元素方向图（论文明确指定），对所有波束宽用同一公式 $A(\varphi,\theta)=-\min(12(\varphi/BW)^2,30)-\min(12(\theta/BW)^2,30)$，$|F|^2=10^{A/10}$；垂直极化、各阵元相同。
4. **6 个 CDL-B 高功率簇**：簇中心角取论文给定值，相对功率按 CDL-B 归一化，ASA=10°、ESA=3°，每簇 $Q=20$ 条射线；子径偏移严格用 TR 38.901 表 7.5-3。
5. **分层归一化**：显示（Fig.7-10/11）用每条曲线自身 $R(0)=1$；优化/评估（Step2、Eq.15、Table II、Fig.12-13）用**目标 DC 参考**归一化，保留方向图引起的功率失配 → 使 M=Q **天然非零**、无需岭正则。
6. **时间采样**：$N=100$，$T_s=1/(8f_m)$，使相关在窗口内快速衰减并出现"拍频波浪"（与论文 Fig.7-10 一致）。

### 5.7 运行与产物

```matlab
cd xin2023_repro
main_reproduce            % 7 步：选探头 → Fig.5 → Fig.6 → Table II + Fig.7-10 → Fig.3 → Fig.11 → Fig.12/13
% 单簇调试：simulations/test_pipeline.m      Step2 诊断：simulations/diag_step2.m
```

产物：`results/figs/` 下 12 张图（`fig5_RxPatterns`、`fig6_PASProbes`、`fig3_DopplerSpectrum_*`、`figTemporalCorr_Cluster1..6`、`fig11_DopplerPSD_*`、`fig12_RMSE_vs_probes`、`fig13_RMSE_vs_rays`）+ `results/results.mat` + 终端 Table II。

### 5.8 已知局限

- **数值非逐位一致**：论文未给方向图精确函数、射线随机相位实现、探头选择细节、PSD 归一化约定，故 Table II 具体值、Fig.11 的 PSD RMSE dB、Fig.12/13 绝对 dB 均不同；**相对排序与趋势可靠**。
- **M=Q 对射线数更敏感**：本工程每射线单独加权，Q 增大精度更高；论文改进法随射线数基本不变（可能用固定子集数）。
- **空间重构误差偏大**：8 个全局探头重构单簇（窄波束）空间协方差误差约 0.3~0.5，属 8 探头 + 窄波束固有限制。
- **探头选择为简化多选一**：候选网格与非负最小二乘打分，与论文 [7] 精确多选一可能不同。
- **Fig.3 频率轴约定**：减去簇平均多普勒并归一化到最大中心频移，峰关于 $\nu=0$ 对称、落在 $[-1,1]$。

---

## 6. 文献库 `ref/`

### 6.1 目录

```
ref/
├─ papers/   24 篇 PDF（原文文件名保留）
└─ notes/    fan2013.txt / fourier.txt / li2019.txt / thesis_extract.txt（全文摘录）
             MPACletters.htm（Zotero 导出的 22 条文献库）
```

### 6.2 分类索引

| 类别 | 文献 | 与本工程的关系 |
|---|---|---|
| **学位论文** | 汪占源《5G OTA 性能测试关键技术研究》（+ legacyV3 早期版） | **主线 A 的直接复现对象**（2.2.1 节） |
| | 孙浩《基于预衰落合成法的高效信道重构算法研究》 | PFS 算法与探头选择基础 |
| | 王珩《Massive MIMO 通信设备空口测试关键技术研究》 | 动态 OTA / 平面波合成背景 |
| **综述与系统** | Rumney 2012（MIMO OTA R&D）；Fan 2018（mmWave 波束可控设备 OTA）；Kyösti 2016（大规模 MIMO 装置尺寸） | 背景与系统设计约束 |
| **PFS 与空间相关** | Fan 2013（TAP，PFS 空间特性仿真）；Fourier Analysis of PFS；Li 2019（LAWP，角谱相似度加权）；Sun 2026（TAP，任意条件下的精度提升）；Zeng 2026（ISEMC，OASC-UPA 解析解）；Zhao 2025（LAWP，Jacobi–Anger 闭式） | 主线 A 的方法依据；权重优化与解析加速 |
| **探头选择 / 稀疏化** | Wang 2020（LAWP，模因算法选择）；Wang 2020（5G 大规模 MIMO 基站选择）；Zhao 2024（分段动态 MPAC 的采样点与探头数） | 阶段一 `Solve(·)` 的候选求解器 |
| **动态 / 时域** | Jiang 2021（LAWP，时域非平稳仿真）；Jiang 2025（TAP，时域聚类动态仿真）；Xin 2025（TVT，联合空间指标 + 快速权重）；Zhao 2024 | 主线 B 的竞品与场景参照 |
| **定向天线 / 多普勒** | **Xin 2023（TVT）** | **主线 C 的被复现论文** |
| **前沿方法** | Wei 2026（增强球面矢量波）；Wang 2026（多测试区合成）；Wang 2026（AI 波束管理 OTA）；Xue 2025（反射面辅助 OTA） | 后续可拓展方向 |

> `notes/` 的四份 txt 是重点文献的全文文本提取（便于全文检索），`MPACletters.htm` 是 Zotero 导出的带分类的文献库。

---

## 7. 环境与运行

### 7.1 依赖

| 项目 | 必需 | 可选 |
|---|---|---|
| `pfs_engine/v5` | MATLAB R2022a+、**Optimization Toolbox**（`quadprog`） | Python + numpy（交叉校验） |
| `dynamic_smooth` | 同上 | — |
| `xin2023_repro` | MATLAB R2022a+、**Optimization Toolbox**（`quadprog`/`lsqlin`）、**Statistics & ML Toolbox**（`norminv`） | Signal Processing（`fftshift`） |

### 7.2 运行方式（**无统一引导脚本**）

三条主线**各自独立**运行：每个入口脚本用 `mfilename('fullpath')` 自定位并自行 `addpath`，无需在仓库根目录初始化路径。

```matlab
% 主线 A
cd pfs_engine/v5;        main
% 主线 B（可选先自检）
cd dynamic_smooth;       verify_core;  run_dynamic_smooth
% 主线 C
cd xin2023_repro;        main_reproduce
```

唯一的跨项目依赖：`dynamic_smooth` 的 7 个入口/自检文件里各有一行

```matlab
v5 = fullfile(fileparts(here), 'pfs_engine', 'v5');
```

若移动目录，只需改这 7 行（`run_dynamic_smooth.m`、`run_sigma_compare.m`、`run_superiority.m`、`run_T_trend.m`、`run_theory_check.m`、`demo_scale.m`、`verification/verify_core.m`）。

> **MATLAB 路径缓存提醒**：目录结构变动后，若 IDE 里仍挂着旧路径，执行 `restoredefaultpath; rehash toolboxcache`（或用 `clear all`）后重跑。

### 7.3 产物清单

| 项目 | 图 | 数值 |
|---|---|---|
| `pfs_engine/v5/results/` | 7 张（图 2-10~2-16） | `results.mat` |
| `dynamic_smooth/results/` | 6 张（Pareto / 轨迹 / 收敛 / σ / 优越性 / T 趋势） | `results.mat`、`theory_check.mat` |
| `xin2023_repro/results/` | 12 张（Fig.3/5/6/7-10/11/12/13） | `results.mat` |

---

## 8. 版本与备份约定

### 8.1 机制（无 Git）

- **不使用 Git**，改用"时间戳快照目录 + 本文档 §8 的变更加日志"；
- 每次改动前，把**改动前状态**整目录复制到对应项目的 `backup/Vxx_yyyymmdd_hhmmss/`；
- 回滚 = 从该快照整目录/整文件恢复；
- 命名：`Vxx` 为批次号，后接 14 位时间戳。

| 项目 | 备份位置 | 内容 |
|---|---|---|
| `pfs_engine` | `backup/v1` ~ `v4` | 历史版本（版本演进即备份序列，见 §3.5） |
| `dynamic_smooth` | `backup/V01` ~ `V09` | 开发过程 9 个批次（8 个快照目录） |
| `xin2023_repro` | `backup/V01_20260824_160045` | 复现工程定稿前快照（35 个 .m） |

> ⚠️ **备份快照内的 `addpath` 仍指向迁移前的 `legacy/legacy_v5`**，这是有意的（快照必须保持改动前的原始状态）。快照**不能直接运行**，仅用于回滚参考。

### 8.2 `dynamic_smooth` 开发批次（V01–V09）

| 批次 | 关键变更 | 关键数值结果 | 回滚目录 |
|---|---|---|---|
| V01 | β* 标定（$\beta^*=E_0/C_0$，β 相对扫描）；代表演示档 | β*：slow=7.62、sharp=5.75；发现高 β 下指标不再变化（场景解高度重叠） | `backup/V01_20260823_170430/` |
| V02 | 新增固定集/全探头基线；场景改难（σ=8, drift=16）；前沿叠加基线端点 | 出现真实权衡：固定集 0/0.6054、独立 3.32/0.2532、本文 β* 1.47/0.2535、全探头 0.2531 | `backup/V02_20260823_170749/` |
| V03 | 扩到 P=48（2D N 环）；轻量 `demo_scale` | P=48/K=12 目标可近完美重建（RMS 0.00037），β*→0 退化；切换 6.78→3.56 | `backup/V03_20260823_171131/` |
| V04 | 理论常数数值验证（2B、4Bδ、β=0 退化） | 界成立但偏松：B=11.93；Lipschitz 0.443 vs 界 0.538；4Bδ 实际仅界的 ~1/30 | `backup/V04_20260823_171738/` |
| V05 | 回归收尾：`verify_core` 增 2 项基线断言；清理临时脚本 | **11/11 全 PASS，无回归** | 恢复至 `backup/V04_20260823_171738/`（本批未单独建快照） |
| V06 | **撑出 β 权衡曲线**：加"采纳邻居集"移动 + 双初始化扫描 + Pareto 前沿 + 新 `plotParetoFront` | slow 前沿 12 点、sharp 11 点，切换 0→3.32；权衡来自一致解分支，独立分支为"免费降切换" | `backup/V06_20260823_173612/` |
| V07 | 权衡强度扫描（σ×扫程×K）+ T 趋势分析，新增 `run_T_trend` | 每省一次切换的 RMS 代价仅 0.001~0.047；T 越大权衡越"免费"（证实定理 2） | `backup/V07_20260823_175449/` |
| V08 | 多周期三角信道（`peakDeg`/`nCycles`）+ 暴力度扫描 | 假设成立：扫程 100→500° 免费降幅 23%→65%；周期 1→5 降幅 6%→78%，精度几乎不变 | `backup/V08_20260823_180041/` |
| V09 | 主演示重构：`setupDynamicConfig` 统一配置 + `analyzeScenario` + 三档信道 + 新增 σ 扫描/优越性图 + 免费/非免费分色 | violent500 免费降 64.9%、超固定集 0.289；freq5 降 78%；σ=8 优势最大而 σ=32 趋 0；扫程↑→优势 0.0005→0.305 | `backup/V09_20260823_180826/` |

### 8.3 本次结构整理（2026-11-05）

| 项 | 变更 |
|---|---|
| 三主线分仓 | `legacy/` → `pfs_engine/`（`legacy_v5` 升为 `v5`，v1~v4 入 `backup/`）；`repro_xin2023_doppler/` → `xin2023_repro/`；`dynamic_smooth/` 位置不变 |
| 文献独立 | `legacy_v6/ref/` 23 篇 + `legacy_v3` 1 篇 → `ref/papers/`（24 篇）；4 份 txt + `MPACletters.htm` → `ref/notes/` |
| 备份归位 | `_backup/dynamic_smooth_V*` → `dynamic_smooth/backup/V*`；`_backup/repro_*` → `xin2023_repro/backup/V01_*` |
| 删除重复 | `legacy_v6`（与 v5 代码**逐字节相同**，仅多文献与复跑结果）；排版确认后删除 `figures/`、`test.tex`、空目录 `Jaccard MPAC/`、`__pycache__` |
| 文档整合 | 24 份零散 md（5 篇论文文档 + 各版本 README/复现说明/变更日志）→ **本文件**；原文完整备份见 §8.5 |
| 代码改动 | 仅 7 处 `addpath` 路径（`'legacy','legacy_v5'` → `'pfs_engine','v5'`），**零算法改动** |
| 校验 | 迁移前后 `.m` 全量 SHA256 比对（除上述 7 文件外零变化）；`verify_core` 11/11 PASS |

### 8.4 历史路径对照（旧 → 新）

| 旧路径 | 新路径 |
|---|---|
| `legacy/legacy_v5/` | `pfs_engine/v5/` |
| `legacy/legacy_v1..v4/` | `pfs_engine/backup/v1..v4/` |
| `legacy/legacy_v6/ref/*.pdf` | `ref/papers/` |
| `legacy/legacy_v6/*.txt` | `ref/notes/` |
| `repro_xin2023_doppler/` | `xin2023_repro/` |
| `_backup/dynamic_smooth_V09_20260823_180826/` | `dynamic_smooth/backup/V09_20260823_180826/` |
| `_backup/repro_xin2023_doppler_20260824_160045/` | `xin2023_repro/backup/V01_20260824_160045/` |
| 根目录 `MPAC*.md`（5 篇） | 已整合进本文件 §1/§4/§5/§9/附录 A |
| 根目录 `test.tex` | 已保全于附录 A |

### 8.5 原文备份

整理前的完整仓库（含全部 24 份 md 与 `test.tex` 原文）已整体快照到：

```
C:\Personal_Files\Project\_MPACsim_snapshot_20261105\
```

需要查阅被删文档的完整推导（如《算法修正与公式推导》的逐条复核、《通俗解读》的教学段落、《多普勒详解》的 Clarke/Jakes 推导）时，直接去该目录取。

---

## 9. 论文写作状态

### 9.1 投稿定位

| 项 | 内容 |
|---|---|
| 目标 | IEEE **AWPL**（Letter，4~5 页）或 WCSP / ICCT / VTC（会议 4~6 页） |
| 建议命名 | **"切换代价正则化的时间平滑"**；Jaccard 作为归一化一致性度量（避免"用 Jaccard 当卖点却优化线性计数"的错位） |
| 贡献 ① | 首次把"激活集时间一致性"形式化为**可优化的切换代价** |
| 贡献 ② | 给出**正确**的单段坐标下降 + 对齐翻转原子操作与**精确**切换增量公式（修正原方案"互换不改变 Jaccard"的致命缺陷） |
| 贡献 ③ | 用**锥距离**给出与 $S$ 无关的统一 Lipschitz 常数 $2B$ |
| 贡献 ④ | 新增**暖启动近优性** $\le 4B\delta$ 显式常数保证 |

### 9.2 已具备 / 待补

| 章节 | 状态 |
|---|---|
| 1 引言、2 建模、3 方法、4 理论 | ✅ 已成稿于原文档（要点见 §4.1~4.5；原文备份 §8.5） |
| 5 仿真与实验 | ⚠️ **部分具备**：Pareto 前沿（`fig1_pareto`）、选择轨迹（`fig2_traj`）、收敛曲线（`fig3_conv`）已产出；σ/T/暴力度趋势图已产出 |
| Table I（各 β 的 $\bar J$、$\bar N_{sw}$、平均/最坏 RMS） | ❌ 待整理成正式表格（数值在 `results.mat` 里） |
| 求解器敏感性（阶段一换 VCOMP / CS / 截断 NNLS） | ❌ 未做（当前阶段一固定为截断 NNLS） |
| CCI 组合实验（预测初值 vs 独立初值） | ❌ 未做（框架预留） |
| 边界实验（信道剧变导致无法对齐翻转） | ⚠️ 现象已观察到（freq5/violent500 的自由区 vs 权衡区），未独立成图 |

### 9.3 决定性缺口

**全部实验的"正式化"**：把已有的 6 张图 + `results.mat` 整理成论文 Fig.4 / Fig.5 / Table I；补上求解器敏感性与 CCI 组合两组对照。这是能否送审的最后一步。

---

## 10. 已知问题与待办

| # | 问题 | 影响 | 建议 |
|---|---|---|---|
| 1 | 降切换在多数场景"偏免费"（PFS 对探头集鲁棒） | 权衡曲线不够陡，审稿人可能质疑贡献强度 | 主打 `violent500` / `freq5` 与 σ=8 窄簇；把"免费"作为理论结论（定理 2）而非缺陷 |
| 2 | 备份快照内路径仍指 `legacy/legacy_v5` | 快照不可直接运行 | 仅作回滚参考；需要跑旧代码时先批量替换路径 |
| 3 | 无 Git，靠目录快照 | 大规模重构风险高 | 已建外置快照（§8.5）；建议后续改用 Git（可保留 `backup/` 作为里程碑） |
| 4 | M=Q 对射线数敏感（与论文不同） | 时间相关精度偏优 | 论文中如实说明"每射线单独加权"的口径差异 |
| 5 | 空间重构误差偏大（0.3~0.5） | 空间精度不足 | 8 探头 + 窄波束固有限制；换 48 探头可显著改善 |
| 6 | 图 2-13~16 的 P3/P4 偏差 ±70~90% | 数值不对标 | 归因于子径离散化与论文未披露细节，声明"趋势一致、数值非逐位" |
| 7 | `computeWavelength.m` 注释仍写"保留 legacy_v5 的接口" | 文档小瑕疵 | 下次改动时顺手更新 |

---

## 附录 A：Algorithm 1 原始 LaTeX 源（原 `test.tex` 全文）

> 保留目的：投稿排版需要时可直接粘贴，避免重打。对应 §4.4 的算法。

```latex
\usepackage{algorithm,algpseudocode}
...
\begin{algorithm}[t]
\caption{Proposed Dynamic MPAC Time-Smoothing Algorithm}
\hrule\vspace{2pt}
\textbf{Input:} dictionary $\mathbf A=[\mathbf a_1,\dots,\mathbf a_P]$;
target vectors $\mathbf B=[\mathbf b_1,\dots,\mathbf b_T]$; budget $K$;
switch cost $\phi$; trade-off $\beta$\\[2pt]
\textbf{Output:} sets $\mathbf S=[S_1,\dots,S_T]$; weights $\mathbf W=[\mathbf w_1,\dots,\mathbf w_T]$;
$F=\sum_t\varepsilon_t+\beta\sum_t\phi(a_t)$
\vspace{2pt}\hrule\vspace{4pt}
\begin{algorithmic}[1]
\State Initialize $(S_t,\mathbf w_t)\gets \mathrm{Solve}(\mathbf A,\mathbf b_t,K)$,
       $\varepsilon_t\gets\|\mathbf A_{S_t}\mathbf w_t-\mathbf b_t\|_2^2$, $|S_t|=K$
\State Compute $a_t\gets|S_t\setminus S_{t+1}|$, $t=1,\dots,T-1$
\While{$improved=\text{true}$}
  \State $improved\gets\text{false}$
  \For{$t=1$ to $T$}
    \For{$p\in S_t,\ r\notin S_t$}
      \State $S_t'\gets(S_t\setminus\{p\})\cup\{r\}$;\quad
             $\varepsilon_t'\gets\min_{\mathbf w\succeq0}\|\mathbf A_{S_t'}\mathbf w-\mathbf b_t\|_2^2$
      \State $\Delta a_{t-1}\gets\mathbf 1[p\in S_{t-1}]-\mathbf 1[r\in S_{t-1}]$;\quad
             $\Delta a_t\gets\mathbf 1[p\in S_{t+1}]-\mathbf 1[r\in S_{t+1}]$
      \State $\Delta C\gets\phi(a_{t-1}{+}\Delta a_{t-1})+\phi(a_t{+}\Delta a_t)-\phi(a_{t-1})-\phi(a_t)$
      \If{$(\varepsilon_t'-\varepsilon_t)+\beta\,\Delta C<0$}
        \State $S_t\gets S_t'$; re-solve $\mathbf w_t$; $\varepsilon_t\gets\varepsilon_t'$;
               $a_{t-1}\gets a_{t-1}{+}\Delta a_{t-1}$; $a_t\gets a_t{+}\Delta a_t$;
               $improved\gets\text{true}$
      \EndIf
    \EndFor
  \EndFor
\EndWhile
\State \Return $\mathbf S,\mathbf W,F$
\end{algorithmic}
\end{algorithm}
```

---

## 附录 B：仓库维护清单

- [ ] 新增/修改代码后，同步更新 §3.3 / §4.6 / §5.4 的公式↔函数表
- [ ] 每次实验跑完，把新数值补进 §4.8 与 `results/`
- [ ] 每次结构性改动前，先整目录快照到对应项目 `backup/Vxx_<时间戳>/`，并在 §8.2 追加一行（含关键数值与回滚目录）
- [ ] 文献入库后，在 §6.2 表格补一行并注明"与本工程的关系"
- [ ] 投稿前核对 §9.2 的待补项
