# η 参数可辨识性分析说明

> **文件**：`eta_identifiability_analysis.m`
> **适用模型**：涡扇发动机热力学前向模型（见 `TMCMC.m`）
> **分析参数**：$\eta_k$（压气机效率）、$\eta_t$（涡轮效率）、$\eta_T$（涡轮效率修正）、$\eta_m$（机械效率）

---

## 1. 背景与问题定义

### 1.1 待辨识参数

| 符号 | 含义 | 先验范围 | 真值 |
|------|------|----------|------|
| $\eta_k$ | 压气机绝热效率修正因子 | $[0.84,\;0.86]$ | 0.855 |
| $\eta_t$ | 涡轮绝热效率修正因子 | $[0.86,\;0.92]$ | 0.900 |
| $\eta_T$ | 涡轮效率修正因子 | $[0.97,\;0.99]$ | 0.980 |
| $\eta_m$ | 机械效率修正因子 | $[0.98,\;0.995]$ | 0.990 |

令参数向量 $\boldsymbol{\theta} = [\eta_k, \eta_t, \eta_T, \eta_m]^{\top} \in \mathbb{R}^4$。

### 1.2 可观测输出

前向模型 $\mathcal{M}(\boldsymbol{\theta})$ 在给定工况下输出：

$$
\mathbf{y} = \begin{bmatrix} R_{ud} \\ C_{ud} \end{bmatrix} = \mathcal{M}(\boldsymbol{\theta})
$$

其中 $R_{ud}$（比推力，$\mathrm{N{\cdot}s/kg}$）和 $C_{ud}$（比油耗，$\mathrm{kg/(N{\cdot}h)}$）分别带有独立高斯噪声，相对标准差均为 $0.1\%$：

$$
y_i^{\text{obs}} = y_i(\boldsymbol{\theta}) + \varepsilon_i, \quad \varepsilon_i \sim \mathcal{N}(0, \sigma_i^2),\quad \sigma_i = 0.001\,|y_i|
$$

### 1.3 可辨识性的意义

**参数可辨识性**（Identifiability）描述：在给定观测数据下，能否从数据中唯一确定参数值。若多组参数在观测精度范围内产生相同的输出，则这些参数实际上无法被辨识（至少无法全部辨识）。

可辨识性分为两类：

| 类型 | 定义 | 分析方法 |
|------|------|----------|
| 结构可辨识性 | 在理想（无噪声）数据下是否唯一可辨 | 解析推导，Jacobian 秩 |
| 实际可辨识性 | 在有限精度真实数据下是否可辨 | FIM、剖面似然 |

本脚本聚焦于**实际可辨识性**分析。

---

## 2. 分析方法详述

### 2.1 局部灵敏度分析

#### 2.1.1 Jacobian 矩阵（中心差分）

在标称点 $\boldsymbol{\theta}^*$（取真值）处计算输出对参数的偏导数：

$$
J_{ij} = \frac{\partial y_i}{\partial \theta_j}\bigg|_{\boldsymbol{\theta}^*}
\approx \frac{\mathcal{M}_i(\boldsymbol{\theta}^* + h_j \mathbf{e}_j) - \mathcal{M}_i(\boldsymbol{\theta}^* - h_j \mathbf{e}_j)}{2h_j}
$$

其中相对步长 $h_j = 10^{-4} \cdot \theta_j^*$，$\mathbf{e}_j$ 为第 $j$ 个单位向量。

Jacobian 矩阵 $\mathbf{J} \in \mathbb{R}^{2 \times 4}$ 完整描述了在该点处模型输出对每个参数的局部线性响应。

#### 2.1.2 归一化灵敏度系数

为消除量纲差异，计算无量纲归一化灵敏度系数：

$$
S_{ij} = \frac{\partial y_i}{\partial \theta_j} \cdot \frac{\theta_j^*}{y_i^*}
= \frac{\partial \ln y_i}{\partial \ln \theta_j}\bigg|_{\boldsymbol{\theta}^*}
$$

$S_{ij}$ 的物理含义：$\theta_j$ 相对增大 $1\%$，$y_i$ 相对改变 $S_{ij}\%$。

**读图指南**：
- $|S_{ij}|$ 越大，参数 $\theta_j$ 对输出 $y_i$ 影响越显著；
- $S_{ij} \approx 0$ 表明 $\theta_j$ 对 $y_i$ 几乎无影响（该输出无法辨识该参数）；
- 若某参数对所有输出均有 $|S_{ij}| \approx 0$，该参数实际不可辨识。

---

### 2.2 Fisher 信息矩阵（FIM）

#### 2.2.1 定义

对于高斯噪声观测，Fisher 信息矩阵为：

$$
\mathbf{F} = \mathbf{J}^{\top} \boldsymbol{\Sigma}^{-1} \mathbf{J} \in \mathbb{R}^{4\times 4}
$$

其中 $\boldsymbol{\Sigma} = \mathrm{diag}(\sigma_R^2, \sigma_C^2)$ 为观测噪声协方差矩阵。

#### 2.2.2 Cramér-Rao 下界（CRLB）

对于任何无偏估计量 $\hat{\boldsymbol{\theta}}$，其协方差矩阵满足：

$$
\mathrm{Cov}(\hat{\boldsymbol{\theta}}) \succeq \mathbf{F}^{-1}
$$

即每个参数的最小可达估计方差为：

$$
\mathrm{Var}(\hat{\theta}_j) \geq [\mathbf{F}^{-1}]_{jj}
$$

**相对标准差**（Relative Standard Deviation）：

$$
\mathrm{RSD}_j = \frac{\sqrt{[\mathbf{F}^{-1}]_{jj}}}{\theta_j^*} \times 100\%
$$

RSD 越小，参数越容易被精确估计。一般判据：

| RSD | 可辨识性评价 |
|-----|-------------|
| $< 5\%$ | 良好 |
| $5\%\sim 20\%$ | 一般 |
| $> 20\%$ | 差（难以从现有数据辨识）|

#### 2.2.3 参数相关矩阵

从 $\mathbf{F}^{-1}$ 导出参数间相关系数：

$$
\rho_{ij} = \frac{[\mathbf{F}^{-1}]_{ij}}{\sqrt{[\mathbf{F}^{-1}]_{ii} \cdot [\mathbf{F}^{-1}]_{jj}}}
$$

$|\rho_{ij}|$ 接近 1 表明参数 $\theta_i$ 与 $\theta_j$ 高度相关（可能产生辨识困难）。

#### 2.2.4 FIM 条件数

$$
\kappa(\mathbf{F}) = \frac{\lambda_{\max}(\mathbf{F})}{\lambda_{\min}(\mathbf{F})}
$$

| 条件数 | 含义 |
|--------|------|
| $\kappa \sim 1$ | FIM 良态，所有参数方向同等可辨识 |
| $\kappa \gg 1$ | FIM 病态，某些参数方向极难辨识 |
| $\lambda_{\min} \to 0$ | 结构不可辨识（FIM 奇异）|

---

### 2.3 奇异值分解（SVD）与共线性指数

#### 2.3.1 缩放 Jacobian

将参数缩放至无量纲区间（以先验范围为基准），并对观测进行方差归一化：

$$
\tilde{\mathbf{J}} = \boldsymbol{\Sigma}^{-1/2} \mathbf{J} \cdot \mathrm{diag}\!\left(\frac{u_j - l_j}{2}\right) \in \mathbb{R}^{2\times 4}
$$

其中 $[l_j, u_j]$ 为第 $j$ 个参数的先验范围。

#### 2.3.2 SVD 分解

$$
\tilde{\mathbf{J}} = \mathbf{U} \boldsymbol{\Sigma}_s \mathbf{V}^{\top}
$$

奇异值 $\sigma_1 \geq \sigma_2 \geq \cdots$ 描述了模型在各"主方向"上的灵敏度：

- **大奇异值方向**（$\mathbf{v}_1$）：模型输出对该参数组合最敏感 → 该组合可辨识性最好；
- **小奇异值方向**（$\mathbf{v}_r$）：模型输出对该参数组合最不敏感 → 该组合最难辨识。

右奇异向量 $\mathbf{V}$ 的各列描述了参数空间中的这些方向。

#### 2.3.3 共线性指数

$$
\gamma = \frac{\sigma_{\max}}{\sigma_{\min}}
$$

共线性指数等同于 $\tilde{\mathbf{J}}$ 的条件数，表征参数间的线性相关程度：

| $\gamma$ | 解释 |
|----------|------|
| $< 10$ | 参数近似正交，共线性低 |
| $10 \sim 100$ | 存在中等共线性 |
| $> 100$ | 高共线性，存在近似不可辨识参数组合 |

---

### 2.4 剖面似然分析

#### 2.4.1 1D 剖面似然

**定义**：固定其余参数在真值，仅变化第 $j$ 个参数，计算对数似然：

$$
\ell_j(\theta_j) = \log p(\mathbf{y}^{\text{obs}} \mid \theta_j, \boldsymbol{\theta}^*_{-j})
$$

归一化为最大值处为 0：

$$
\tilde{\ell}_j(\theta_j) = \ell_j(\theta_j) - \max_{\theta_j} \ell_j(\theta_j)
$$

**关键阈值**（基于卡方分布）：

| 阈值 | 含义 |
|------|------|
| $\tilde{\ell} \geq -0.5$ | 约 $68\%$ 置信区间（$\approx 1\sigma$）|
| $\tilde{\ell} \geq -2.0$ | 约 $95\%$ 置信区间（$\approx 2\sigma$）|

**读图指南**：
- 曲线尖锐（窄峰）→ 该参数可辨识性强；
- 曲线平坦（宽脊）→ 该参数难以从数据辨识；
- 曲线单调（无极大值）→ 参数可能不可辨识。

> **注意**：此处将其他参数固定在真值，实际上是"条件剖面似然"，而非严格的"剖面似然"（后者需要对其他参数优化）。条件剖面似然保守地反映了单个参数的可辨识性。

#### 2.4.2 2D 配对剖面似然

**定义**：固定其余两个参数在真值，同时变化第 $i$ 和第 $j$ 个参数：

$$
\ell_{ij}(\theta_i, \theta_j) = \log p(\mathbf{y}^{\text{obs}} \mid \theta_i, \theta_j, \boldsymbol{\theta}^*_{-ij})
$$

等高线图揭示两个参数之间的相互关系：

- **圆形/椭圆形等高线，轴对齐** → 两参数近似独立，均可辨识；
- **椭圆形，主轴倾斜** → 两参数存在线性相关（可辨识，但估计存在相关性）；
- **香蕉形（弯曲脊线）** → 两参数存在非线性相关；
- **近似直线形脊** → 两参数几乎不可同时辨识（存在近似不可辨识组合）。

---

## 3. 脚本运行说明

### 3.1 运行环境

- MATLAB R2020a 及以上（使用了 `nchoosek`、`svd 'econ'` 等函数）
- 无需额外工具箱

### 3.2 运行方式

```matlab
>> eta_identifiability_analysis
```

脚本自包含所有辅助函数，无需 `TMCMC.m`。

### 3.3 输出文件

| 文件 | 内容 |
|------|------|
| `identifiability_1d_profile.png` | 4 个参数的 1D 剖面似然图 |
| `identifiability_2d_contours.png` | 6 对参数的 2D 联合剖面似然等高线 |

### 3.4 控制台输出

脚本依次打印：

1. 标称输出值 $R_{ud}$、$C_{ud}$ 及对应噪声水平；
2. 归一化灵敏度系数矩阵 $\mathbf{S}$；
3. FIM 矩阵、特征值、条件数；
4. Cramér-Rao 下界（各参数最小 RSD）；
5. 参数相关矩阵；
6. SVD 奇异值、共线性指数及主方向；
7. 1D 剖面似然的 $68\%$ 置信区间；
8. **综合可辨识性报告**。

---

## 4. 结果解读框架

下表给出综合判断思路：

| 指标 | 判断依据 | 结论映射 |
|------|----------|----------|
| $\|S_{ij}\|$ | $> 0.1$ 为显著灵敏 | 低灵敏参数难辨识 |
| $\mathrm{RSD}_j$ | $< 5\%$ 良好，$> 20\%$ 差 | CR 下界定量评价 |
| $\kappa(\mathbf{F})$ | $\ll 10^6$ 为良态 | 高条件数 → 整体可辨识性差 |
| $\gamma$ | $< 10$ 低共线，$> 100$ 高共线 | 共线 → 参数组合难辨识 |
| 1D 剖面 | 峰宽 vs 先验宽度 | 峰宽 ≪ 先验 → 可辨识 |
| 2D 等高线 | 等高线形状 | 脊线 → 参数不可分辨 |

---

## 5. 模型方程中的参数耦合分析

从前向模型方程可以看出各参数的作用方式，这有助于理解可辨识性的数学根源：

### 5.1 $\eta_k$ 的作用

$\eta_k$ 出现在两处关键计算中：

**压气机出口温度**：
$$
T_k = T_B \left(1 + \frac{\pi_k^{(\kappa-1)/\kappa} - 1}{\eta_k}\right)
$$

**热恢复系数**（$\lambda_{\text{heat}}$）的分子分母：
$$
\lambda_{\text{heat}} = \frac{1 - W_k / (H_g \eta_k)}{1 - W_k / (H_g \eta_k \eta_t)}
$$

$\eta_k$ 既影响压气机功耗（$T_k$），也与 $\eta_t$ 耦合出现在热恢复系数中，独立效应相对可分辨。

### 5.2 $\eta_t$、$\eta_T$ 与 $\eta_m$ 的耦合

三者在自由能分母中以乘积形式出现：

$$
d_2 = (1 + g_T)\,\eta_k\,\eta_T\,\eta_t\,\eta_m\,(1-d)
$$

这意味着 $L_{sv}$ 中包含 $\eta_T \cdot \eta_t \cdot \eta_m$ 的乘积项。当观测量仅依赖于此乘积时，三者不能同时被独立辨识——这是**结构性耦合**。

> **推论**：若 2D 等高线分析显示 $(\eta_T, \eta_t)$、$(\eta_T, \eta_m)$、$(\eta_t, \eta_m)$ 两两之间存在明显脊线，则说明确实存在此类不可辨识性。先验范围的约束（均匀先验）是在此情况下实现估计的关键正则化手段。

### 5.3 $\eta_t$ 的额外出现

$\eta_t$ 还独立出现在热恢复系数的分母 $1 - W_k/(H_g \eta_k \eta_t)$ 中，为其提供额外的可辨识信息，使之与 $\eta_T$、$\eta_m$ 在信息含量上有所区别。

---

## 6. 与 TMCMC 后验分析的关系

本脚本的分析是 `TMCMC.m` 贝叶斯推断的**前驱分析**：

| 分析 | 目的 |
|------|------|
| FIM / Cramér-Rao | 预测 TMCMC 后验宽度的理论下界（渐近近似） |
| 参数相关矩阵 | 预测 TMCMC 后验 corner plot 中的相关结构 |
| 1D 剖面似然 | 预测各参数的后验边际分布形状 |
| 2D 剖面似然 | 预测两参数联合后验分布的等高线形状 |

若 FIM 分析显示某参数几乎不可辨识（$\mathrm{RSD} \gg$ 先验宽度），则 TMCMC 后验几乎等于先验，说明数据对该参数提供的信息量极少。

---

## 7. 文件清单

```
TMCMC-3.0/
├── TMCMC.m                          # TMCMC 主程序（Bayesian 参数估计）
├── eta_identifiability_analysis.m   # 本可辨识性分析脚本（自包含）
├── eta_identifiability_analysis.md  # 本说明文档
├── identifiability_1d_profile.png   # 运行后生成：1D 剖面似然图
├── identifiability_2d_contours.png  # 运行后生成：2D 配对等高线图
└── README.md                        # 项目说明
```

---

*本文档与 `eta_identifiability_analysis.m` 配套使用，版本日期：2026-03-21。*
