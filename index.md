---
layout: default
title: "圆锥螺旋线的结构化三次 B-spline 逼近"
subtitle: "解析先验分段、自由控制点拟合与混合重数规划"
description: "圆锥螺旋线三次非有理 B-spline 逼近：解析导数界、非均匀分段、加权最小二乘、节点重数动态规划与同参数全域误差认证。"
author: "冯玮（Wei Feng）"
email: "weifeng@stu.ouc.edu.cn"
github: "https://github.com/monge-ampere"
date: "2026-12"
permalink: /
---

<!-- MathJax is loaded here so the page also works with GitHub Pages' default layout. -->
<script>
window.MathJax = {
  tex: {
    inlineMath: [['\\(', '\\)'], ['$', '$']],
    displayMath: [['\\[', '\\]'], ['$$', '$$']],
    tags: 'ams',
    processEscapes: true
  },
  options: {
    skipHtmlTags: ['script', 'noscript', 'style', 'textarea', 'pre', 'code']
  },
  chtml: { scale: 1 }
};
</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>

# 摘要

> **网页说明**  本页使用 MathJax 渲染公式。若首次打开时公式短暂显示为源码，请等待页面脚本加载完成后刷新一次。

本文记录一套面向 CAD 几何内核的圆锥螺旋线三次非有理 B-spline 逼近方法。目标不是对离散采样点进行一般性的曲线拟合，而是利用圆锥螺旋线的解析结构，构造一条从先验分段、控制点估计到连续参数域误差认证的完整路径。

圆锥螺旋线的半径关于转数参数线性变化，角相位和轴向位移也关于该参数线性变化。将横截面运动写成复指数后，可以得到任意阶导数的闭式表达式，并由此导出四阶导数的区间上界。该上界用于生成非均匀先验节点，同时为全二重三次 Hermite 曲线提供解析误差保证。

在固定先验网格上，本文进一步求解自由控制点加权最小二乘问题，优先构造内部节点全单重的三次 B-spline。若全单重候选未能通过连续域误差认证，则根据逐段风险评分，使用两状态动态规划选择一个混合单重/二重节点配置，并重新拟合一次。所有自由拟合候选都必须独立认证；若混合候选仍未获证，则回退到全二重 Hermite 基线。动态规划只优化一个明确的相邻覆盖模型，不承担几何误差证明，也不声称求得所有样条配置中的全局最优解。

本文还给出适用于向量值曲线的 Hermite 余项论证、一个基于五次主误差与六阶剩余的可选认证加强界，以及独立数值实验、反例和工程边界。实验特别说明：离散最小二乘目标下降，不意味着最大同参数位置误差单调下降。

**关键词**：圆锥螺旋线；三次 B-spline；Hermite 插值；非均匀分段；加权最小二乘；节点重数；动态规划；误差认证。

# Abstract

This article presents a structured approximation pipeline for conical helices using non-rational cubic B-splines in CAD geometry-kernel development. The radius, angular phase, and axial displacement are affine functions of a global turn parameter. A complex representation yields closed-form derivatives and an interval bound for the fourth derivative. The bound drives a nonuniform prior partition and provides an analytic error estimate for a piecewise cubic Hermite fallback.

On the fixed prior grid, free control points are estimated by a positive-weight least-squares fit, with the endpoint positions and global-parameter first derivatives constrained. The preferred candidate has simple interior knots. If it cannot be certified, a two-state dynamic program selects a mixed simple/double-knot pattern from local residual indicators, followed by one additional fit. Every free-fit candidate is assessed independently by a continuous-domain same-parameter error bound. If the mixed candidate is not certified, the construction falls back to the full-double Hermite spline.

The article also develops a vector-valued Hermite remainder argument, an optional sixth-order Bernstein enclosure, numerical counterexamples, and implementation evidence. The central distinction is between candidate generation and candidate acceptance: least-squares optimality and knot-planning optimality do not imply a bound on the maximum geometric error.

---

# 1. 问题背景与方法概览

圆柱螺旋线的径向距离保持不变；圆锥螺旋线则在旋转和轴向运动的同时，沿径向线性展开或收缩。对通用曲线转换器而言，这两类对象都可以作为空间参数曲线处理。但对专用构造器而言，圆锥螺旋线的半径、角相位和轴向位移具有明确的解析形式，可以直接参与分段和误差分析。

本文处理的核心问题是：给定一条解析圆锥螺旋线及位置容差，构造一条三次非有理 B-spline，使其在同一个全局参数下逼近解析源曲线，并尽可能减少控制点数量。

方法由三个相互独立的层次组成：

1. **解析先验分段**：由四阶导数区间上界生成一次固定的非均匀参数网格。
2. **结构化候选拟合**：在同一网格上先拟合全单重三次 B-spline；必要时再尝试一次混合重数拟合。
3. **连续域误差认证**：针对最终存储的节点和控制点，给出同参数全域位置误差上界；未获证的候选不得发布。

整体流程如下。

![圆锥螺旋解析轨迹](assets/images/conical-helix-geometry.png)

全单重候选使用较少的控制点，但不再逐段插值解析节点及其导数，因此不能直接继承 Hermite 误差界。全二重 Hermite 曲线则保留每个分段端点的位置和一阶导数，构成有解析误差依据的保底表示。混合重数规划只负责提出一个低成本候选配置；最终正确性仍由独立认证器决定。

## 1.1 本文解决的问题与不解决的问题

本文的误差度量是**同参数位置误差**：

$$
E_\infty(B,C)
=
\sup_{t\in[t_s,t_e]}
\|\mathbf B(t)-\mathbf C(t)\|_2.
$$

它不同于最近点距离、Hausdorff 距离、切向偏差或离散采样最大值。选择同参数误差，是因为内核输出曲线需要保留解析源曲线的参数语义；只证明两条几何轨迹彼此接近，并不能保证同一个参数值对应的位置误差满足要求。

本文也不声称：

- 求得所有节点位置和所有控制点配置中的全局最优 B-spline；
- 最小二乘目标值能够替代最大位置误差；
- 动态规划的最优覆盖配置必然通过几何误差认证；
- 位置逼近器能够自动保证曲线无自交、扫掠实体拓扑有效或下游曲面质量；
- 离线参考认证等同于生产内核已经完成浮点形式化认证。

---

# 2. 解析模型与参数契约

## 2.1 全局转数参数

采用全局转数参数 $t$，参数增加 $1$ 对应转过一整圈。设：

- $\mathbf q$：旋转轴上的参考点；
- $\mathbf a$：旋转轴单位方向；
- $\mathbf e_r$：垂直于 $\mathbf a$ 的径向单位向量；
- $\mathbf e_t=\mathbf a\times\mathbf e_r$：与 $\mathbf e_r$ 正交的切向单位向量；
- $R$：参数 $t=0$ 处的参考半径；
- $S$：每转半径增量；
- $H$：每转轴向位移；
- $\sigma\in\{-1,+1\}$：旋向符号；
- $\omega=2\pi\sigma$：关于转数参数的角速度。

假设 $(\mathbf a,\mathbf e_r,\mathbf e_t)$ 构成正交单位标架。定义

$$
\rho(t)=R+St,
\qquad
\mathbf e(t)
=
\cos(\omega t)\mathbf e_r+
\sin(\omega t)\mathbf e_t.
$$

圆锥螺旋线写成

$$
\boxed{
\mathbf C(t)
=
\mathbf q+Ht\,\mathbf a+\rho(t)\mathbf e(t),
\qquad
t\in[t_s,t_e].
}
\tag{1}
$$

本文讨论的稳定工作域满足

$$
t_s<t_e,\qquad
\varepsilon>0,\qquad
\rho(t)>0
\quad
\text{for all }t\in[t_s,t_e].
\tag{2}
$$

由于 $\rho$ 是线性函数，最后一个条件等价于检查两个端点的半径均为正。带符号半径穿过零时，解析表达式仍然可以计算，但参考径向方向、几何语义以及与具体内核的兼容行为需要另行约定；它不应被不加区分地视为本文稳定工作域的一部分。

几个退化情形值得区分：

- $H=0$：轴向位移消失，得到平面阿基米德螺旋；
- $S=0$：半径保持常数，退化为圆柱螺旋；
- $H=S=0$：进一步退化为圆周运动。

参数原点必须在解析源求值、节点生成、端点约束和误差认证中保持一致。若内核采用平移后的参考参数，应先将 $R$、$\mathbf q$ 和相位统一转换到同一参数约定，再执行构造。

给定最终容差 $\varepsilon$，目标是

$$
\boxed{
\sup_{t\in[t_s,t_e]}
\|\mathbf B(t)-\mathbf C(t)\|_2
\leq\varepsilon.
}
\tag{3}
$$

本文不使用最短点距、导数偏差或最小二乘目标函数值代替式（3）。

## 2.2 复数表示与导数公式

在横截面平面内定义复函数

$$
z(t)=\rho(t)e^{\mathrm i\omega t}.
$$

定义实线性映射

$$
\mathcal L(z)
=
\operatorname{Re}(z)\mathbf e_r+
\operatorname{Im}(z)\mathbf e_t.
$$

由于 $(\mathbf e_r,\mathbf e_t)$ 是正交单位向量，$\mathcal L$ 保持欧氏范数。于是

$$
\mathbf C(t)
=
\mathbf q+Ht\,\mathbf a+\mathcal L(z(t)).
$$

对任意整数 $k\geq1$，利用 $\rho'(t)=S$，可得

$$
\boxed{
z^{(k)}(t)
=
\left[
\rho(t)(\mathrm i\omega)^k
+
kS(\mathrm i\omega)^{k-1}
\right]e^{\mathrm i\omega t}.
}
\tag{4}
$$

当 $k\geq2$ 时，轴向项 $Ht\,\mathbf a$ 的高阶导数为零，因此

$$
\mathbf C^{(k)}(t)=\mathcal L(z^{(k)}(t)),
\qquad k\geq2.
$$

将式（4）提取公因子 $(\mathrm i\omega)^{k-1}$，括号内的两个复数分量分别沿实轴和虚轴，彼此正交。因此

$$
\boxed{
\|\mathbf C^{(k)}(t)\|_2
=
|\omega|^{k-1}
\sqrt{\omega^2\rho(t)^2+k^2S^2},
\qquad k\geq2.
}
\tag{5}
$$

这说明四阶及更高阶导数界不显含轴向螺距 $H$。这并不是忽略轴向运动，而是因为轴向分量关于参数 $t$ 为线性函数，三次多项式样条可以精确表示该分量。

---

# 3. 四阶导数界与非均匀先验分段

## 3.1 四阶和六阶导数的区间上界

将原始参数区间划分为

$$
I_i=[t_i,t_{i+1}],
\qquad
h_i=t_{i+1}-t_i>0,
\qquad
i=0,\ldots,N-1.
$$

在本文的正半径工作域内，$\rho(t)$ 在每个区间上为正的线性函数，因此最大值出现在区间端点：

$$
\rho_{\max,i}
=
\max\{\rho(t_i),\rho(t_{i+1})\}.
$$

由式（5）得到四阶导数上界

$$
\boxed{
M_{4,i}
=
|\omega|^3
\sqrt{
\omega^2\rho_{\max,i}^{\,2}+16S^2
}.
}
\tag{6}
$$

同理，六阶导数上界为

$$
\boxed{
M_{6,i}
=
|\omega|^5
\sqrt{
\omega^2\rho_{\max,i}^{\,2}+36S^2
}.
}
\tag{7}
$$

这里的 $M_{k,i}$ 是整个区间上的范数上界，而不是区间中点处的导数值：

$$
M_{k,i}
\geq
\sup_{t\in I_i}\|\mathbf C^{(k)}(t)\|_2.
$$

## 3.2 向量值三次 Hermite 余项引理

对后续分段和误差认证，首先需要一个适用于向量值函数的 Hermite 余项结论。

**引理 1（向量值三次 Hermite 误差界）。**  
设 $\mathbf f\in C^4([a,b];\mathbb R^d)$，令 $H\mathbf f$ 为满足两端函数值和一阶导数插值条件的三次 Hermite 多项式。若

$$
M_4\geq
\sup_{t\in[a,b]}\|\mathbf f^{(4)}(t)\|_2,
$$

则

$$
\boxed{
\sup_{t\in[a,b]}
\|\mathbf f(t)-H\mathbf f(t)\|_2
\leq
\frac{M_4(b-a)^4}{384}.
}
\tag{8}
$$

**证明要点。**  
将区间归一化到 $u\in[0,1]$。记 $\mathcal H$ 为端点函数值和一阶导数的三次 Hermite 插值算子。其误差具有 Peano kernel 表示：

$$
f(u)-\mathcal Hf(u)
=
\int_0^1K(u,s)f^{(4)}(s)\,\mathrm ds.
\tag{9}
$$

核函数可以写成

$$
K(u,s)=
\begin{cases}
\displaystyle
\frac{s^2(1-u)^2}{6}
\bigl[3u-(2u+1)s\bigr],
&0\leq s\leq u,\\[1.1em]
\displaystyle
\frac{u^2(1-s)^2}{6}
\bigl[3s-(2s+1)u\bigr],
&u\leq s\leq1.
\end{cases}
\tag{10}
$$

在两个区域内，括号中的因子均非负。例如当 $s\leq u$ 时，
$$
3u-(2u+1)s\geq 2u(1-u)\geq0;
$$
当 $s\geq u$ 时，同样有 $3s-(2s+1)u\geq2u(1-u)\geq0$。因此 $K(u,s)\geq0$。此外，

$$
\int_0^1K(u,s)\,\mathrm ds
=
\frac{u^2(1-u)^2}{24}
\leq
\frac1{384}.
\tag{11}
$$

对向量值函数逐分量应用同一个核表示，再使用积分范数不等式：

$$
\begin{aligned}
\|f(u)-\mathcal Hf(u)\|_2
&\leq
\int_0^1K(u,s)\|f^{(4)}(s)\|_2\,\mathrm ds\\
&\leq
\frac1{384}
\sup_{s\in[0,1]}\|f^{(4)}(s)\|_2.
\end{aligned}
$$

恢复原区间参数后，四阶导数带来 $(b-a)^4$ 的缩放，即得式（8）。证毕。

这里使用的是向量值 Peano kernel 积分表示，而不是声称向量值拉格朗日余项存在一个对所有分量共同适用的中间点 $\xi$。后者一般不能直接成立。

## 3.3 先验步长与单向最大步长推进

将引理 1 应用于第 $i$ 个区间，得到

$$
\boxed{
\|\mathbf C-\mathbf H_i\|_{\infty,I_i}
\leq
\frac{M_{4,i}h_i^4}{384},
}
\tag{12}
$$

其中

$$
\|\mathbf f\|_{\infty,I}
:=
\sup_{t\in I}\|\mathbf f(t)\|_2.
$$

给定 Hermite 分段预算 $\eta\leq\varepsilon$，局部允许步长满足

$$
\frac{M_{4,i}h_i^4}{384}\leq\eta.
$$

相应的步长尺度为

$$
\boxed{
h_i
\leq
\left(\frac{384\eta}{M_{4,i}}\right)^{1/4}.
}
\tag{13}
$$

在本参数模型中，$M_4$ 随正半径 $\rho$ 单调增加。因此可以从大半径端向小半径端推进：

- 当 $S>0$ 时，从 $t_e$ 向 $t_s$ 反向生成；
- 当 $S<0$ 时，从 $t_s$ 向 $t_e$ 正向生成；
- 当 $S=0$ 时，$M_4$ 为常数，可采用均匀步长。

每一步以当前外侧端点的半径计算允许步长。由于当前端点是该候选区间的大半径端点，该区间的 $\rho_{\max}$ 已由它确定。生成候选节点后，仍须使用实际存储的浮点端点重新计算区间上界；若

$$
\frac{M_{4,i}h_i^4}{384}>\eta,
$$

则回缩到满足条件的可表示参数值。最后按参数递增顺序保存节点。

### 先验分段的最少段数性质

这里的单向推进不只是一个方便的启发式规则。在限定的分段模型下，它具有最少段数性质。

以从大半径端向小半径端的行进距离 $s$ 作为新坐标。随着 $s$ 增加，半径不增加，因而允许步长

$$
\ell(s)
=
\left(
\frac{384\eta}{M_4(s)}
\right)^{1/4}
$$

是非减函数。贪心策略在每一步取当前允许的最大步长。

设贪心分段在使用 $k$ 段后到达 $g_k$，任意其他可行分段在使用 $k$ 段后到达 $p_k$。初始有 $g_0=p_0$。若 $g_k\geq p_k$，由 $\ell$ 非减可知

$$
g_{k+1}
=
g_k+\ell(g_k)
\geq
p_k+\ell(p_k)
\geq
p_{k+1}.
$$

由归纳法，贪心分段在使用相同段数时始终到达不早于任意其他可行分段的位置。因此，它在这一局部 Hermite 上界约束下达到终点所需的区间数最少。

这个结论的范围必须明确：它是**固定参数化、固定 Hermite 上界、固定预算 $\eta$** 下的先验分段最少段数性质，不涉及自由拟合后的最大位置误差，也不意味着最终控制点数在所有可能的样条空间中全局最优。

![先验非均匀分段](assets/images/prior-segmentation.png)

## 3.4 全二重 Hermite 基线的先验保证

对每个区间使用解析端点位置和一阶导数构造三次 Hermite 段。由引理 1，

$$
\boxed{
\|\mathbf C-\mathbf H\|_{\infty,[t_s,t_e]}
\leq
\max_{0\leq i<N}
\frac{M_{4,i}h_i^4}{384}
\leq\eta\leq\varepsilon.
}
\tag{14}
$$

这是一条理想算术下的解析逼近保证。它不能直接转移给自由最小二乘 B-spline；也不能把固定的 $0.9\varepsilon$ 分段余量当作浮点形式化证明。最终存储的基线仍应通过约定的数值验收路径。

研究主统计使用 $\eta=\varepsilon$。已有 R4 工程路径曾使用 $\eta=0.9\varepsilon$。这两个值是先验网格预算的不同选择，不改变最终验收容差 $\varepsilon$，也不替代浮点误差包围。

## 3.5 区间数量的渐近估计

当 $\eta$ 足够小时，局部步长可近似为

$$
h(t)
\simeq
\left(\frac{384\eta}{M_4(t)}\right)^{1/4}.
$$

因此，在 $M_4(t)$ 连续且严格为正的条件下，区间数量具有渐近估计

$$
\boxed{
N_\eta
\sim
(384\eta)^{-1/4}
\int_{t_s}^{t_e}M_4(t)^{1/4}\,\mathrm dt,
\qquad \eta\to0.
}
\tag{15}
$$

这解释了控制点规模随容差大致按 $\eta^{-1/4}$ 增长，以及半径较大区域需要更密集分段的原因。式（15）用于分析规模趋势，不替代实际浮点分段器。

---

# 4. 全二重 Hermite B-spline 基线

## 4.1 分段控制点

第 $i$ 段的局部参数为 $u=(t-t_i)/h_i\in[0,1]$。对应三次 Bézier 控制点为

$$
\begin{aligned}
\mathbf P_{i,0}&=\mathbf C(t_i),\\
\mathbf P_{i,1}&=\mathbf C(t_i)+\frac{h_i}{3}\mathbf C'(t_i),\\
\mathbf P_{i,2}&=\mathbf C(t_{i+1})-\frac{h_i}{3}\mathbf C'(t_{i+1}),\\
\mathbf P_{i,3}&=\mathbf C(t_{i+1}).
\end{aligned}
\tag{16}
$$

相邻区间共享解析端点位置和一阶导数，因此拼接曲线为 $C^1$ 分段三次曲线。将其表示为端点四重、内部节点二重的三次 B-spline，不改变其数学曲线。

对 $N$ 个原始区间，全二重基线的控制点数为

$$
\boxed{n_{\mathrm{Hermite}}=2N+2.}
\tag{17}
$$

## 4.2 基线的职责

全二重 Hermite 曲线承担两项职责：

1. 为先验分段提供解析误差保证；
2. 当自由拟合候选未通过认证时，提供结构简单的回退表示。

它不是默认的最紧表示。若将所有内部节点改成单重，控制点数可降至 $N+3$，且内部连续性从 $C^1$ 提高到 $C^2$。但单重候选是另一个全局拟合问题，不再逐段插值解析位置和导数，因此不能直接使用式（14）的 Hermite 误差保证。

---


## 4.3 为什么选择 Hermite 作为认证基线

这里需要区分两个问题：哪一种曲线在某个输入上能够得到更小的误差，以及哪一种曲线最适合承担先验分段和可靠回退。本文选择 Hermite，针对的是第二个问题。

在本文要求的设计空间中，Hermite 同时满足以下条件：

| 设计要求 | Hermite 提供的性质 | 对整体算法的作用 |
|---|---|---|
| 局部构造 | 每个区间只使用两端的位置和一阶导数 | 不需要先求解全局控制点系统 |
| 先验误差界 | $\|\mathbf C-\mathbf H_i\|_{\infty,I_i}\leq M_{4,i}h_i^4/384$ | 可以在生成样条之前确定区间长度 |
| 接缝连续性 | 相邻区间共享同一个端点位置和一阶导数 | 拼接后自然得到 $C^1$ 曲线 |
| 直接装配 | 端点数据直接转换成四个三次 Bézier 控制点 | 可以稳定生成全二重 B-spline |
| 回退可靠性 | 先验分段条件直接覆盖这条曲线 | 自由拟合失败时仍有可证明候选 |

因此，Hermite 在本文中不是“最终表示一定最优”，而是**能够产生误差证据的基线构造**。先由四阶导数界确定公共参数网格，再在该网格上尝试控制点更少的全单重或混合重数拟合；这些候选都必须接受独立认证。若候选没有通过，回到同一网格上的全二重 Hermite 曲线，算法仍然拥有一个结构明确、误差来源清楚的输出路径。

“除 Hermite 之外再也找不到具有先验误差界的方法”这一说法过于绝对。Taylor 多项式、分段 Lagrange 插值、经典三次样条插值以及某些专用有理逼近也可以建立先验误差界。更准确的表述是：

> 在本文要求的条件下，Hermite 是最直接、最局部、最容易与 $C^1$ 拼接和三次 B-spline 装配统一起来的先验认证基线。它把同一个显式误差界同时用于分段、基线构造和失败回退，这是其他候选通常不能以同样简单的方式同时提供的。

这里的“本文要求的条件”包括三次非有理输出、端点位置和一阶导数保持、公共非均匀参数网格、同参数位置误差，以及不依赖全局非线性优化的回退路径。

其他方法并非没有价值，但它们在本流程中的职责不同：

- **自由最小二乘 B-spline** 可以减少控制点，却不能从拟合目标本身直接得到连续域最大误差界，所以它只能作为候选生成器。
- **逐段 Taylor 多项式** 可以给出局部余项，但若每段独立展开，通常不会同时满足相邻段的右端位置和一阶导数条件。为了修正接缝，它需要额外约束，最终会重新接近 Hermite 型构造。
- **全局三次样条插值** 可以拥有经典误差界，但其内部导数通常需要求解全局系统，误差和节点变化也具有全局耦合，不再是本文所需要的局部最大步长推进。
- **圆柱螺旋的有理 Bézier 特殊构造** 能够利用圆周的精确有理表示，但不能直接替代一般圆锥螺旋的非有理三次回退基线。

从软件设计结构看，这条流程最接近“带验收测试的主方案与备用方案”。低控制点拟合是主候选，连续域误差认证是验收测试，全二重 Hermite 是备用方案。它与 Randell 提出的 recovery block 结构具有相似之处，都是先执行主方案，再依据独立验收条件决定是否采用备用方案；但本文没有运行时状态回滚，也没有把它声称为完整的容错 recovery block。对本文更准确的描述是**验收测试驱动的认证回退流程**。

因此，Hermite 的核心地位可以概括为：

$$
\boxed{
\text{Hermite 不是为了让所有候选都采用 Hermite，}
\quad
\text{而是为了让整个候选搜索拥有可证明的起点和可靠的终点。}
}
$$

# 5. 固定网格上的自由控制点拟合

## 5.1 节点向量与控制点计数

固定先验节点

$$
t_0<t_1<\cdots<t_N.
$$

构造三次夹持 B-spline，端点节点重数均为 $4$，内部节点 $t_j$ 的重数为

$$
\mu_j\in\{1,2\},
\qquad j=1,\ldots,N-1.
$$

设内部二重节点数为

$$
D
=
\#\{j\in\{1,\ldots,N-1\}:\mu_j=2\}.
$$

三次 B-spline 的控制点数由节点向量长度直接得到：

$$
\boxed{
n_{\mathrm{ctrl}}=N+3+D.
}
\tag{18}
$$

| 重数模式 | 内部二重节点数 | 控制点数 |
|---|---:|---:|
| 全单重 | $D=0$ | $N+3$ |
| 任意混合 | $0<D<N-1$ | $N+3+D$ |
| 全二重 | $D=N-1$ | $2N+2$ |

对三次样条，内部节点重数为 $\mu_j$ 时，通常的连续性为 $C^{3-\mu_j}$：单重节点对应 $C^2$，二重节点对应 $C^1$。

仅修改节点重数数组并不能得到正确曲线。每一种重数配置都必须重新建立相应的 B-spline 基函数，并重新求解控制点。

## 5.2 四点 Gauss–Legendre 离散拟合

对每个原始区间采用四点 Gauss–Legendre 求积。设标准区间 $[-1,1]$ 上的节点和权重为 $(\xi_q,\omega_q)$，其中 $q=1,\ldots,4$。映射到第 $i$ 个参数区间：

$$
t_{iq}
=
t_i+\frac{h_i}{2}(1+\xi_q),
\qquad
\widehat w_{iq}
=
\frac{h_i}{2}\omega_q.
\tag{19}
$$

这里 $\widehat w_{iq}$ 是映射到实际参数区间后的正权重。若具体实现已经将区间缩放包含在权重中，不应重复乘以 $h_i/2$。

对给定节点向量 $U$，三次 B-spline 写为

$$
\mathbf B(t)
=
\sum_{j=0}^{n_{\mathrm{ctrl}}-1}
N_{j,3}(t)\mathbf Q_j.
\tag{20}
$$

在固定节点向量上，直接求解

$$
\boxed{
\min_{\mathbf Q_0,\ldots,\mathbf Q_{n_{\mathrm{ctrl}}-1}}
\sum_{i=0}^{N-1}\sum_{q=1}^{4}
\widehat w_{iq}
\left\|
\sum_jN_{j,3}(t_{iq})\mathbf Q_j
-
\mathbf C(t_{iq})
\right\|_2^2.
}
\tag{21}
$$

四点 Gauss–Legendre 求积对次数不超过 $7$ 的多项式积分精确。每个 knot span 上，三次基函数乘积 $N_{j,3}N_{k,3}$ 的次数至多为 $6$，因此 Gram 矩阵中的基函数乘积积分可以被精确求积。另一方面，右端包含三角函数形式的解析源 $\mathbf C(t)$，所以 $N_{j,3}(t)\mathbf C(t)$ 一般不是低次多项式；四点求积并不等于对连续最小二乘积分的精确计算。

因此，式（21）定义的是一个确定、局部、正权的离散拟合规则，而不是解析源上的精确连续 $L^2$ 投影。

## 5.3 端点位置和一阶导数约束

本文保持整体两端的位置和关于全局参数 $t$ 的一阶导数。对于端点夹持的三次 B-spline，这等价于固定首尾各两个控制点：

$$
\begin{aligned}
\mathbf Q_0
&=\mathbf C(t_0),\\
\mathbf Q_1
&=\mathbf Q_0+\frac{h_0}{3}\mathbf C'(t_0),\\
\mathbf Q_{n_{\mathrm{ctrl}}-1}
&=\mathbf C(t_N),\\
\mathbf Q_{n_{\mathrm{ctrl}}-2}
&=\mathbf Q_{n_{\mathrm{ctrl}}-1}
-\frac{h_{N-1}}{3}\mathbf C'(t_N).
\end{aligned}
\tag{22}
$$

其余控制点均为自由未知量。拟合不要求内部节点经过解析位置 $\mathbf C(t_i)$，也不要求内部导数等于 $\mathbf C'(t_i)$。

### 内部参数节点可以产生节点残差

这里需要区分两类“端点”。

第一类是整个参数区间的全局端点 $t_0$ 和 $t_N$。当前构造仍然固定

$$
\mathbf B(t_0)=\mathbf C(t_0),
\qquad
\mathbf B(t_N)=\mathbf C(t_N),
$$

并保持两端关于全局参数的一阶导数：

$$
\mathbf B'(t_0)=\mathbf C'(t_0),
\qquad
\mathbf B'(t_N)=\mathbf C'(t_N).
$$

因此，不能笼统地说“全单重和混合重数的端点都可以离开源曲线”。全局端点仍然是精确约束。

第二类是先验网格中的内部参数节点 $t_i$，其中 $1\leq i\leq N-1$。它们同时是相邻 knot span 的分界点。对于全单重和混合重数候选，通常有

$$
\mathbf B(t_i)\neq\mathbf C(t_i),
\qquad
\mathbf B'(t_i)\neq\mathbf C'(t_i)
$$

的可能性。这里的 $\mathbf B(t_i)-\mathbf C(t_i)$ 是**内部节点残差**。它不是控制点“落在曲线外”的意思，因为 B-spline 控制点本来就通常不在曲线上；准确的说法是，逼近曲线在内部参数节点处不再强制插值解析源。

Hermite 基线恰好相反。每个区间都使用解析端点位置和一阶导数，因此在所有先验节点处满足位置和一阶导数插值。全单重拟合取消了内部插值条件，让控制点通过整体最小二乘目标重新分配误差。混合重数拟合进一步在选定的内部节点降低连续性约束，从而增加局部自由度。

在相同采样规则和边界条件下，这种自由度通常会降低离散加权平方残差

$$
J(\mathbf B)
=
\sum_{i,q}
\widehat w_{iq}
\left\|
\mathbf B(t_{iq})-\mathbf C(t_{iq})
\right\|_2^2.
$$

混合重数空间包含相应的全单重 $C^2$ 样条空间，因此理想精确求解时，其离散最小二乘最优值不会高于全单重候选。这个结论只针对离散最小二乘目标。最大同参数位置误差可能重新分布，甚至在增加二重节点后变大，最终仍必须通过连续域认证。

因此，建议在技术文档中使用下面的表述：

> 全单重和混合重数拟合保留全局区间两端的位置与一阶导数约束，同时释放内部参数节点的插值条件。逼近曲线可以在内部 knot span 端点产生节点残差，使误差能够在整个参数域内重新分配，从而降低离散拟合残差，并为控制点压缩提供空间。最大位置误差是否降低，仍由独立认证器决定。

## 5.4 带状正规方程及正定性条件

将所有采样点的基函数值组成设计矩阵 $A$，将正权重组成对角矩阵 $W$。固定控制点后，记自由控制点对应的设计矩阵为 $A_f$。则自由变量的 Gram 矩阵为

$$
M_{ff}=A_f^\mathsf TWA_f.
$$

展开写为

$$
M_{jk}
=
\sum_{i,q}
\widehat w_{iq}
N_{j,3}(t_{iq})N_{k,3}(t_{iq}),
$$

$$
b_j
=
\sum_{i,q}
\widehat w_{iq}
N_{j,3}(t_{iq})\mathbf C(t_{iq}).
$$

正规方程为

$$
\boxed{
M_{ff}Q_f=b_f-M_{fc}Q_c.
}
\tag{23}
$$

其中 $f$ 和 $c$ 分别表示自由与固定控制点。

三次 B-spline 基函数具有局部支撑，每个采样点最多只有四个非零基函数。因此 Gram 矩阵的半带宽不超过 $3$。在固定次数、固定每段采样点数的条件下，矩阵组装、带状分解和回代均随区间数线性增长。三个坐标分量共用同一次矩阵分解。

需要区分**带状性**和**正定性**。局部支撑直接推出带状结构；而

$$
M_{ff}\succ0
$$

还要求加权设计矩阵 $W^{1/2}A_f$ 满列秩。正权重保证 Gram 矩阵半正定，满列秩才保证严格正定。实现中应检查 Cholesky 主元或等价的秩/条件性指标；若矩阵数值上失去正定性或条件数不可接受，应将拟合标记为失败并进入回退路径，而不能把“局部支撑”本身当作正定性证明。

当前原型采用对称带状 Cholesky。正规方程会平方设计矩阵的条件数；对于极端尺度或病态输入，可以考虑带状 QR 或经过尺度归一化的求解方案。无论采用哪种求解器，最终误差验收均独立于最小二乘目标值。

## 5.5 最小二乘目标与最大误差的区别

式（21）最小化的是离散加权平方误差，而最终要求是

$$
\sup_{t\in[t_s,t_e]}
\|\mathbf B(t)-\mathbf C(t)\|_2
\leq\varepsilon.
$$

两者不是同一个优化目标。即使节点重数增加、拟合空间扩大，最小二乘最优值也只保证不会变差；它不保证最大范数误差下降。后文的五段反例将展示这一点。

---

# 6. 最终存储曲线的四阶误差认证

## 6.1 单个 knot span 上的认证界

认证器必须读取最终存储的节点和控制点，而不是拟合前的临时对象。对任一 knot span 或其内部认证子区间 $I=[a,b]$，记

$$
h=b-a,\qquad
u=\frac{t-a}{h},
\qquad
\mathbf r(t)=\mathbf B(t)-\mathbf C(t).
$$

在该区间上，B-spline 限制为三次多项式，因此

$$
\mathbf r^{(4)}(t)=-\mathbf C^{(4)}(t).
$$

在两端计算位置和一阶导数偏差：

$$
\begin{aligned}
\mathbf p_0&=\mathbf B(a)-\mathbf C(a),
&
\mathbf p_1&=\mathbf B(b)-\mathbf C(b),\\
\mathbf d_0&=\mathbf B'(a)-\mathbf C'(a),
&
\mathbf d_1&=\mathbf B'(b)-\mathbf C'(b).
\end{aligned}
\tag{24}
$$

令 $\mathbf J$ 为误差函数 $\mathbf r$ 的三次 Hermite 插值多项式。它的三次 Bernstein 控制向量为

$$
\boxed{
\begin{aligned}
\mathbf z_0&=\mathbf p_0,\\
\mathbf z_1&=\mathbf p_0+\frac h3\mathbf d_0,\\
\mathbf z_2&=\mathbf p_1-\frac h3\mathbf d_1,\\
\mathbf z_3&=\mathbf p_1.
\end{aligned}
}
\tag{25}
$$

因此

$$
\mathbf J(u)
=
\sum_{j=0}^{3}\beta_j^3(u)\mathbf z_j,
\qquad
\beta_j^3(u)=\binom3j u^j(1-u)^{3-j}.
$$

Bernstein 基函数非负且和为 $1$，由凸包性质，

$$
\sup_{t\in I}\|\mathbf J(t)\|_2
\leq
\max_{0\leq j\leq3}\|\mathbf z_j\|_2.
$$

另一方面，利用引理 1 和 $\mathbf r^{(4)}=-\mathbf C^{(4)}$，得到

$$
\sup_{t\in I}\|\mathbf r(t)-\mathbf J(t)\|_2
\leq
\frac{M_4(I)h^4}{384}.
$$

于是

$$
\boxed{
U_4^{\mathrm B}(I)
=
\frac{M_4(I)h^4}{384}
+
\max_{0\leq j\leq3}\|\mathbf z_j\|_2
}
\tag{26}
$$

是整个区间上的有效误差上界。

这里 $M_4(I)$ 是解析源在认证子区间上的四阶导数范数上界，可直接使用式（6）计算。

## 6.2 Hermite 多项式的第二个范数界

同一个三次 Hermite 多项式还可以使用端点数据给出另一个上界。令

$$
\begin{aligned}
h_{00}(u)&=2u^3-3u^2+1,\\
h_{10}(u)&=u^3-2u^2+u,\\
h_{01}(u)&=-2u^3+3u^2,\\
h_{11}(u)&=u^3-u^2.
\end{aligned}
$$

则

$$
\mathbf J(u)
=
h_{00}\mathbf p_0
+h_{10}h\mathbf d_0
+h_{01}\mathbf p_1
+h_{11}h\mathbf d_1.
$$

在 $u\in[0,1]$ 上，$h_{00},h_{01}\geq0$，且 $h_{00}+h_{01}=1$。同时 $h_{10}\geq0$、$h_{11}\leq0$，并有

$$
h_{10}(u)+|h_{11}(u)|
=
u(1-u)\leq\frac14.
$$

因此

$$
\sup_{t\in I}\|\mathbf J(t)\|_2
\leq
\max\{\|\mathbf p_0\|_2,\|\mathbf p_1\|_2\}
+
\frac h4
\max\{\|\mathbf d_0\|_2,\|\mathbf d_1\|_2\}.
$$

该界与 Bernstein 控制向量界分别成立，取较小者仍然有效：

$$
\boxed{
\begin{aligned}
U_4(I)
={}&
\frac{M_4(I)h^4}{384}\\
&+
\min\left\{
\max_j\|\mathbf z_j\|_2,\;
\max(\|\mathbf p_0\|_2,\|\mathbf p_1\|_2)
+\frac h4\max(\|\mathbf d_0\|_2,\|\mathbf d_1\|_2)
\right\}.
\end{aligned}
}
\tag{27}
$$

式（26）和式（27）不要求内部节点经过解析源，也不要求内部导数与解析值一致，因此适用于全单重和任意混合重数的直接拟合结果。

## 6.3 全域认证与三态结果

将整个参数域划分为若干认证区间 $I_k$，并在每个区间计算有效上界 $U_k$。全域上界为

$$
\boxed{
U_{\mathrm{global}}=\max_k U_k.
}
\tag{28}
$$

只要

$$
\boxed{
U_{\mathrm{global}}\leq\varepsilon,
}
\tag{29}
$$

就得到同参数全域位置误差保证。

这里取各区间上界的最大值，不对区间上界求和。若某一区间的四阶界过于保守，可以只细分认证区间，重新计算子区间端点残差和四阶余项。认证细分不增加输出节点、不改变重数，也不重新拟合曲线。

认证器必须区分三种结果：

| 状态 | 数学含义 | 主流程处理 |
|---|---|---|
| 已证明通过 | 有效全域上界不超过 $\varepsilon$ | 允许发布候选 |
| 已证明超差 | 存在一个参数点，其可靠误差下界大于 $\varepsilon$ | 拒绝当前候选 |
| 未能证明 | 在给定计算预算内，既未取得通过上界，也未取得超差下界 | 不发布当前候选，进入下一层或回退 |

一个可靠点态下界足以证明候选超差；反之，有限个普通浮点采样点全部小于容差，并不能证明连续参数域内的最大误差小于容差。

## 6.4 实际存储数据与浮点可信度

认证对象必须是最终存储的 binary64 节点和控制点。离线参考验证将这些 binary64 数值视为精确二进制有理数输入，并使用高精度 MPFR 定向舍入处理解析源求值、三角函数和区间运算；节点操作使用精确有理数语义。解析角速度 $\pm2\pi$ 应以数学常数的可靠高精度包围参与计算，而不能将一次普通双精度近似误认为精确常数。

这是一条离线参考认证路径。若要在生产内核中宣称可靠的浮点误差保证，还需要针对实际 B-spline 求值、三角函数实现、节点转换、控制点存储和舍入误差建立可靠包围。固定使用 $\eta=0.9\varepsilon$ 只能提供工程余量，不能替代这一工作。

参考研究程序将每个原始区间的验证细分深度限制为 $10$。这是离线参考认证的工作量上限，不是内核默认必须采用的细分深度。

---

# 7. 一次混合节点重数规划

## 7.1 触发条件与搜索范围

只有全单重候选未通过最终认证时，才进入混合规划。若认证结果为“未能证明”，可以先在固定预算内细分验证区间；这只改变认证计算，不改变候选曲线。若仍未获证，则根据全单重候选的局部残差生成风险分数。

固定 $N$ 个原始区间时，有 $N-1$ 个内部节点，每个节点可取单重或二重，因此完整重数配置数为

$$
2^{N-1}.
$$

对数百段的内核输入，在线完整枚举并不合适。本文采用线性时间的相邻覆盖模型选择一次混合配置。离线小网格穷举只用于核对该规划模型的行为，不代表在线搜索全部可能配置。

## 7.2 三点评分与风险标记

对全单重候选 $\mathbf B_s$，在第 $i$ 个原始区间取左右端点和中点，定义无量纲风险分数

$$
\boxed{
\chi_i
=
\frac1{\varepsilon}
\max_{u\in\{0,\,1/2,\,1\}}
\left\|
\mathbf B_s(t_i+h_i u)
-
\mathbf C(t_i+h_i u)
\right\|_2.
}
\tag{30}
$$

相邻区间共享的端点残差应缓存复用。分数 $\chi_i$ 只反映三个诊断点上的残差水平，不是区间误差上界，也不是认证结果。

使用经验阈值

$$
\tau=0.9
$$

定义风险标记

$$
\boxed{
b_i=
\begin{cases}
1,&\chi_i>\tau,\\
0,&\chi_i\leq\tau.
\end{cases}
}
\tag{31}
$$

阈值 $\tau$ 只影响候选规划，不改变最终容差 $\varepsilon$。它与 Hermite 分段预算比例 $\eta/\varepsilon$ 是两个不同参数。当前 $\tau=0.9$ 来自指定测试分布下的统计对照；生产输入分布变化时可以重新评估，但不能以调节 $\tau$ 代替最终认证。

## 7.3 相邻覆盖模型

令内部节点状态为

$$
x_j=
\begin{cases}
1,&t_j\text{ 取二重},\\
0,&t_j\text{ 保持单重},
\end{cases}
\qquad j=1,\ldots,N-1,
$$

并固定边界状态

$$
x_0=x_N=0.
$$

第 $i$ 个区间的两个内部端点节点状态为 $x_i$ 和 $x_{i+1}$。规划器要求每个被标记的风险区间至少有一个内部端点升为二重：

$$
\boxed{
x_i+x_{i+1}\geq b_i,
\qquad i=0,\ldots,N-1.
}
\tag{32}
$$

一个内部二重节点可以同时覆盖其左右两个区间。式（32）是控制候选规模的启发式覆盖约束，而不是位置误差定理。覆盖所有风险区间并不保证重新拟合后通过认证；未被标记的区间也可能因全局控制点调整而受益。

在满足式（32）的配置中，采用以下词典序目标：

1. **最少二重节点数**：最小化 $\sum_{j=1}^{N-1}x_j$，直接控制控制点增量；
2. **最少相邻二重对**：在第一目标相同时，最小化 $\sum_{j=1}^{N-2}x_jx_{j+1}$；
3. **优先高风险位置**：前两项相同时，最大化
$$
   \sum_{j=1}^{N-1}x_j(\chi_{j-1}+\chi_j).
$$

第三项是节点与相邻区间风险分数的关联优先级。若某个区间的两个端点都升为二重，该区间分数会在这个关联分数中计入两次。因此它不是“每个风险区间只计一次”的集合覆盖权重，而只是前两项目标相同时的确定性择优规则。三项目标依次决策，不通过人为调权混合成单一实数目标。

## 7.4 两状态动态规划

令 $F_j(x)$ 表示处理完内部节点 $1,\ldots,j$，且节点 $j$ 状态为 $x\in\{0,1\}$ 时，在已处理覆盖约束下能够达到的最优词典序代价三元组。

若前一节点状态为 $y=x_{j-1}$，当前节点状态为 $x=x_j$，则第 $j-1$ 个区间的覆盖条件要求

$$
y+x\geq b_{j-1}.
$$

当前节点加入的代价为

$$
\bigl(x,\;xy,\;-x(\chi_{j-1}+\chi_j)\bigr).
$$

记 $\operatorname{lexmin}$ 为按三元组字典序取最小值，则对 $j=1,\ldots,N-1$，

$$
\boxed{
F_j(x)
=
\operatorname{lexmin}_{\substack{
y\in\{0,1\}\\
y+x\geq b_{j-1}
}}
\left[
F_{j-1}(y)
+
\bigl(x,\;xy,\;-x(\chi_{j-1}+\chi_j)\bigr)
\right].
}
\tag{33}
$$

初始化为

$$
F_0(0)=(0,0,0),
\qquad
F_0(1)=+\infty.
\tag{34}
$$

这里 $x_0=0$ 是固定边界状态，不是待优化的内部节点。完成 $j=1,\ldots,N-1$ 的递推后，末端状态固定为 $x_N=0$，还必须检查最后一个区间的覆盖条件：

$$
x_{N-1}+x_N=x_{N-1}\geq b_{N-1}.
\tag{35}
$$

因此最终状态从满足式（35）的 $F_{N-1}(x_{N-1})$ 中按字典序选取。若 $N=1$，不存在内部节点；此时 $x_0=x_1=0$，没有可用的升重位置，直接走 Hermite 基线分支。

每个前缀的可行延拓只依赖当前末节点状态，因此 Bellman 最优性原理适用；对每个状态保留字典序最优前驱即可得到覆盖模型的全局最优解。每个节点只有两个状态，每次转移最多检查两个前驱，因此时间复杂度为 $O(N)$。保存两个状态及其前驱并回溯，空间复杂度也是 $O(N)$。

该动态规划严格求得的是**相邻覆盖模型及其词典序目标**的最优配置。它不保证所得混合 B-spline 在真实最大位置误差意义下全局最优，也不保证通过最终认证。

## 7.5 为什么不采用简单贪心或重数数量二分

按当前最大风险分数挑选一个节点，虽然实现简单，但不能同时保证最少二重节点数、最少相邻二重对以及给定的第三层择优规则。两状态 DP 仍然是线性的，却能在定义的覆盖模型内得到严格最优解。

另一方面，不能按二重节点数量对最终最大误差做二分搜索。扩大样条空间只会使离散最小二乘最优目标不增，并不保证该最优解的最大范数误差单调下降。后文给出的五段反例会直接排除这种假设。

![风险评分和覆盖规划](assets/images/dp-risk-score.png)

---

# 8. 完整构造流程

下面的伪代码描述候选生成、认证、混合补救和回退之间的职责边界。`verify` 只读取候选，不修改节点或控制点。

```text
approxConeHelixBCurveData(input, tolerance):
    validate input, parameter interval, and tolerance

    breaks = buildPriorBreaks(input, tolerance)
    # The prior grid is generated exactly once.

    simple = fitFixedKnots(input, breaks, allSimple)

    if simple fitting failed:
        return publishIfVerified(buildFullDoubleHermite(input, breaks))

    status = verifyStoredCurve(simple, input, tolerance)

    if status == proved:
        return simple

    if status == unresolved:
        status = refineVerificationOnly(simple, input, tolerance)
        if status == proved:
            return simple

    # status is now exceeded or unresolved.
    scores = threePointScores(simple, input, tolerance)
    multiplicity = solveTwoStateCoverageDP(scores, tau = 0.9)

    if multiplicity is infeasible:
        return publishIfVerified(buildFullDoubleHermite(input, breaks))

    if multiplicity has no double knot:
        return publishIfVerified(buildFullDoubleHermite(input, breaks))

    if multiplicity is all-double:
        return publishIfVerified(buildFullDoubleHermite(input, breaks))

    mixed = fitFixedKnots(input, breaks, multiplicity)

    if mixed fitting succeeded:
        status = verifyStoredCurve(mixed, input, tolerance)
        if status == proved:
            return mixed

    return publishIfVerified(buildFullDoubleHermite(input, breaks))
```

这条流程最多执行两次自由控制点拟合：全单重一次、混合重数一次。混合失败后不继续进行几何二分、递归试块或逐节点组合搜索。

若 Hermite 基线也不能通过实际存储数据的可靠验收，接口必须返回无法满足或无法证明公差的状态，而不是发布未获证曲线。基线可以延迟装配，也可以沿用已有稳定构造；这属于工程成本选择，不改变数学流程。

---

# 9. 数值实验与证据边界

## 9.1 实验范围

实验由独立数值原型、原生 C++ 规划器核对、拟合器交叉核对和高精度参考认证组成。所有候选使用同一先验网格、相同端点条件和相同拟合规则；实验没有通过为不同重数配置重新分段来获得额外优势。

| 测试项目 | 数量或范围 |
|---|---:|
| 全部测试算例 | 2,310 组 |
| 完整穷举的小网格算例 | 512 组，$N=2,\ldots,10$ |
| 小网格枚举的重数配置 | 21,310 种 |
| 已由可靠点态证据确认全单重超差 | 371 组 |
| 推荐三点评分规则接受的混合曲线 | 312 条，均通过参考全域认证 |
| 对应 Hermite 回退曲线 | 371 条，均通过参考认证 |
| 独立 C++ 动态规划核对 | 352 组随机输入 |
| DP 状态配置核对规模 | 131,008 种 |
| 自由拟合交叉核对 | 30 组混合配置，与 SciPy 求解对照 |

主随机输入以 $R=1$、起始参数 $t_s=0$、标准正交标架和零平移为基准。终点半径与起点半径之比按对数尺度覆盖 $10^{-3}$ 至 $10^3$，并改变圈数、相对容差、轴向螺距、旋向以及平面/圆锥类型。最大先验网格包含 1,022 个区间。

这些结果对应人为定义的测试分布，不代表生产零件的实际概率分布。极大平移坐标、极大起始参数以及接近浮点分辨率下限的容差，在本批主统计中没有得到充分覆盖。

特别需要区分：1,939 条全单重候选只通过参考采样，未逐一完成全域认证，因此不能计入严格获证的通过数。统计中的“采样合格”与“全域认证通过”不是同一状态。

## 9.2 独立确认集上的混合补救效果

在规划阈值和规则冻结后，使用独立随机种子生成 768 组确认算例。其中：

- 646 组全单重候选通过参考采样，但这不等于逐条完成全域认证；
- 122 组全单重候选被可靠点态证据证明超差。

下表只对这 122 组已证实超差的输入比较混合补救策略。未获证的混合输出按 Hermite 回退统计最终控制点数。

| 混合规划策略 | 一次混合获证数（共 122 组） | 最终控制点总数 |
|---|---:|---:|
| 不规划，直接 Hermite 回退 | 0 | 2,410 |
| 风险区间两端全部升重 | 43 | 2,247 |
| 固定奇数编号升重 | 88 | 2,063 |
| 固定偶数编号升重 | 41 | 2,255 |
| 按风险分数贪心覆盖 | 87 | 2,103 |
| 最少覆盖，三点评分，$\tau=1.0$ | 92 | 2,079 |
| 最少覆盖，九点评分，$\tau=0.9$ | 100 | 1,982 |
| **最少覆盖，三点评分，$\tau=0.9$** | **103** | **1,974** |

推荐规则在该确认集的已证实超差子集上补救成功

$$
\frac{103}{122}\approx84.4\%.
$$

最终控制点总数相较直接 Hermite 回退减少

$$
\frac{2410-1974}{2410}\approx18.1\%.
$$

剩余 19 组中，16 组的规划结果已经是全二重，因此直接回退；另有 3 组实际执行混合拟合，但混合候选仍被可靠点态证据判定超差。因此混合阶段实际求解 106 次，其中 103 次通过参考认证。

这是一项在指定样本分布、固定先验网格和固定拟合器下的统计结论，不构成普遍最优性证明，也不能直接解释为生产输入上的通过概率。

## 9.3 小网格穷举对照

在 512 组小网格算例中，内部节点重数配置可以完整枚举。推荐规划规则加 Hermite 回退，在 427 组算例中达到所枚举直接拟合候选族的最少控制点数；其余每组最多多出 2 个控制点。这里包含 372 组全单重候选已经成功的算例。

只统计需要补救的 140 组小网格：

- 55 组达到枚举候选族中的最少控制点数；
- 85 组比枚举最少值多 1～2 个控制点。

这里的“枚举最少”仅针对固定先验网格、固定整体端点条件、内部重数限定为单重/二重以及指定拟合器的候选族。它不代表任意节点位置、任意次数、任意控制点配置下的绝对最优。

## 9.4 精细容差：全单重候选直接通过

取

$$
R=10,\qquad H=10,\qquad t\in[0,3].
$$

结果如下。

| $S$ | 容差 $\varepsilon$ | 区间数 | Hermite 控制点 | 全单重控制点 | 全单重认证上界/$\varepsilon$ |
|---:|---:|---:|---:|---:|---:|
| 2 | $10^{-6}$ | 256 | 514 | 259 | 0.943189 |
| 3 | $6.28\times10^{-8}$ | 525 | 1,052 | 528 | 0.943107 |

两组候选均无需混合规划。密集采样诊断值分别约为 $0.7653\varepsilon$ 和 $0.7650\varepsilon$。认证上界高于采样诊断值是正常现象：前者是覆盖整个连续区间的可靠上界，后者只是有限采样结果。

## 9.5 宽松容差：一次混合补救

取

$$
R=10,\qquad S=3,\qquad H=10,\qquad t\in[0,3].
$$

内部节点从 $1$ 开始编号。

| $\varepsilon$ | 区间数 | 升为二重的内部节点 | 混合控制点 | Hermite 控制点 | 混合认证上界/$\varepsilon$ |
|---:|---:|---|---:|---:|---:|
| 1 | 9 | 1、3、4、6、8 | 17 | 20 | 0.951779 |
| 10 | 5 | 1、3、4 | 11 | 12 | 0.762137 |

这些工况说明，较宽松的最终容差并不自动意味着全单重拟合可行。当原始步长较大时，直接拟合仍可能超差；一次混合重数配置能够在保留部分 $C^2$ 连接的同时增加局部自由度。

## 9.6 覆盖规划仍可能失败

独立确认集中有 3 条混合候选获得可靠的超差见证。

| 算例 | $R,S,H$ | 参数终点 $t_e$ | $\varepsilon$ | 区间数 | 二重内部节点 | 点态误差下界/$\varepsilon$ |
|---|---|---:|---:|---:|---|---:|
| `wide_20261109_002` | $1,\ 1.936301739,\ 0$ | 6.515770099 | 0.084527174 | 28 | 1、3、5、27 | 1.010371 |
| `wide_20261109_207` | $1,\ 23.064882703,\ 0.013094494$ | 8.351488472 | 2.402241941 | 30 | 1、3、5、7、9、11、13、15、17、19、21、27、29 | 1.022384 |
| `wide_20261109_219` | $1,\ 57.200764741,\ 7.742375018$ | 4.536068153 | 3.027992656 | 17 | 1、3、5、7、9、11、14、16 | 1.032554 |

这些是候选本身的可靠点态超差见证，不是仅仅因为认证上界过于保守而被误拒。对应 Hermite 回退曲线均通过参考认证。当前策略不为少量失败样本继续启动组合搜索。

## 9.7 增加二重节点后最大位置误差不保证单调下降

考虑如下五段先验网格算例：

$$
\begin{aligned}
R&=1,\\
S&=245.5158302770365,\\
H&=2.9256093475052616,\\
\text{旋向}&=\text{左旋},\\
t&\in[0,1.3426966611748554],\\
\varepsilon&=13.2007251150374.
\end{aligned}
$$

三条候选使用同一先验网格、同一端点条件和同一离散最小二乘规则。

| 候选 | 二重节点 | 离散最小二乘目标 $J$ | 误差证据 | 结论 |
|---|---|---:|---:|---|
| 全单重 | 无 | 约 90 | 报告的误差诊断值约 $1.68\varepsilon$ | 超差诊断 |
| 第一次升重 | $t_4$ | 87.3791 | 认证上界约 $0.996118\varepsilon$ | 已证明通过 |
| 第二次升重 | $t_1,t_4$ | 73.6943 | 可靠点态误差下界约 $1.414843\varepsilon$ | 已证明超差 |

最重要的现象不是某个具体数值，而是：第二次增加二重节点后，离散最小二乘目标继续下降，但最大位置误差重新超过容差。新增自由度改变了全局误差分配，误差峰值可能迁移到原先没有被关注的位置。

因此：

- 不能按二重节点数量对最大位置误差做二分搜索；
- 不能把最小二乘目标下降解释为最大误差下降；
- 不能用少数采样点代替对每条候选曲线的独立认证。

![非单调反例](assets/images/counterexample-nonmonotone.png)

## 9.8 最少控制点配置不必是单转折模式

另一个五段算例取

$$
\begin{aligned}
R&=1,\\
S&=3.944496642671229,\\
H&=0.1432890468818901,\\
\text{旋向}&=\text{左旋},\\
t&\in[0,1.189826644494222],\\
\varepsilon&=0.06143290860888407.
\end{aligned}
$$

内部重数模式 $1,2,1,2$ 的十控制点候选通过认证，认证上界约为 $0.988595\varepsilon$。所有控制点不超过十个、且内部重数至多变化一次的配置，都有可靠的超差点见证，误差下界至少约为 $1.060004\varepsilon$。

这说明规划器不应预先限制为“单重前缀＋二重后缀”，也不应只允许相反的单转折结构。局部误差风险可能在参数域内交替出现，混合配置不必具有单调的重数排列。

## 9.9 与通用曲线实现的一次同条件对照

为检查方法级效果，保留一组固定输入的对照记录：

$$
R=10,\quad H=10,\quad S=10,
\quad
t\in[0,10],\quad
\varepsilon=10^{-8}.
$$

对照方法和本文方法均采用全单重三次 B-spline 路径，并以同参数位置误差作为比较口径。

| 方法 | 报告的最大同参数位置误差 | 表示规模 |
|---|---:|---|
| 通用曲线实现 | $1.001\times10^{-8}$ | 作为基线 |
| 本文结构化方法 | $6.644\times10^{-9}$ | 节点和控制点数量较少 |

这组结果只说明在该输入和该次测试记录中，结构化方法取得了更小的报告误差和更紧凑的表示。它不是对所有参数、所有实现或端到端耗时的普遍结论。

该对照尚未完整列出双方的精确节点数、运行环境、误差采样密度以及同一可靠认证器下的复核结果。因此它应定位为**单组方法对照证据**，不应表述为已经完成全面基准测试。正式比较还应加入运行时间、连续性和同一认证器复核。

# 10. 六阶余项与 Bernstein 范数加强界

四阶界已经足以支持先验分段和 Hermite 回退。对于自由拟合候选，四阶认证界有时会比较保守。为进一步利用源曲线的高阶解析结构，可以将误差分解为一个五次主误差多项式和一个六阶剩余项。

这一加强界是可选认证能力，不替代四阶基线；其数学推导与生产级可靠浮点实现也应分别评价。

## 10.1 五次主误差与六阶剩余

在一个实际 knot span 或其认证子区间 $I=[a,b]$ 上，令

$$
h=b-a,\qquad
u=\frac{t-a}{h},
$$

并定义

$$
\mathbf f(u)=\mathbf C(a+hu),
\qquad
\mathbf b(u)=\mathbf B(a+hu).
$$

令 $\mathcal H$ 表示归一化区间 $[0,1]$ 上、以两端位置和关于 $u$ 的一阶导数为条件的三次 Hermite 插值算子。由于 $\mathbf b$ 是三次多项式，

$$
\mathcal H\mathbf b=\mathbf b.
$$

定义

$$
\mathbf d(u)=\mathbf b(u)-\mathcal H\mathbf f(u).
$$

它本身是一个三次多项式。令 $T_5\mathbf f$ 为 $\mathbf f$ 在 $u=1/2$ 处的五次 Taylor 多项式。由线性分解可得

$$
\boxed{
\mathbf f-\mathbf b
=
\mathbf P_5+\mathbf R_6,
}
\tag{36}
$$

其中

$$
\boxed{
\begin{aligned}
\mathbf P_5
&=(I-\mathcal H)T_5\mathbf f-\mathbf d,\\
\mathbf R_6
&=(I-\mathcal H)(\mathbf f-T_5\mathbf f).
\end{aligned}
}
\tag{37}
$$

这一步没有丢弃高阶项，而是将可显式表示的五次主误差与剩余误差分离。

记

$$
\psi(u)=u^2(1-u)^2,
$$

以及

$$
\mathbf A_4=\mathbf C^{(4)}(a+h/2),
\qquad
\mathbf A_5=\mathbf C^{(5)}(a+h/2).
$$

由 Hermite 算子对三次及以下多项式的再现性质，以及

$$
\begin{aligned}
(I-\mathcal H)(u-\tfrac12)^4
&=\psi(u),\\
(I-\mathcal H)(u-\tfrac12)^5
&=\psi(u)(u-\tfrac12),
\end{aligned}
$$

得到

$$
\boxed{
\begin{aligned}
\mathbf P_5(u)
={}&
\psi(u)
\left[
\frac{h^4\mathbf A_4}{24}
+
\frac{h^5(u-\tfrac12)\mathbf A_5}{120}
\right]\\
&-
\sum_{j=0}^{3}\beta_j^3(u)\mathbf z_j.
\end{aligned}
}
\tag{38}
$$

这里的 $\mathbf z_j$ 是式（25）中的三次 Bernstein 误差控制向量。式（38）保留了源曲线四阶、五阶主项与实际样条端点偏移之间的向量抵消。

## 10.2 六阶剩余的向量值上界

令

$$
\mathbf G=\mathbf f-T_5\mathbf f.
$$

由于 $T_5\mathbf f$ 在中点匹配 $\mathbf f$ 的零至五阶导数，$\mathbf G^{(4)}$ 是 $\mathbf f^{(4)}$ 相对于中点一阶 Taylor 多项式的余项。使用积分型 Taylor 余项，而不是假设向量值函数存在一个共同的拉格朗日中间点，可得

$$
\boxed{
\|\mathbf G^{(4)}(u)\|_2
\leq
\frac{M_6(I)h^6}{2}
(u-\tfrac12)^2.
}
\tag{39}
$$

其中

$$
M_6(I)
\geq
\sup_{t\in I}\|\mathbf C^{(6)}(t)\|_2.
$$

将式（39）代入非负 Peano kernel 表示，并对式（10）的核函数直接积分，得到

$$
\boxed{
\|\mathbf R_6(u)\|_2
\leq
\frac{M_6(I)h^6}{720}
u^2(1-u)^2
\left[
(u-\tfrac12)^2+\frac12
\right].
}
\tag{40}
$$

形状函数

$$
g(u)
=
u^2(1-u)^2
\left[
(u-\tfrac12)^2+\frac12
\right]
$$

在 $u=1/2$ 处达到最大值 $1/32$。因此

$$
\boxed{
\|\mathbf R_6\|_{\infty,I}
\leq
\frac{M_6(I)h^6}{23040}.
}
\tag{41}
$$

常数满足

$$
\frac1{720}\cdot\frac1{32}
=
\frac1{23040}.
$$

式（41）只控制六阶剩余项，不包含五次主误差。

## 10.3 五次 Bernstein 控制系数

将式（38）升次为五次 Bernstein 形式：

$$
\mathbf P_5(u)
=
\sum_{j=0}^{5}\beta_j^5(u)\mathbf c_j^{(5)}.
$$

其中五次控制系数为

$$
\begin{aligned}
\mathbf c_0^{(5)}
&=-\mathbf z_0,\\
\mathbf c_1^{(5)}
&=-\frac{2\mathbf z_0+3\mathbf z_1}{5},\\
\mathbf c_2^{(5)}
&=
\frac{h^4\mathbf A_4}{240}
-\frac{h^5\mathbf A_5}{2400}
-\frac{\mathbf z_0+6\mathbf z_1+3\mathbf z_2}{10},\\
\mathbf c_3^{(5)}
&=
\frac{h^4\mathbf A_4}{240}
+\frac{h^5\mathbf A_5}{2400}
-\frac{3\mathbf z_1+6\mathbf z_2+\mathbf z_3}{10},\\
\mathbf c_4^{(5)}
&=-\frac{3\mathbf z_2+2\mathbf z_3}{5},\\
\mathbf c_5^{(5)}
&=-\mathbf z_3.
\end{aligned}
\tag{42}
$$

由 Bernstein 凸包性质，

$$
\|\mathbf P_5\|_{\infty,I}
\leq
\max_{0\leq j\leq5}\|\mathbf c_j^{(5)}\|_2.
\tag{43}
$$

## 10.4 平方范数的标量 Bernstein 界

还可以利用向量控制系数的点积结构，构造更紧的标量上界：

$$
\|\mathbf P_5(u)\|_2^2
=
\sum_{\ell=0}^{10}
\beta_\ell^{10}(u)v_\ell,
\tag{44}
$$

其中

$$
\boxed{
v_\ell
=
\sum_{j=\max(0,\ell-5)}^{\min(5,\ell)}
\frac{
\binom5j\binom5{\ell-j}
}{
\binom{10}{\ell}
}
\left(
\mathbf c_j^{(5)}
\cdot
\mathbf c_{\ell-j}^{(5)}
\right).
}
\tag{45}
$$

由于十次 Bernstein 基函数非负且和为 $1$，有

$$
\|\mathbf P_5\|_{\infty,I}
\leq
\sqrt{\max_{0\leq\ell\leq10}v_\ell}.
\tag{46}
$$

于是得到可选的六阶单段认证界：

$$
\boxed{
U_6^{(0)}(I)
=
\sqrt{\max_\ell v_\ell}
+
\frac{M_6(I)h^6}{23040}.
}
\tag{47}
$$

在可靠浮点实现中，应使用 $v_\ell$ 的向上包围值计算根号参数。如果区间运算得到的最大上界为负，说明当前包围计算不能支持该步骤，应返回未能证明，而不能直接对普通浮点负数取平方根。

固定五次多项式还可以使用 de Casteljau 细分收紧 Bernstein 系数范围。该细分只改变认证计算，不改变已经生成的 B-spline。若四阶界和六阶界均已被可靠证明有效，可以取两者中的较小值作为最终上界。

六阶加强界的价值在于：当源曲线主误差与实际样条端点偏移之间存在明显抵消时，它有机会减少四阶界过于保守造成的“未能证明”。它不能把认证器变成采样器，也不能在缺乏可靠浮点包围时宣称形式化证明。

---

# 11. 复杂度、计时与实现原则

## 11.1 渐近复杂度

在固定三次次数、每个原始区间固定四个 Gauss 点、认证细分深度有固定上限的条件下：

| 模块 | 时间复杂度 | 说明 |
|---|---:|---|
| 解析先验分段 | $O(N)$ | 每段常数次解析计算 |
| 四点采样与拟合矩阵组装 | $O(N)$ | 每个采样点仅有四个非零基函数 |
| 带状 Cholesky 与回代 | $O(N)$ | 半带宽不超过 3 |
| 三点评分 | $O(N)$ | 相邻端点残差应缓存 |
| 两状态动态规划 | $O(N)$ | 每个节点至多四种状态转移 |
| 四阶逐段认证 | $O(N)$ | 每个认证区间常数规模计算 |
| 固定深度认证细分 | $O(N)$ | 细分深度上限固定 |

拟合矩阵的带宽来自三次 B-spline 的局部支撑，而不是来自圆锥螺旋线的特殊维数。三个坐标分量共用同一次矩阵分解。

## 11.2 参考实现的局部计时

已有原生 C++ 原型的局部计时如下，单位为微秒（$\mu s$）。

| 区间数 $N$ | Hermite 控制点构造 | 全单重控制点求解 | 覆盖规划器自身 | 一次混合控制点求解 |
|---:|---:|---:|---:|---:|
| 5 | 0.50 | 1.50 | 0.033 | 1.72 |
| 9 | 0.74 | 2.57 | 0.059 | 2.94 |
| 256 | 16.29 | 69.06 | 2.72 | 不需要 |
| 525 | 33.22 | 140.99 | 5.59 | 不需要 |

这些数字不包括完整分段、最终曲线对象创建、全域认证和外层接口开销，也不是任何特定 CAD 内核的端到端基准。

规划器自身的计时不能代表完整评分成本。参考实现对 256 段和 525 段使用通用 de Boor 三点扫描，评分成本分别约为 $82.5\,\mu s$ 和 $169.4\,\mu s$。即使源位置已经缓存，通用全局扫描仍然有明显开销。生产实现应复用认证过程中的端点/中点残差，并采用逐段局部求值，避免重复扫描全局曲线。

该架构的主要收益目标是控制点压缩与可靠回退。现有计时不能单独证明端到端运行速度优于任何特定基线。

## 11.3 实现与验收顺序

建议按以下顺序验证算法实现：

1. **认证器先行**：针对最终存储曲线接通可靠认证路径，分别检查全二重基线和全单重候选。
2. **全单重拟合**：在已有 `breaks` 上接入自由控制点拟合，复现细容差工况，检查目标节点、边界条件和控制点数量。
3. **规划器独立核对**：以纯数据函数接入三点评分和两状态 DP，通过小规模穷举核对边界索引、词典序目标和输出重数。
4. **混合拟合与回退**：连接一次混合拟合和 Hermite 回退分支，复现粗容差成功样本及三个失败反例。
5. **端到端基准**：在同一机器上分别记录分段、拟合、评分、认证、回退、实体创建和外层接口耗时，并与选定的基线方法比较控制点数和误差。

独立参考实现已经完成离线拟合、混合规划、有限穷举、交叉核对和高精度参考认证。上述结果只说明算法在给定测试集上的行为，不等同于任何具体软件系统的接入结论。后续工程实现仍应分别验证混合路径、可靠浮点包围和极端参数稳定性。不同实现之间的端到端对照应使用同一测试集和同一认证器。

---

# 12. 适用范围与已知边界

| 条件 | 当前结论 |
|---|---|
| 三次非有理 B-spline 输出 | 本方法的目标表示 |
| 非周期解析源曲线 | 本版算法契约 |
| $S=0$ 的圆柱极限 | 解析公式与分段框架可退化支持 |
| $H=0$ 的平面螺旋 | 解析公式与分段框架支持 |
| 正负旋向 | 通过 $\omega=\pm2\pi$ 统一处理 |
| 半径保持为正 | 当前稳定工作域 |
| 半径穿过零或参考方向越轴 | 解析模型可计算，但内核几何语义和兼容策略需单独验证 |
| 有理源截面、周期曲线 | 不属于本版曲线算法契约 |
| 曲线自交 | 位置误差认证不自动排除 |
| 扫掠实体拓扑和曲面有效性 | 不由曲线位置逼近器自动保证 |

位置误差证明只回答“输出曲线是否在同参数意义下逼近给定解析源”。它不自动保证曲线没有自交，也不自动保证后续扫掠实体的拓扑有效或曲面质量满足其他要求。

---

# 13. 可复现材料

随本文提供的 `reproduction/helix.py` 是独立的 binary64 参考实现，不依赖任何商业或专有几何内核。它用于复现解析轨迹、先验分段、全单重拟合、混合 DP、典型工况和五段反例。拟合部分使用 SciPy 的 B-spline 设计矩阵和带状线性求解器。

`reproduction/make_figures.py` 用于生成本文的四幅图：

- `conical-helix-geometry.png`
- `prior-segmentation.png`
- `dp-risk-score.png`
- `counterexample-nonmonotone.png`

核心复现命令为：

```bash
python3 reproduction/helix.py
python3 reproduction/make_figures.py
```

普通 binary64 参考实现用于说明算法行为和复现实验数据。高精度参考认证是另一条独立验证路径；不能把普通浮点采样结果和定向舍入认证结果混为同一个数值层次。

若要复现完整随机统计，还应同时归档随机种子、参数生成分布、拟合器版本、认证预算和输出日志。本文报告的统计数字是特定研究测试集上的结果；在没有完整测试清单和种子记录的情况下，不应把它们表述为任何读者都能仅凭两个脚本逐项重建的随机基准。

---

# 14. 与相关工作的关系

螺旋线逼近已有 Bézier、多项式和有理 Bézier 等研究。本文与这些工作的关系需要结合曲线类型、表示空间、参数约束和误差度量来理解。

## 14.1 圆柱螺旋的低阶 Bézier 逼近

Ahn 研究了圆柱螺旋的圆锥曲线和二次 Bézier 逼近，并分析了相应的 Hausdorff 距离上界。其对象是恒定半径的圆柱螺旋，表示形式和几何误差度量均与本文不同。本文处理的是半径随转数参数线性变化的圆锥螺旋，并以同参数位置误差作为内核验收标准。

## 14.2 五次 Bézier 与几何 Hermite 方法

Yang 研究了使用五次 Bézier 或有理五次 Bézier 曲线逼近螺旋线，通过端点曲率和 Frenet 标架条件构造高精度几何 Hermite 逼近。本文采用三次非有理 B-spline，保持整体端点位置和全局参数一阶导数，并将自由控制点拟合、内部节点重数规划与连续域误差认证组合起来。两者在次数、约束条件和参数处理方式上均不同。

## 14.3 两点 Taylor 多项式逼近

Lu 通过三角函数的两点 Taylor 展开构造圆弧和螺旋线的奇数次多项式逼近，并给出相应误差上界。本文同样利用解析导数结构，但将其用于固定网格上的三次 B-spline 构造，并进一步处理混合节点重数和最终存储曲线的全域认证。

## 14.4 本文的技术定位

本文不声称替代已有的圆柱螺旋专用方法，也不把不同误差度量下的数值结果直接作优劣排序。本文的技术重点是把以下环节放在同一个全局参数框架中：

1. 解析导数上界驱动的非均匀先验分段；
2. 固定节点上的自由控制点加权最小二乘；
3. 单重/二重内部节点的线性时间混合规划；
4. 针对最终存储曲线的同参数全域误差认证；
5. 未获证时回退到具有解析误差依据的 Hermite 基线。

其工程价值来自候选压缩与可靠回退之间的明确分工，而不是某一个单独优化器的全局最优性主张。

---

# 15. 结语

圆锥螺旋线的专用逼近不需要把所有结构都塞进一个复杂优化器。半径线性、角相位线性、轴向项线性，这些解析结构已经足以给出可计算的四阶导数包络。该包络先决定一套可解释的非均匀网格，再把控制点估计和误差认证放在同一个参数框架中。

本文方法的关键取舍是：

- 先用解析四阶界确定公共网格；
- 优先使用控制点较少的全单重三次 B-spline；
- 全单重未获证时，只尝试一次混合重数规划和重新拟合；
- 每个自由拟合候选都独立进行全域认证；
- 混合候选仍未获证时，回退到全二重 Hermite 基线；
- 若基线也无法可靠验收，则返回失败状态，不发布未证明曲线。

实验表明，在指定测试分布和固定拟合器下，一次混合规划能够补救一部分全单重候选，并减少相较 Hermite 回退的控制点总数。反例也说明，节点重数增加和最小二乘目标下降都不能保证最大位置误差单调下降。

因此，这套方法最重要的不是“用更少控制点拟合得更好”这一句概括，而是将**解析先验、有限维拟合、结构化规划和连续域认证**分成职责明确的步骤。规划器提出候选，认证器决定候选能否发布；任何经验分数和离散采样都不能越过这一边界。

后续最值得推进的方向有两个：第一，将六阶主误差界和可靠浮点包围接入实际认证器，以减少不必要的回退；第二，在保持最终全域认证不变的前提下，研究带真实误差反馈的候选选择策略。

---

# 参考文献

1. C. de Boor, *A Practical Guide to Splines*, revised edition, Springer, 2001. [Springer](https://link.springer.com/book/9780387953663).

2. L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer, 1997. [https://doi.org/10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).

3. Y. J. Ahn, “Helix approximations with conic and quadratic Bézier curves,” *Computer Aided Geometric Design*, 22(6), 551–565, 2005. [https://doi.org/10.1016/j.cagd.2005.02.003](https://doi.org/10.1016/j.cagd.2005.02.003).

4. X. Yang, “High accuracy approximation of helices by quintic curves,” *Computer Aided Geometric Design*, 20(6), 303–317, 2003. [https://doi.org/10.1016/S0167-8396(03)00074-8](https://doi.org/10.1016/S0167-8396(03)00074-8).

5. L. Lu, “On polynomial approximation of circular arcs and helices,” *Computers & Mathematics with Applications*, 63(7), 1192–1196, 2012. [https://doi.org/10.1016/j.camwa.2011.12.036](https://doi.org/10.1016/j.camwa.2011.12.036).

6. NIST Digital Library of Mathematical Functions, §3.5, “Quadrature.” [https://dlmf.nist.gov/3.5](https://dlmf.nist.gov/3.5).

7. GNU MPFR Project, *The GNU MPFR Library*. [https://www.mpfr.org/](https://www.mpfr.org/).

8. B. Randell, “System Structure for Software Fault Tolerance,” *IEEE Transactions on Software Engineering*, SE-1(2), 1975. [https://doi.org/10.1109/TSE.1975.6312842](https://doi.org/10.1109/TSE.1975.6312842).
