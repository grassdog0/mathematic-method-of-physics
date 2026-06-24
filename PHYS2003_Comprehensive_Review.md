# PHYS 2003 数学物理方法 综合复习资料

> **Mathematical Methods of Physics — Comprehensive Review**
>
> Based on the full-semester syllabus (Week 1–14), homework assignments (HW1–HW12), and lecture notes.
> 本文按照课程逻辑顺序组织，从一阶常微分方程到偏微分方程，建立完整的知识体系。

---

## 目录

1. [总方法论：先分类，再求解](#1-总方法论)
2. [常微分方程 (ODE)](#2-常微分方程-ode)
3. [从 ODE 到 PDE：逻辑链条](#3-从-ode-到-pde)
4. [偏微分方程 (PDE)](#4-偏微分方程-pde)
5. [复分析 (Complex Analysis)](#5-复分析-complex-analysis)
6. [变系数 ODE 与 Frobenius 方法](#6-变系数-ode-与-frobenius-方法)
7. [曲线坐标与分离变量法](#7-曲线坐标与分离变量法)
8. [傅里叶分析与格林函数](#8-傅里叶分析与格林函数)
9. [变分法与 Legendre 变换](#9-变分法与-legendre-变换)
10. [扰动理论与反应扩散方程](#10-扰动理论与反应扩散方程)
11. [离散动力系统](#11-离散动力系统)
12. [附录：名词对照表](#12-附录名词对照表)

---

## 1. 总方法论

### 1.1 分类框架

看到题目时，首先判断：

| 维度 | 分类 |
|------|------|
| 自变量个数 | ODE (常微分方程) vs PDE (偏微分方程) |
| 线性性 | Linear (线性) vs Nonlinear (非线性) |
| 系数 | Constant coefficient (常系数) vs Variable coefficient (变系数) |
| 定解条件 | IVP (初值问题) vs BVP (边值问题) |
| 数域 | Real (实变量) vs Complex (复变量) |

### 1.2 核心工具速查

| 工具 | 适用形式 | 关键词 |
|------|----------|--------|
| 分离变量 | $y' = f(t)g(y)$ 或 $u(x,t) = X(x)T(t)$ | 可分离、乘积形式 |
| 特征方程 | $a_n y^{(n)} + \cdots + a_0 y = 0$ | 指数试探、线性常系数 |
| 积分因子 | $y' + p(t)y = q(t)$ | 一阶线性 |
| 矩阵指数 | $\dot{\mathbf{x}} = A\mathbf{x}$ | 线性系统、Jordan 标准形 |
| 相平面分析 | $\dot{x}=f(x,y),\ \dot{y}=g(x,y)$ | 平衡点、稳定性、分岔 |
| 特征线法 | $u_t + F(x)u_x = 0$ | 一阶 PDE、守恒律 |
| 复积分 | $\oint f(z)dz$ | 柯西定理、留数、奇点 |
| Frobenius 法 | $x^2y'' + xp(x)y' + q(x)y = 0$ | 正则奇点、幂级数 |
| 本征函数展开 | Sturm–Liouville 型 | 边值问题、正交性 |
| Fourier 变换 | 全空间初值问题 | 热方程、扩散方程 |
| Green 函数 | 非齐次边值问题 | 基本解、镜像法 |
| 变分法 | 泛函极值 | Euler–Lagrange 方程 |

---

## 2. 常微分方程 (ODE)

### 2.1 一阶 ODE — 逻辑起点

#### 2.1.1 分离变量型（最简单的可解形式）

若方程可写为：

$$\frac{dy}{dt} = f(t) g(y)$$

则分离变量：

$$\int \frac{dy}{g(y)} = \int f(t)\, dt$$

**证明**：由链式法则，$\frac{d}{dt}G(y(t)) = G'(y)y'(t) = \frac{1}{g(y)} \cdot f(t)g(y) = f(t)$，其中 $G'(y) = 1/g(y)$。因此 $G(y(t)) = \int f(t)dt + C$。

#### 2.1.2 一阶线性齐次 ODE

$$y' + p(t)y = 0$$

**推导**：这是分离变量的特例（$f(t) = -p(t), g(y) = y$）：

$$\frac{dy}{y} = -p(t)dt \quad\Rightarrow\quad \ln|y| = -\int p(t)dt + C \quad\Rightarrow\quad y(t) = C\exp\left(-\int p(t)dt\right)$$

**核心洞察**：齐次方程的通解 = 常数 × $\exp\left(-\int p(t)dt\right)$。这是下面一切推广的基础。

#### 2.1.3 一阶线性非齐次 ODE — 积分因子法

$$y' + p(t)y = q(t)$$

**方法**：引入**积分因子** (integrating factor)：

$$\mu(t) = \exp\left(\int p(t)dt\right) > 0$$

**关键观察**：$\mu(t)$ 恰好满足 $\mu'(t) = p(t)\mu(t)$（它是齐次方程的一个特解）。

乘以 $\mu(t)$ 后：

$$\mu y' + \mu p y = \mu q$$

左边是乘积的导数：

$$\frac{d}{dt}(\mu y) = \mu y' + \mu' y = \mu y' + \mu p y = \mu q$$

因此：

$$\mu(t)y(t) = \int \mu(t)q(t)dt + C$$

$$y(t) = \frac{1}{\mu(t)}\left(\int \mu(t)q(t)dt + C\right)$$

**结构**：$y(t) = \underbrace{y_h(t)}_{\text{齐次通解}} + \underbrace{y_p(t)}_{\text{特解}}$

其中 $y_h(t) = \frac{C}{\mu(t)}$ 是齐次方程的通解，$y_p(t) = \frac{1}{\mu(t)}\int \mu(t)q(t)dt$ 是非齐次方程的一个特解。

**这就是整个线性 ODE 理论的微观缩影**：非齐次解 = 齐次通解 + 特解。这一原理在高阶 ODE、ODE 系统和 PDE 中反复出现。

#### 2.1.4 Logistic 方程（非线性可分离的典型）

$$\frac{dX}{dt} = rX\left(1 - \frac{X}{K}\right)$$

**求解**：

$$\frac{dX}{X(1 - X/K)} = r\,dt \quad\Rightarrow\quad \left(\frac{1}{X} + \frac{1/K}{1 - X/K}\right)dX = r\,dt$$

积分得：

$$\ln\left(\frac{X}{K-X}\right) = rt + C \quad\Rightarrow\quad \frac{X}{K-X} = Ae^{rt}$$

利用 $X(0) = X_0$ 得 $A = \frac{X_0}{K - X_0}$，因此：

$$X(t) = \frac{X_0 K e^{rt}}{K + X_0(e^{rt} - 1)}$$

**关键性质**：
- $\lim_{t\to\infty} X(t) = K$（环境容纳量）
- S 形曲线：初期近似指数增长，后期趋于饱和
- 若 $r$ 替换为 $-a$ 且 $K = a/b$，则 $\lim_{t\to\infty} X(t) = 0$

---

### 2.2 高阶线性常系数齐次 ODE

#### 2.2.1 指数试探法 (Exponential Ansatz)

对 $n$ 阶齐次方程：

$$a_n y^{(n)} + a_{n-1} y^{(n-1)} + \cdots + a_1 y' + a_0 y = 0$$

设 $y = e^{\lambda t}$，代入得特征多项式：

$$a_n \lambda^n + a_{n-1} \lambda^{n-1} + \cdots + a_1 \lambda + a_0 = 0$$

**为什么指数试探有效？**

设 $D = \frac{d}{dt}$ 为微分算子，则方程可写为 $P(D)y = 0$，其中 $P(\lambda) = \sum a_i \lambda^i$。对于 $e^{\lambda t}$：

$$D^k e^{\lambda t} = \lambda^k e^{\lambda t} \quad\Rightarrow\quad P(D)e^{\lambda t} = P(\lambda)e^{\lambda t}$$

因此 $P(D)e^{\lambda t} = 0 \iff P(\lambda) = 0$。特征值 $\lambda$ 就是多项式 $P$ 的根。

**线性叠加**：若 $\lambda_1, \ldots, \lambda_m$ 是不同的根，则 $y(t) = \sum c_i e^{\lambda_i t}$ 也是解（由线性性）。

#### 2.2.2 二阶齐次方程的完整分类

对 $a\ddot{x} + b\dot{x} + cx = 0$（$a > 0$），特征方程 $a\lambda^2 + b\lambda + c = 0$。

**情况 1：$\Delta = b^2 - 4ac > 0$（过阻尼 / Overdamped）**

两个不相等的实根 $\lambda_{1,2} = \frac{-b \pm \sqrt{b^2 - 4ac}}{2a}$：

$$x(t) = Ae^{\lambda_1 t} + Be^{\lambda_2 t}$$

由初始条件 $x(0), \dot{x}(0)$ 确定：
$$A + B = x(0), \quad A\lambda_1 + B\lambda_2 = \dot{x}(0)$$

**情况 2：$\Delta = 0$（临界阻尼 / Critically damped）**

重根 $\lambda = -\frac{b}{2a}$。除 $e^{\lambda t}$ 外还需要第二个线性无关解。

**关键技巧**：设 $x(t) = u(t)e^{\lambda t}$，代入方程：

$$\begin{aligned}
\dot{x} &= (\dot{u} + \lambda u)e^{\lambda t} \\
\ddot{x} &= (\ddot{u} + 2\lambda \dot{u} + \lambda^2 u)e^{\lambda t}
\end{aligned}$$

代入 $a\ddot{x} + b\dot{x} + cx = 0$ 并利用 $\lambda = -b/(2a)$（重根条件）：

$$a(\ddot{u} + 2\lambda\dot{u} + \lambda^2 u) + b(\dot{u} + \lambda u) + cu = 0$$

由于 $\lambda$ 满足 $2a\lambda + b = 0$ 和 $a\lambda^2 + b\lambda + c = 0$，化简得 $\ddot{u} = 0$，即 $u(t) = A + Bt$。

因此：

$$x(t) = (A + Bt)e^{\lambda t}$$

**情况 3：$\Delta < 0$（欠阻尼 / Underdamped）**

共轭复根 $\lambda_{1,2} = -\frac{b}{2a} \pm i\omega$，其中 $\omega = \frac{\sqrt{4ac - b^2}}{2a}$：

$$\begin{aligned}
x(t) &= e^{-\frac{b}{2a}t}\left(Ae^{i\omega t} + Be^{-i\omega t}\right) \\
&= e^{-\frac{b}{2a}t}\left(C\cos\omega t + D\sin\omega t\right)
\end{aligned}$$

由 Euler 公式 $e^{i\theta} = \cos\theta + i\sin\theta$。

#### 2.2.3 能量耗散（物理意义）

定义"能量"函数：

$$E(t) = \frac{1}{2}a\dot{x}^2 + \frac{1}{2}cx^2$$

则：

$$\frac{dE}{dt} = a\dot{x}\ddot{x} + cx\dot{x} = \dot{x}(a\ddot{x} + cx) = -b\dot{x}^2 \leq 0$$

**结论**：阻尼项 $b\dot{x}$ 使能量单调减少。$E(t)$ 可以判断稳定性和长时间衰减行为而不必完全求解。

物理上，$\frac{1}{2}a\dot{x}^2$ 是动能，$\frac{1}{2}cx^2$ 是势能。

---

### 2.3 高阶非齐次方程

#### 2.3.1 叠加原理

若 $y_p$ 是非齐次方程的特解，$\{y_1, \ldots, y_n\}$ 是齐次方程的 $n$ 个线性无关解（基本解组），则非齐次方程的通解为：

$$y(t) = \sum_{i=1}^n c_i y_i(t) + y_p(t)$$

**证明**：若 $y_1, y_2$ 都是非齐次方程的解，则 $y_1 - y_2$ 满足齐次方程。因此任意非齐次解可表示为特解 + 齐次解。

#### 2.3.2 待定系数法

$L[y] = a_n y^{(n)} + \cdots + a_0 y$，若 $f(t)$ 是指数、多项式、正弦或它们的乘积，可猜测 $y_p$ 的形式。

**通用原则**：$y_p$ 的形式 $= f(t)$ 的形式 × $t^m$，其中 $m$ 是特征根的重数（若出现共振）。

#### 2.3.3 常数变易法 (Variation of Parameters)

设齐次方程的基本解组为 $\{y_1, \ldots, y_n\}$，非齐次方程 $Ly = f(t)$ 的通解可设为：

$$y_p(t) = \sum_{i=1}^n u_i(t) y_i(t)$$

通过解线性方程组确定 $u_i'(t)$：

$$\begin{pmatrix}
y_1 & y_2 & \cdots & y_n \\
y_1' & y_2' & \cdots & y_n' \\
\vdots & \vdots & \ddots & \vdots \\
y_1^{(n-1)} & y_2^{(n-1)} & \cdots & y_n^{(n-1)}
\end{pmatrix}
\begin{pmatrix} u_1' \\ u_2' \\ \vdots \\ u_n' \end{pmatrix}
=
\begin{pmatrix} 0 \\ 0 \\ \vdots \\ f(t)/a_n \end{pmatrix}$$

其中 $W = \det(\text{系数矩阵})$ 是 Wronskian。由 Cramer 法则：

$$u_i'(t) = \frac{W_i(t)}{W(t)} \cdot \frac{f(t)}{a_n}$$

---

### 2.4 线性 ODE 系统

#### 2.4.1 一阶化：从 $n$ 阶 ODE 到 $n$ 维一阶系统

二阶 ODE $a\ddot{x} + b\dot{x} + cx = 0$ 可化为一阶系统：

令 $\mathbf{x} = \begin{pmatrix} x \\ \dot{x} \end{pmatrix}$，则：

$$\frac{d\mathbf{x}}{dt} = \begin{pmatrix} 0 & 1 \\ -c/a & -b/a \end{pmatrix} \mathbf{x}$$

更一般地，$n$ 阶 ODE $\to$ $n$ 维一阶系统是标准操作。

#### 2.4.2 矩阵指数

对 $\dot{\mathbf{x}} = A\mathbf{x}$（$A$ 是常矩阵），解为：

$$\mathbf{x}(t) = e^{At}\mathbf{x}(0)$$

其中矩阵指数定义为：

$$e^{At} = I + At + \frac{A^2 t^2}{2!} + \frac{A^3 t^3}{3!} + \cdots$$

**验证**：$\frac{d}{dt}e^{At} = A + A^2 t + \frac{A^3 t^2}{2!} + \cdots = A e^{At}$

#### 2.4.3 Jordan 分解

若 $A = \lambda I + N$，其中 $N$ 是幂零矩阵（$N^k = 0$），则：

$$\begin{aligned}
e^{At} &= e^{(\lambda I + N)t} = e^{\lambda t I} \cdot e^{Nt} \\
&= e^{\lambda t} I \cdot \left(I + Nt + \frac{N^2 t^2}{2!} + \cdots + \frac{N^{k-1} t^{k-1}}{(k-1)!}\right)
\end{aligned}$$

**例**：$A = \begin{pmatrix} \lambda & 1 & 0 \\ 0 & \lambda & 1 \\ 0 & 0 & \lambda \end{pmatrix}$，$N = \begin{pmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 0 & 0 & 0 \end{pmatrix}$，$N^2 = \begin{pmatrix} 0 & 0 & 1 \\ 0 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}$，$N^3 = 0$。

$$e^{At} = e^{\lambda t} \begin{pmatrix} 1 & t & t^2/2 \\ 0 & 1 & t \\ 0 & 0 & 1 \end{pmatrix}$$

这解释了重根情况下为什么会出现 $t^m e^{\lambda t}$ 形式的解。

#### 2.4.4 Wronskian 与体积变化

设 $X(t)$ 是基本矩阵（每一列是一个线性无关解），满足 $X'(t) = A(t)X(t)$。令 $W(t) = \det X(t)$。

**Liouville 公式**：

$$\frac{dW}{dt} = \operatorname{tr}(A(t)) \cdot W(t)$$

$$W(t) = W(t_0) \exp\left(\int_{t_0}^t \operatorname{tr}A(s)\, ds\right)$$

**证明**：利用 Jacobi 公式 $\frac{d}{dt}\det B = \det B \cdot \operatorname{tr}(B^{-1}\frac{dB}{dt})$。

取 $B = X(t)$，则 $X^{-1}X' = X^{-1}AX = A$（相似变换保迹），故 $\operatorname{tr}(X^{-1}X') = \operatorname{tr}(A)$。

**物理解释**：迹 $\operatorname{tr}A$ 控制相空间体积的局部伸缩率。

**一个重要推论**：若 $\operatorname{tr}A = 0$（如 Hamiltonian 系统），则相空间体积守恒（Liouville 定理）。

#### 2.4.5 离散系统的类比：递推关系

对 $x_{n+1} = a x_n + b x_{n-1}$，写为矩阵形式：

$$\begin{pmatrix} x_{n+1} \\ x_n \end{pmatrix} = \begin{pmatrix} a & b \\ 1 & 0 \end{pmatrix} \begin{pmatrix} x_n \\ x_{n-1} \end{pmatrix}$$

特征值为 $\lambda_{1,2} = \frac{a \pm \sqrt{a^2 + 4b}}{2}$。

- 若 $\lambda_1 \neq \lambda_2$：$x_n = A\lambda_1^n + B\lambda_2^n$
- 若 $\lambda_1 = \lambda_2$：$x_n = (C + Dn)\lambda^n$

---

### 2.5 非线性 ODE 与定性分析

#### 2.5.1 平衡点与线性化

对平面系统：

$$\dot{x} = f(x,y), \quad \dot{y} = g(x,y)$$

**平衡点**满足 $f(x_*, y_*) = 0$ 且 $g(x_*, y_*) = 0$。

在平衡点附近做 Taylor 展开（令 $u = x - x_*, v = y - y_*$）：

$$\begin{pmatrix} \dot{u} \\ \dot{v} \end{pmatrix} = J(x_*, y_*) \begin{pmatrix} u \\ v \end{pmatrix} + \text{高阶项}$$

其中 Jacobian 矩阵：

$$J = \begin{pmatrix} f_x & f_y \\ g_x & g_y \end{pmatrix}$$

**Hartman–Grobman 定理**（核心思想）：若平衡点的 Jacobian 没有零实部特征值（双曲平衡点），则非线性系统在平衡点附近的相图拓扑等价于其线性化系统。

#### 2.5.2 稳定性分类（二维）

特征值 $\lambda_{1,2} = \frac{\tau \pm \sqrt{\tau^2 - 4\Delta}}{2}$，其中 $\tau = \operatorname{tr}J, \Delta = \det J$。

| 条件 | 类型 | 相图 |
|------|------|------|
| $\Delta < 0$ | 鞍点 (Saddle) | 不稳定 |
| $\Delta > 0, \tau < 0, \tau^2 > 4\Delta$ | 稳定结点 (Stable node) | 指数衰减 |
| $\Delta > 0, \tau > 0, \tau^2 > 4\Delta$ | 不稳定结点 (Unstable node) | 指数增长 |
| $\Delta > 0, \tau < 0, \tau^2 < 4\Delta$ | 稳定螺旋 (Stable spiral) | 振荡衰减 |
| $\Delta > 0, \tau > 0, \tau^2 < 4\Delta$ | 不稳定螺旋 (Unstable spiral) | 振荡增长 |
| $\Delta > 0, \tau = 0$ | 中心 (Center) | 周期轨道 |

#### 2.5.3 分岔 (Bifurcation)

**鞍结分岔**的典型：$\dot{x} = x^2 + \lambda$

- $\lambda < 0$：无实平衡点
- $\lambda = 0$：一个半稳定平衡点 $x = 0$
- $\lambda > 0$：两个平衡点 $x = \pm\sqrt{\lambda}$

在 $\lambda = 0$ 处，相图拓扑发生变化。

**临界慢化 (Critical slowing down)**：当系统接近分岔点时，特征值趋于零，恢复平衡的速度变慢。

#### 2.5.4 捕食者-猎物模型 (Predator-Prey / Lotka–Volterra)

$$\begin{cases}
\dot{u} = \gamma u(v - 1) \\
\dot{v} = v(1 - u)
\end{cases}$$

**守恒量**：由 $\frac{du}{dv} = \frac{\gamma u(v-1)}{v(1-u)}$ 分离变量得：

$$u e^{-u} v^\gamma e^{-\gamma v} = K$$

在 $(1,1)$ 附近 Taylor 展开得到椭圆轨道（中心型平衡点）。

---

## 3. 从 ODE 到 PDE

> 这是课程最重要的逻辑链条：离散模型 $\to$ 连续极限 $\to$ PDE。

### 3.1 逻辑链条总览

$$\boxed{\begin{aligned}
&\text{离散递推} \xrightarrow{\Delta t \to 0} \text{一阶 ODE} \xrightarrow{\text{高阶化}} \text{高阶 ODE} \\
&\text{离散空间格点} \xrightarrow{\Delta x \to 0} \text{连续空间} \xrightarrow{\text{耦合 ODE 系统}} \text{PDE}
\end{aligned}}$$

### 3.2 随机游走 $\to$ 扩散方程

这是从离散到连续的最经典推导。

#### 3.2.1 离散模型

考虑一维随机游走：每一步 $\Delta t$ 时间内，粒子以概率 $1/2$ 向左或向右移动 $\Delta x$。

设 $P_{m\Delta x}(n\Delta t)$ 为 $t = n\Delta t$ 时粒子在位置 $x = m\Delta x$ 的概率，则：

$$P_{m\Delta x}((n+1)\Delta t) = \frac{1}{2}P_{(m-1)\Delta x}(n\Delta t) + \frac{1}{2}P_{(m+1)\Delta x}(n\Delta t)$$

#### 3.2.2 连续极限

两边减去 $P_{m\Delta x}(n\Delta t)$：

$$\frac{P_{m\Delta x}((n+1)\Delta t) - P_{m\Delta x}(n\Delta t)}{\Delta t} = \frac{(\Delta x)^2}{2\Delta t} \cdot \frac{P_{(m+1)\Delta x} - 2P_{m\Delta x} + P_{(m-1)\Delta x}}{(\Delta x)^2}$$

在 $\Delta t \to 0, \Delta x \to 0$ 且 $D = \frac{(\Delta x)^2}{2\Delta t}$ 保持有限的极限下：

$$\boxed{\frac{\partial P}{\partial t} = D\frac{\partial^2 P}{\partial x^2}}$$

这就是**扩散方程**（热传导方程）。

#### 3.2.3 概率解释

$P_{m\Delta x}(n\Delta t)$ 是二项分布：$a$ 步向右，$b$ 步向左，$a+b=n$，$m = a-b$：

$$P_{m\Delta x}(n\Delta t) = \frac{1}{2^n}\binom{n}{\frac{n+m}{2}} \quad (n-m \text{ 为偶数})$$

当 $n \to \infty$ 时，由 De Moivre–Laplace 中心极限定理，这趋于正态分布——恰与扩散方程的基本解一致。

### 3.3 一阶 PDE 与特征线法

#### 3.3.1 输运方程

$$\frac{\partial v}{\partial t} + F(x)\frac{\partial v}{\partial x} = 0$$

沿特征线 $\frac{dx}{dt} = F(x)$，$v$ 保持常数。

**证明**：设 $y(t;z)$ 是 $\frac{dy}{dt} = F(y), y(0;z) = z$ 的解。则 $v(x,t) = v_0(y(-t;x))$ 是 PDE 的解。

验证：令 $Q(t;z) = \frac{\partial y}{\partial t} - F(z)\frac{\partial y}{\partial z}$，则 $Q(0;z) = F(z) - F(z) = 0$。

$$\frac{\partial Q}{\partial t} = F'(y)\frac{\partial y}{\partial t} - F(z)\frac{\partial}{\partial t}\left(\frac{\partial y}{\partial z}\right) = F'(y)Q$$

由于 $Q(0;z) = 0$，ODE 的唯一性保证 $Q(t;z) = 0$，即 $\frac{\partial y}{\partial t} = F(z)\frac{\partial y}{\partial z}$。

#### 3.3.2 守恒律

$$\frac{\partial u}{\partial t} + \frac{\partial}{\partial x}(F(x)u) = 0$$

**关键区别**：
- 输运方程：**沿特征线** $v$ 保持常数（信息沿特征线传播）
- 守恒律：**总量** $\int u\,dx$ 保持守恒（质量/概率守恒）

**解的形式**：若 $u(x,0) = u_0(x)$，则 $u(x,t) = u_0(y(-t;x)) \cdot \frac{\partial y(-t;x)}{\partial x}$。

其中 $\frac{\partial y}{\partial x}$ 是特征线的 Jacobian，反映"体积"变化对密度的影响。

### 3.4 耦合振子 $\to$ 波动方程

考虑一维耦合谐振子链。设 $u_n(t)$ 为第 $n$ 个质点的位移，相邻质点间有弹性力：

$$m\ddot{u}_n = k(u_{n+1} - 2u_n + u_{n-1})$$

令 $\Delta x$ 为相邻质点间距，$u(x_n, t) = u_n(t)$：

$$m\frac{\partial^2 u}{\partial t^2} = k(\Delta x)^2 \frac{u(x+\Delta x) - 2u(x) + u(x-\Delta x)}{(\Delta x)^2}$$

取连续极限 $\Delta x \to 0$ 且 $a^2 = \frac{k(\Delta x)^2}{m}$ 保持有限：

$$\boxed{\frac{\partial^2 u}{\partial t^2} = a^2 \frac{\partial^2 u}{\partial x^2}}$$

这就是**波动方程**。

---

## 4. 偏微分方程 (PDE)

### 4.1 二阶 PDE 的分类

一般二阶线性 PDE（两变量）：

$$A u_{xx} + 2B u_{xy} + C u_{yy} + D u_x + E u_y + F u = G$$

由判别式 $\Delta = B^2 - AC$：

| 类型 | 判别式 | 标准例 | 特征 |
|------|--------|--------|------|
| 椭圆型 (Elliptic) | $B^2 - AC < 0$ | $\nabla^2 u = 0$ | 边值问题，无时间方向 |
| 抛物型 (Parabolic) | $B^2 - AC = 0$ | $u_t = D u_{xx}$ | 扩散/热传导，不可逆 |
| 双曲型 (Hyperbolic) | $B^2 - AC > 0$ | $u_{tt} = a^2 u_{xx}$ | 波动，可逆，有限传播速度 |

### 4.2 扩散方程 (Heat/Diffusion Equation)

$$\frac{\partial u}{\partial t} = D\frac{\partial^2 u}{\partial x^2}$$

#### 4.2.1 基本解 (Fundamental Solution)

$$G(x,t) = \frac{1}{\sqrt{4\pi D t}} \exp\left(-\frac{x^2}{4Dt}\right), \quad t > 0$$

**验证它满足 PDE**：

$$G_t = \frac{1}{\sqrt{4\pi D}}\left(-\frac{1}{2}t^{-3/2} + \frac{x^2}{4D}t^{-5/2}\right)\exp\left(-\frac{x^2}{4Dt}\right)$$

$$G_{xx} = D \cdot G_t \quad \text{(直接计算可验证)}$$

**性质**：
1. $G(x,t) > 0$ for all $x, t > 0$
2. $\int_{-\infty}^{\infty} G(x,t) dx = 1$（概率守恒）
3. $\lim_{t \to 0^+} G(x,t) = \delta(x)$（在分布意义下）

**证明 $\lim_{t \to 0^+}$ 趋于 $\delta$ 函数**：

对任意光滑测试函数 $g$：

$$\begin{aligned}
\int g(x) G(x,t) dx &= \frac{1}{\sqrt{\pi}} \int g(\sqrt{4Dt}\,y) e^{-y^2} dy \\
&= \frac{1}{\sqrt{\pi}} \sum_{n=0}^{\infty} \frac{g^{(n)}(0)}{n!} (4Dt)^{n/2} \int y^n e^{-y^2} dy
\end{aligned}$$

利用 $\int y^{2k+1}e^{-y^2}dy = 0$ 和 $\int y^{2k}e^{-y^2}dy = \frac{\sqrt{\pi}}{2^k}\frac{(2k)!}{k!}$：

$$\lim_{t \to 0} \int g(x) G(x,t) dx = \sum_{k=0}^{\infty} \frac{g^{(2k)}(0)}{k!} (Dt)^k \to g(0)$$

#### 4.2.2 卷积表示

若 $u(x,0) = u_0(x)$，则：

$$\boxed{u(x,t) = \int_{-\infty}^{\infty} u_0(x') G(x-x',t)\, dx'}$$

这称为 Poisson 积分公式。其满足 PDE 的原因是 $G_t = DG_{xx}$ 且积分和微分可交换。

### 4.3 波动方程 (Wave Equation)

$$\frac{\partial^2 u}{\partial t^2} = a^2 \frac{\partial^2 u}{\partial x^2}$$

#### 4.3.1 特征坐标法

波方程可写为 $(\partial_t - a\partial_x)(\partial_t + a\partial_x)u = 0$。

令 $\xi = x - at, \eta = x + at$，$u(x,t) = U(\xi,\eta)$：

$$\begin{aligned}
u_t &= -aU_\xi + aU_\eta \\
u_{tt} &= a^2U_{\xi\xi} - 2a^2U_{\xi\eta} + a^2U_{\eta\eta} \\
u_x &= U_\xi + U_\eta \\
u_{xx} &= U_{\xi\xi} + 2U_{\xi\eta} + U_{\eta\eta}
\end{aligned}$$

代入 $u_{tt} - a^2 u_{xx} = 0$：

$$-4a^2 U_{\xi\eta} = 0 \quad\Rightarrow\quad U_{\xi\eta} = 0$$

因此 $U(\xi,\eta) = F(\xi) + G(\eta)$，即：

$$u(x,t) = F(x - at) + G(x + at)$$

$F$ 代表右行波，$G$ 代表左行波。

#### 4.3.2 d'Alembert 公式

给定初始条件 $u(x,0) = g(x), u_t(x,0) = h(x)$：

$$\boxed{u(x,t) = \frac{1}{2}\left[g(x-at) + g(x+at)\right] + \frac{1}{2a}\int_{x-at}^{x+at} h(z)\, dz}$$

**验证**：直接代入 $t=0$ 检查初始条件，并验证满足波方程（$F(x-at)$ 和 $G(x+at)$ 形式叠加）。

#### 4.3.3 半轴问题与边界反射

**固定端** $u(0,t) = 0$（Dirichlet）：将 $g, h$ **奇延拓**到全实轴。

**自由端** $u_x(0,t) = 0$（Neumann）：将 $g, h$ **偶延拓**到全实轴。

**物理意义**：固定端反射时波形反相（奇延拓对应相位翻转），自由端反射时波形不变（偶延拓对应无翻转）。

### 4.4 一阶 PDE 特征线法的完整理论

对线性一阶 PDE：

$$a(x,y)u_x + b(x,y)u_y = c(x,y)u + d(x,y)$$

**特征线方程**：$\frac{dx}{a} = \frac{dy}{b}$

沿特征线，PDE 化为 ODE：$\frac{du}{ds} = c u + d$（其中 $s$ 是沿特征线的参数）。

---

## 5. 复分析 (Complex Analysis)

### 5.1 复数基础

$z = x + iy$，$|z|^2 = z\bar{z} = x^2 + y^2$。

**Euler 公式**：$e^{i\theta} = \cos\theta + i\sin\theta$

**复序列极限**：$\lim_{n\to\infty} z_n = a$ 定义为 $\forall \epsilon > 0, \exists N$ such that $|z_n - a| < \epsilon$ for all $n \geq N$。

极限运算保持加法和乘法：

$$\lim(z_n + w_n) = \lim z_n + \lim w_n, \quad \lim(z_n w_n) = \lim z_n \cdot \lim w_n$$

### 5.2 解析函数与 Cauchy–Riemann 方程

若 $f(z) = u(x,y) + iv(x,y)$ 在某点的复导数存在：

$$f'(z) = \lim_{\Delta z \to 0} \frac{f(z + \Delta z) - f(z)}{\Delta z}$$

则必须满足 **Cauchy–Riemann 方程**：

$$\boxed{\frac{\partial u}{\partial x} = \frac{\partial v}{\partial y}, \quad \frac{\partial u}{\partial y} = -\frac{\partial v}{\partial x}}$$

**证明**：沿实轴逼近 $(\Delta z = \Delta x)$ 和沿虚轴逼近 $(\Delta z = i\Delta y)$ 必须给出相同的极限。

沿实轴：$f'(z) = u_x + iv_x$
沿虚轴：$f'(z) = \frac{u_y + iv_y}{i} = v_y - iu_y$

两者相等 $\Rightarrow u_x = v_y, u_y = -v_x$。

#### 5.2.1 极坐标 CR 方程

设 $f(re^{i\theta}) = u(r,\theta) + iv(r,\theta) = R(r,\theta)e^{i\Theta(r,\theta)}$，则 CR 方程为：

$$\frac{\partial u}{\partial r} = \frac{1}{r}\frac{\partial v}{\partial \theta}, \quad \frac{1}{r}\frac{\partial u}{\partial \theta} = -\frac{\partial v}{\partial r}$$

#### 5.2.2 调和函数与共轭

若 $f = u + iv$ 解析，则 $u_{xx} + u_{yy} = 0$ 和 $v_{xx} + v_{yy} = 0$（由 CR 方程交叉求导）。

已知 $u$，求共轭调和函数 $v$ 的方法：

$$v(x,y) = \int_{(x_0,y_0)}^{(x,y)} (-u_y dx + u_x dy) + C$$

**例**：$u = x^3 - 3xy^2$，则 $u_x = 3x^2 - 3y^2, u_y = -6xy$。

由 $v_y = u_x = 3x^2 - 3y^2$ 得 $v = 3x^2y - y^3 + \phi(x)$。

由 $v_x = -u_y = 6xy$ 得 $6xy + \phi'(x) = 6xy$，故 $\phi'(x) = 0$。

因此 $v = 3x^2y - y^3 + C$，即 $f(z) = z^3 + iC$。

#### 5.2.3 解析函数的几何意义

在 $f'(z_0) \neq 0$ 处，$f$ 是共形映射（保角变换），因为 $\nabla u \cdot \nabla v = 0$ 且 $|\nabla u| = |\nabla v|$（由 CR 方程）。

**证明 $\nabla u \perp \nabla v$**：

$\nabla u \cdot \nabla v = u_x v_x + u_y v_y = u_x(-u_y) + u_y(u_x) = 0$

---

### 5.3 支点与多值函数

#### 5.3.1 支点 (Branch Point)

$f(z) = \sqrt{z-a}$：绕 $a$ 一周，$\theta \to \theta + 2\pi$，$f \to -f$，不回到原值。因此 $a$ 和 $\infty$ 都是支点。

**证明**：令 $z - a = re^{i\theta}$，则 $f = \sqrt{r}e^{i\theta/2}$。绕一周：$\theta \to \theta + 2\pi$，$f \to \sqrt{r}e^{i(\theta+2\pi)/2} = -\sqrt{r}e^{i\theta/2}$。

对于 $\infty$：令 $t = 1/z$，$f = \sqrt{1/t - a} = \sqrt{1-at}/\sqrt{t}$。$t$ 绕 $0$ 一周，分母变号。

#### 5.3.2 孤立奇点分类

在 Laurent 展开 $f(z) = \sum_{n=-\infty}^{\infty} a_n(z-z_0)^n$ 中：

- **可去奇点**：无负幂项（$a_n = 0$ for all $n < 0$）
- **$m$ 阶极点**：$a_{-m} \neq 0$ 且 $a_n = 0$ for all $n < -m$
- **本性奇点**：有无穷多负幂项

### 5.4 复积分与 Cauchy 理论

#### 5.4.1 Cauchy 积分定理

若 $f$ 在单连通区域 $G$ 内解析，$\gamma$ 是 $G$ 内的一条可缩闭曲线，则：

$$\oint_\gamma f(z)\,dz = 0$$

#### 5.4.2 Cauchy 积分公式

若 $f$ 在简单闭曲线 $\gamma$ 内解析且连续到边界，则对 $\gamma$ 内任意 $z_0$：

$$\boxed{f(z_0) = \frac{1}{2\pi i}\oint_\gamma \frac{f(z)}{z-z_0}\,dz}$$

更一般地：

$$\boxed{f^{(n)}(z_0) = \frac{n!}{2\pi i}\oint_\gamma \frac{f(z)}{(z-z_0)^{n+1}}\,dz}$$

**重要推论**：解析函数是无限次可微的！

#### 5.4.3 Cauchy 不等式

若 $|f(z)| \leq M$ on $|z - z_0| = r$，则：

$$|f^{(n)}(z_0)| \leq \frac{n! M}{r^n}$$

**证明**：由 Cauchy 积分公式直接估计：

$$|f^{(n)}(z_0)| = \left|\frac{n!}{2\pi i}\oint \frac{f(z)}{(z-z_0)^{n+1}}dz\right| \leq \frac{n!}{2\pi} \cdot \frac{M}{r^{n+1}} \cdot 2\pi r = \frac{n!M}{r^n}$$

#### 5.4.4 Liouville 定理

若整函数（在整个复平面解析）有界，则必为常数。

**证明**：对任意 $z_0$，由 Cauchy 不等式 $|f'(z_0)| \leq M/R$。令 $R \to \infty$，得 $f'(z_0) = 0$。因 $z_0$ 任意，$f$ 为常数。

#### 5.4.5 最大模原理 (Maximum Modulus Principle)

若 $f$ 在区域 $G$ 内解析且不恒为常数，则 $|f(z)|$ 在 $G$ 内部取不到最大值（最大值必在边界上）。

**证明**：由 Cauchy 积分公式的均值性质：

$$f(z_0) = \frac{1}{2\pi}\int_0^{2\pi} f(z_0 + re^{i\theta})\,d\theta$$

取绝对值：$|f(z_0)| \leq \max_\theta |f(z_0 + re^{i\theta})|$。

### 5.5 级数展开

#### 5.5.1 Taylor 级数

若 $f$ 在 $|z - z_0| < R$ 内解析：

$$f(z) = \sum_{n=0}^{\infty} a_n (z - z_0)^n, \quad a_n = \frac{f^{(n)}(z_0)}{n!}$$

#### 5.5.2 Laurent 级数

在环域 $r < |z - z_0| < R$ 内：

$$f(z) = \sum_{n=-\infty}^{\infty} a_n (z - z_0)^n, \quad a_n = \frac{1}{2\pi i}\oint \frac{f(z)}{(z-z_0)^{n+1}}\,dz$$

**关键**：同一种函数在不同区域有不同的 Laurent 展开。先确定区域再展开！

**例**：$f(z) = \frac{1}{z(z-1)}$

在 $0 < |z| < 1$：
$$f(z) = \frac{1}{z-1} - \frac{1}{z} = -\frac{1}{z} - \sum_{n=0}^{\infty} z^n$$

在 $|z| > 1$：
$$f(z) = -\frac{1}{z} + \frac{1}{z}\cdot\frac{1}{1-1/z} = -\frac{1}{z} + \sum_{n=0}^{\infty} z^{-n-1}$$

### 5.6 留数定理

#### 5.6.1 留数定义

$f$ 在孤立奇点 $z_0$ 处的留数是 Laurent 展开中 $(z-z_0)^{-1}$ 的系数：

$$\operatorname{Res}(f, z_0) = a_{-1}$$

#### 5.6.2 留数定理

若 $\gamma$ 是简单闭曲线，内部奇点为 $a_1, \ldots, a_m$，则：

$$\boxed{\oint_\gamma f(z)\,dz = 2\pi i \sum_{k=1}^m \operatorname{Res}(f, a_k)}$$

#### 5.6.3 留数计算方法

**一阶极点**：若 $f(z) = \frac{P(z)}{Q(z)}$，$Q(a) = 0$，$Q'(a) \neq 0$，$P(a) \neq 0$：

$$\boxed{\operatorname{Res}(f, a) = \frac{P(a)}{Q'(a)}}$$

**证明**：$\lim_{z \to a}(z-a)f(z) = \lim_{z \to a} \frac{P(z)}{(Q(z)-Q(a))/(z-a)} = \frac{P(a)}{Q'(a)}$。

**$m$ 阶极点**：

$$\boxed{\operatorname{Res}(f, a) = \frac{1}{(m-1)!}\lim_{z \to a}\frac{d^{m-1}}{dz^{m-1}}\left[(z-a)^m f(z)\right]}$$

### 5.7 共形映射中的双曲函数

$$\sin(ix) = i\sinh x, \quad \cos(ix) = \cosh x, \quad \tan(ix) = i\tanh x$$

$$\arctan(iy) = \frac{i}{2}\ln\left(\frac{1+y}{1-y}\right)$$

---

## 6. 变系数 ODE 与 Frobenius 方法

### 6.1 Euler–Cauchy 方程

$$x^2 y'' + p_1 x y' + p_0 y = 0$$

**解法**：令 $x = e^t$（即 $t = \ln x$），则：

$$\frac{dy}{dx} = e^{-t}\frac{dy}{dt}, \quad \frac{d^2y}{dx^2} = e^{-2t}\left(\frac{d^2y}{dt^2} - \frac{dy}{dt}\right)$$

代入原方程化为常系数方程：

$$\frac{d^2y}{dt^2} + (p_1 - 1)\frac{dy}{dt} + p_0 y = 0$$

**矩阵表示**：写为 $\frac{d}{dt}\begin{pmatrix} y \\ \dot{y} \end{pmatrix} = \begin{pmatrix} 0 & 1 \\ -p_0 & 1-p_1 \end{pmatrix} \begin{pmatrix} y \\ \dot{y} \end{pmatrix}$。

从而 $\begin{pmatrix} y(x) \\ x y'(x) \end{pmatrix} = x^A \begin{pmatrix} y(1) \\ y'(1) \end{pmatrix}$，其中 $A$ 是系数矩阵。

### 6.2 Frobenius 方法

考虑在 $x=0$ 有**正则奇点**的方程：

$$x^2 y'' + x p(x) y' + q(x) y = 0$$

设解的形式为：

$$y(x) = \sum_{n=0}^{\infty} a_n x^{n+r}$$

#### 步骤：

1. 代入方程，提取最低次幂得到**指标方程 (indicial equation)**：
   $$r(r-1) + p(0)r + q(0) = 0$$

2. 逐项得到递推关系

3. 根据两根差 $r_1 - r_2$ 是否为整数决定第二个解的形式

**关键问题**：当两根差为整数时，第二个解可能需要含对数项。

### 6.3 Legendre 方程（球坐标分离变量引出）

$$(1-x^2)y'' - 2xy' + \ell(\ell+1)y = 0$$

在 $x = \pm 1$ 有正则奇点。级数解：

$$c_{k+2} = \frac{k(k+1) - \ell(\ell+1)}{(k+2)(k+1)} c_k$$

**极点条件**：当 $\ell$ 为整数时，级数截断为多项式（否则在 $x = \pm 1$ 发散）。

#### Legendre 多项式的 Rodrigues 公式：

$$P_\ell(x) = \frac{1}{2^\ell \ell!}\frac{d^\ell}{dx^\ell}(x^2 - 1)^\ell$$

#### 连带 Legendre 函数：

$$P_\ell^m(x) = (1-x^2)^{m/2}\frac{d^m}{dx^m}P_\ell(x)$$

满足方程：

$$(1-x^2)\frac{d^2P_\ell^m}{dx^2} - 2x\frac{dP_\ell^m}{dx} + \left[\ell(\ell+1) - \frac{m^2}{1-x^2}\right]P_\ell^m = 0$$

---

## 7. 曲线坐标与分离变量法

### 7.1 为什么需要曲线坐标

物理问题中，边界往往是圆、球、柱面等。在适配的坐标系中：
- 边界条件表达更简洁
- PDE 可能变得可分离

### 7.2 极坐标中的 Laplacian

在二维极坐标 $(r,\theta)$ 中：

$$\nabla^2 u = \frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial u}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2 u}{\partial \theta^2}$$

#### 分离变量：Laplace 方程 $\nabla^2 u = 0$

设 $u(r,\theta) = R(r)\Theta(\theta)$：

$$r^2 R'' + r R' = -\frac{\Theta''}{\Theta} = \lambda$$

- 角度方程：$\Theta'' + \lambda\Theta = 0$
- 径向方程：$r^2 R'' + r R' - \lambda R = 0$（Euler 型）

**周期性条件** $\Theta(\theta + 2\pi) = \Theta(\theta)$ 要求 $\lambda = m^2$（$m$ 为整数）。

#### 圆盘内 Laplace 方程的解：

$$u(r,\theta) = \sum_{m=0}^{\infty} r^m (A_m \cos m\theta + B_m \sin m\theta)$$

### 7.3 分离变量法——标准流程

对 PDE（如波方程 $u_{tt} = a^2 u_{xx}$）：

**Step 1**：设 $u(x,t) = X(x)T(t)$

**Step 2**：代入得 $\frac{T''}{a^2 T} = \frac{X''}{X} = -\lambda$

**Step 3**：解空间本征值问题
- $X'' + \lambda X = 0$ + 边界条件 $\to$ 特征值和特征函数

**Step 4**：时间部分 $T'' + a^2\lambda T = 0$

**Step 5**：叠加 $u(x,t) = \sum (A_n\cos\omega_n t + B_n\sin\omega_n t)X_n(x)$

**Step 6**：由初始条件确定系数（利用特征函数的正交性）

#### 分离常数的符号选择

| $\lambda$ | 空间解 | 典型边界条件 |
|-----------|--------|-------------|
| $\lambda > 0$ | $\sin, \cos$ | 两端固定/自由/周期 |
| $\lambda = 0$ | 线性函数 | Neumann $\to$ 常数 |
| $\lambda < 0$ | 指数函数 | 很少满足齐次边条件 |

### 7.4 球坐标中的 Helmholtz 方程

$$\frac{\partial u}{\partial t} = \nabla^2 u$$

设 $u(r,\theta,\phi,t) = R(r)\Theta(\theta)\Phi(\phi)T(t)$：

1. **时间部分**：$T' + k^2 T = 0$

2. **方位角部分**：$\Phi'' + m^2\Phi = 0$ $\to$ $\Phi(\phi) = e^{im\phi}$

3. **极角部分**（Legendre 方程）：
   $$\frac{1}{\sin\theta}\frac{d}{d\theta}\left(\sin\theta\frac{d\Theta}{d\theta}\right) + \left[\mu - \frac{m^2}{\sin^2\theta}\right]\Theta = 0$$

4. **径向部分**（球 Bessel 方程）：
   $$\frac{1}{r^2}\frac{d}{dr}\left(r^2\frac{dR}{dr}\right) + \left(k^2 - \frac{\mu}{r^2}\right)R = 0$$

连通解的一般形式：

$$u(r,\theta,\phi,t) = \iiint \tilde{u}(k,m,\mu) R_{k,\mu}(r) \Theta_{\mu,m}(\theta) \Phi_m(\phi) T_k(t)\,dk\,dm\,d\mu$$

### 7.5 Sturm–Liouville 理论

一般形式：

$$\frac{d}{dx}\left[p(x)\frac{dy}{dx}\right] + [\lambda w(x) - q(x)]y = 0$$

**核心性质**：
1. 特征值 $\lambda_n$ 是实数且离散
2. 不同特征值的特征函数加权正交：$\int y_n y_m w\,dx = 0$（$n \neq m$）
3. 特征函数构成完备系，可展开任意函数

**化为 Sturm–Liouville 形式**：对 $y'' + a(x)y' + b(x)y + \lambda c(x)y = 0$，乘以积分因子 $f(x) = e^{\int a(x)dx}$：

$$\frac{d}{dx}\left[f(x)\frac{dy}{dx}\right] + b(x)f(x)y + \lambda c(x)f(x)y = 0$$

---

## 8. 傅里叶分析与格林函数

### 8.1 Fourier 级数

对周期为 $L$ 的函数（$f(x+L) = f(x)$）：

$$f(x) = \frac{a_0}{2} + \sum_{k=1}^{\infty} \left[a_k\cos\left(\frac{2k\pi x}{L}\right) + b_k\sin\left(\frac{2k\pi x}{L}\right)\right]$$

系数由正交性确定：

$$a_k = \frac{2}{L}\int_0^L f(x)\cos\left(\frac{2k\pi x}{L}\right)dx, \quad b_k = \frac{2}{L}\int_0^L f(x)\sin\left(\frac{2k\pi x}{L}\right)dx$$

**Parseval 恒等式**：

$$\frac{2}{L}\int_0^L f^2(x)dx = \frac{a_0^2}{4} + \sum_{k=1}^{\infty}(a_k^2 + b_k^2)$$

### 8.2 Fourier 变换

$$\hat{f}(k) = \int_{-\infty}^{\infty} f(x) e^{-ikx} dx$$

**例**：高斯函数的 Fourier 变换：

$$f(x) = \frac{1}{\sqrt{2\pi\sigma^2}}e^{-(x-\mu)^2/(2\sigma^2)} \quad\Rightarrow\quad \hat{f}(k) = e^{-ik\mu - \frac{1}{2}k^2\sigma^2}$$

### 8.3 扩散方程的特征函数展开

在有限区间 $[-L, L]$ 上考虑 $u_t = D u_{xx}$ 且 $u_x(-L,t) = u_x(L,t) = 0$（Neumann 边界条件）。

分离变量 $u = XT$：
- $X'' + k^2 X = 0$，$X'(-L) = X'(L) = 0$
- $T' + Dk^2 T = 0$

特征函数系：
$$\left\{1, \cos\left(\frac{n\pi x}{L}\right), \sin\left(\frac{(2m+1)\pi x}{2L}\right)\right\}$$

一般解：

$$u(x,t) = A_0 + \sum_{n=1}^{\infty} A_n\cos\left(\frac{n\pi x}{L}\right)e^{-Dn^2\pi^2 t/L^2} + \sum_{m=0}^{\infty} B_m\sin\left(\frac{(2m+1)\pi x}{2L}\right)e^{-D(2m+1)^2\pi^2 t/(4L^2)}$$

**连续极限**：$L \to \infty$ 时，求和变为积分，恢复全空间的 Fourier 表示和基本解。

$$u(x,t) = \frac{1}{\pi}\int_0^\infty \cos(k(x-x_0)) e^{-Dk^2 t} dk = \frac{1}{\sqrt{4\pi Dt}}e^{-(x-x_0)^2/(4Dt)}$$

### 8.4 Green 函数

#### 8.4.1 二维 Poisson 方程

$$\nabla^2 G(\mathbf{r}, \mathbf{r}') = 2\pi\delta(\mathbf{r} - \mathbf{r}')$$

在 $\mathbb{R}^2$ 中，基本解为：

$$G(\mathbf{r}, \mathbf{r}') = \ln|\mathbf{r} - \mathbf{r}'|$$

**证明**：对 $r > 0$，$\nabla^2 \ln r = \frac{1}{r}\frac{d}{dr}\left(r\frac{d\ln r}{dr}\right) = 0$。

对 $r = 0$：
$$\int_C \nabla^2 \ln r\,d^2r = \oint_{\partial C} \nabla\ln r \cdot \hat{n}\,ds = 2\pi$$

因此 $\nabla^2 \ln|\mathbf{r}| = 2\pi\delta(\mathbf{r})$。

Poisson 方程 $\nabla^2 u = \rho$ 的解：

$$u(\mathbf{r}) = \int_{\mathbb{R}^2} \ln|\mathbf{r} - \mathbf{r}'| \rho(\mathbf{r}')\,d^2r'$$

#### 8.4.2 镜像法 (Method of Images)

对于半空间 Diffusion 问题 $u_t = D u_{xx}$（$x > -L$）：

- **Dirichlet** $u(-L,t) = 0$：奇延拓
  $$G(x,t|x_0) = \frac{1}{\sqrt{4\pi Dt}}\left[e^{-(x-x_0)^2/(4Dt)} - e^{-(x+2L+x_0)^2/(4Dt)}\right]$$

- **Neumann** $u_x(-L,t) = 0$：偶延拓
  $$G(x,t|x_0) = \frac{1}{\sqrt{4\pi Dt}}\left[e^{-(x-x_0)^2/(4Dt)} + e^{-(x+2L-x_0)^2/(4Dt)}\right]$$

---

## 9. 变分法与 Legendre 变换

### 9.1 Euler–Lagrange 方程

考虑泛函：

$$I[y] = \int_{x_A}^{x_B} F(x, y, y', y'')\,dx$$

第一变分 $\delta I = I[y + \epsilon\eta] - I[y]$（$\eta(x_A) = \eta(x_B) = 0$）：

$$\delta I = \epsilon\int_{x_A}^{x_B} \left[\frac{\partial F}{\partial y} - \frac{d}{dx}\left(\frac{\partial F}{\partial y'}\right) + \frac{d^2}{dx^2}\left(\frac{\partial F}{\partial y''}\right)\right]\eta\,dx + \left[\frac{\partial F}{\partial y''}\eta'\right]_{x_A}^{x_B}$$

由 $\eta$ 的任意性得 Euler–Lagrange 方程：

$$\boxed{\frac{\partial F}{\partial y} - \frac{d}{dx}\left(\frac{\partial F}{\partial y'}\right) + \frac{d^2}{dx^2}\left(\frac{\partial F}{\partial y''}\right) = 0}$$

以及自然边界条件 $\frac{\partial F}{\partial y''}|_{x_A} = \frac{\partial F}{\partial y''}|_{x_B} = 0$。

**守恒量**：若 $\frac{\partial F}{\partial x} = 0$（$F$ 不显含 $x$），则：

$$Q = F - y'\frac{\partial F}{\partial y'} - y''\frac{\partial F}{\partial y''} + y'\frac{d}{dx}\left(\frac{\partial F}{\partial y''}\right)$$

满足 $\frac{dQ}{dx} = 0$（Noether 定理的特例）。

### 9.2 Legendre 变换

对于凸函数 $\phi(x)$，其 Legendre 变换定义为：

$$\phi^*(y) = \sup_x \{xy - \phi(x)\}$$

**性质**：
1. $\phi^*$ 总是凸函数
2. 对凸函数，$\phi^{**} = \phi$（对合性）
3. 若 $\phi$ 可微，极值点满足 $y = \phi'(x)$

**热力学应用**：

熵 $S(E,V,N) = N\phi(E/N, V/N)$。自由能（Massieu 函数）为其 Legendre 变换：

$$\psi(\beta, \alpha) = \sup_{E,V} \{\beta E + \alpha V - S(E,V,N)\}$$

其中 $\beta = 1/(k_B T), \alpha = p/(k_B T)$。

由 Legendre 对偶性：

$$E = \frac{\partial\psi}{\partial\beta} = \frac{3N}{2\beta}, \quad V = \frac{\partial\psi}{\partial\alpha} = \frac{N}{\alpha}$$

导出理想气体状态方程 $pV = Nk_B T$ 和能量均分定理 $E = \frac{3}{2}Nk_B T$。

### 9.3 Lagrange 乘子法

约束极值问题：$\min f(x,y)$ s.t. $g(x,y) = c$

引入 Lagrange 函数 $\mathcal{L} = f(x,y) - \lambda(g(x,y) - c)$，解：

$$\frac{\partial\mathcal{L}}{\partial x} = \frac{\partial\mathcal{L}}{\partial y} = \frac{\partial\mathcal{L}}{\partial\lambda} = 0$$

**与 Legendre 变换的联系**：Lagrange 对偶性本质上就是 Legendre 变换。

**鞍点解释**：约束极值对应 Lagrange 函数的鞍点（对原始变量取极小，对乘子取极大）。

---

## 10. 扰动理论与反应扩散方程

### 10.1 特征值扰动

若 $A = A_0 + \epsilon A_1$，其中 $A_0\mathbf{x}_0^{(i)} = \lambda_0^{(i)}\mathbf{x}_0^{(i)}$，则：

- 一阶特征值修正：$\lambda_1^{(i)} = (\mathbf{x}_0^{(i)})^T A_1 \mathbf{x}_0^{(i)}$
- 一阶特征向量修正：$\mathbf{x}_1^{(i)} = \sum_{j \neq i} \frac{(\mathbf{x}_0^{(j)})^T A_1 \mathbf{x}_0^{(i)}}{\lambda_0^{(i)} - \lambda_0^{(j)}} \mathbf{x}_0^{(j)}$

### 10.2 反应扩散方程与 Turing 不稳定性

$$\begin{cases}
u_t = D_1 u_{xx} + au + bv \\
v_t = D_2 v_{xx} + cu + dv
\end{cases}$$

在有限区间 $[0, x^*]$ 上做 Fourier 展开：

$$\frac{d}{dt}\begin{pmatrix} \tilde{u}_k \\ \tilde{v}_k \end{pmatrix} = \begin{pmatrix} a - D_1\lambda_k^2 & b \\ c & d - D_2\lambda_k^2 \end{pmatrix} \begin{pmatrix} \tilde{u}_k \\ \tilde{v}_k \end{pmatrix}$$

其中 $\lambda_k = k\pi/x^*$。

**Turing 不稳定条件**：无扩散时稳定（$\det A > 0, \operatorname{tr}A < 0$），但扩散导致某些模态不稳定（$\det M_k < 0$ for some $k$）。

这要求 $D_1 \neq D_2$ 且 $a, d$ 符号相反。

### 10.3 对流-扩散方程

$$\frac{\partial P}{\partial t} = D\frac{\partial^2 P}{\partial x^2} - V\frac{\partial P}{\partial x}$$

通过变换 $P(x,t) = u(x - Vt, t)$ 化为纯扩散方程 $u_t = D u_{xx}$。

其解为：

$$P(x,t) = \frac{1}{\sqrt{4\pi Dt}}\exp\left(-\frac{(x - Vt - x_0)^2}{4Dt}\right)$$

表示以速度 $V$ 平流并扩散的高斯波包。

### 10.4 从离散到连续的标度分析

离散随机游走（非对称概率 $p \neq q$）：

$$P(x, t+\Delta t) = qP(x+\Delta x, t) + pP(x-\Delta x, t)$$

Taylor 展开得：

$$\frac{\partial P}{\partial t} = \frac{\Delta x^2}{2\Delta t}\frac{\partial^2 P}{\partial x^2} - \frac{\Delta x}{\Delta t}(p-q)\frac{\partial P}{\partial x}$$

- 若 $p = q = 1/2$（对称）：$V = 0$，扩散主导，$\Delta t \propto \Delta x^2$
- 若 $p \neq q$（非对称）：需 $\Delta t \propto \Delta x$ 产生对流项

---

## 11. 离散动力系统

### 11.1 Logistic 映射

$$x_{n+1} = rx_n(1 - x_n)$$

**不动点**：$x^* = g(x^*)$
- $x^* = 0$（平凡不动点）
- $x^* = 1 - 1/r$（$r > 1$ 时出现）

**周期 2 点**：$x^{**} = g(g(x^{**}))$

$$x^{**} \in \left\{0, 1-\frac{1}{r}, \frac{r+1 \pm \sqrt{(r+1)(r-3)}}{2r}\right\}$$

当 $r > 3$ 时，周期 2 点出现（倍周期分岔）。

### 11.2 不变密度

对 $r=4$ 的 Logistic 映射，变换 $x = \sin^2(\pi\theta)$ 揭示了它与加倍映射 $\theta_{n+1} = 2\theta_n \mod 1$ 的等价性。

不变密度：

$$\rho(x) = \frac{1}{\pi\sqrt{x(1-x)}}$$

该密度在映射下不变，且精确描述了混沌轨道在 $[0,1]$ 上的访问频率。

**证明思路**：利用变量变换的概率密度公式：

$$f_Y(y) = \sum_{x_i: g(x_i)=y} f_X(x_i)\left|\frac{dx}{dy}\right|$$

对于 $g(x) = 4x(1-x)$，$x = (1 \pm \sqrt{1-y})/2$。代入 $\rho(x)$ 可验证其不变性。

---

## 12. 附录：名词对照表

### 12.1 核心术语

| English | 中文 | 简释 |
|---------|------|------|
| Ordinary Differential Equation (ODE) | 常微分方程 | 未知函数只依赖一个自变量 |
| Partial Differential Equation (PDE) | 偏微分方程 | 含多个自变量与偏导数 |
| Initial Value Problem (IVP) | 初值问题 | 在初始时刻给定条件 |
| Boundary Value Problem (BVP) | 边值问题 | 在边界给定条件 |
| State space | 状态空间 | 系统状态组成的空间 |
| Phase portrait | 相图 | 状态空间中轨道的几何图像 |
| Equilibrium / Fixed point | 平衡点/不动点 | 导数全为零的静止状态 |
| Stability | 稳定性 | 附近解是否靠近该状态 |
| Bifurcation | 分岔 | 参数变化引起动力学结构突变 |
| Critical slowing down | 临界慢化 | 临界点附近恢复速度变慢 |
| Characteristic equation | 特征方程 | 指数试探后得到的代数方程 |
| Eigenvalue | 特征值/本征值 | 使本征问题有非零解的参数 |
| Eigenfunction | 特征函数/本征函数 | 与特征值对应的非零函数 |
| Wronskian | 朗斯基行列式 | 衡量解线性无关性的行列式 |
| Matrix exponential | 矩阵指数 | 线性系统的演化算子 |
| Nilpotent matrix | 幂零矩阵 | 某一幂次后变为零的矩阵 |
| Integrating factor | 积分因子 | 使一阶线性 ODE 变为恰当微分 |
| Cauchy–Riemann equations | 柯西-黎曼方程 | 判断复可导的基本条件 |
| Analytic / Holomorphic function | 解析函数/全纯函数 | 在邻域内复可导 |
| Harmonic conjugate | 共轭调和函数 | 组成解析函数的实部或虚部 |
| Branch point | 支点 | 绕行一周函数值不回原值的点 |
| Isolated singularity | 孤立奇点 | 周围邻域内唯一的奇点 |
| Pole | 极点 | Laurent 展开中负幂项有限 |
| Essential singularity | 本性奇点 | 有无穷多负幂项 |
| Residue | 留数 | Laurent 展开中 $(z-a)^{-1}$ 系数 |
| Residue theorem | 留数定理 | 围道积分 $= 2\pi i\sum$ 留数 |
| Conformal mapping | 共形映射 | 保持夹角的解析映射 |
| Regular singular point | 正则奇点 | 适合 Frobenius 展开的奇点 |
| Indicial equation | 指标方程 | 决定幂级数首项指数 |
| Laplacian | 拉普拉斯算子 | 描述扩散与势场的二阶算子 |
| Separation of variables | 分离变量法 | 解写成单变量函数乘积 |
| Characteristic curve | 特征线 | 一阶 PDE 沿其可简化 |
| Fundamental solution | 基本解 | 通过卷积生成一般解的核函数 |
| Green's function | 格林函数 | 非齐次问题的基本解 |
| Method of images | 镜像法 | 用对称性构造边值问题 Green 函数 |
| Euler–Lagrange equation | 欧拉-拉格朗日方程 | 泛函极值的必要条件 |
| Legendre transform | Legendre 变换 | 凸函数的对偶变换 |
| Turing instability | Turing 不稳定性 | 扩散导致的空间图案形成 |

### 12.2 常用积分公式

$$\int_{-\infty}^{\infty} e^{-ax^2} dx = \sqrt{\frac{\pi}{a}}$$

$$\int_{-\infty}^{\infty} x^{2n} e^{-ax^2} dx = \frac{(2n-1)!!}{2^n a^n}\sqrt{\frac{\pi}{a}}$$

$$\int_{-\infty}^{\infty} e^{-ax^2 + bx} dx = \sqrt{\frac{\pi}{a}} e^{b^2/(4a)}$$

$$\int_{-\infty}^{\infty} e^{-ikx} dx = 2\pi\delta(k)$$

$$\int_0^{\infty} e^{-ax}\sin(bx)dx = \frac{b}{a^2 + b^2}$$

$$\int_0^{\infty} e^{-ax}\cos(bx)dx = \frac{a}{a^2 + b^2}$$

---

## 核心逻辑链回顾

从课程的最基础到最高级，整个理论体系的递进逻辑是：

1. **一阶齐次 ODE** $\xrightarrow{\text{积分因子}}$ **一阶非齐次 ODE**：叠加原理首次出现
2. **一阶 ODE** $\xrightarrow{\text{高阶化}}$ **$n$ 阶线性 ODE**：指数试探 + 特征方程
3. **标量 ODE** $\xrightarrow{\text{一阶化}}$ **ODE 系统**：矩阵指数 + Jordan 分解
4. **线性 ODE** $\xrightarrow{\text{线性化}}$ **非线性 ODE 定性分析**：平衡点、稳定性、分岔
5. **离散空间格点** $\xrightarrow{\Delta x \to 0}$ **连续空间极限** $\to$ **扩散 PDE**
6. **耦合振子链** $\xrightarrow{\Delta x \to 0}$ **波动 PDE**
7. **特征线法** $\to$ 一阶 PDE 的解结构：信息沿特征线传播
8. **分离变量法** $\to$ PDE $\to$ ODE 系统 $\to$ 本征值问题 $\to$ Sturm–Liouville 理论
9. **Fourier 变换/级数** $\to$ 全空间/有限区间 PDE 的解析解
10. **Green 函数 + 镜像法** $\to$ 非齐次边值问题的统一处理
11. **变分法 + Legendre 变换** $\to$ 从微分方程视角到对偶变分视角
12. **扰动理论 + Turing 不稳定性** $\to$ 理解扩散如何产生有序结构

每一步都是前一步的自然推广：**齐次→非齐次→方程系统→连续极限→PDE→分离变量→特殊函数→积分变换→Green 函数→变分对偶**。

---

> *This review covers the full PHYS 2003 syllabus. Use it alongside your homework solutions and lecture notes for exam preparation.*

---

# PHYS 2003 数学物理方法 模拟试卷

> **Mock Exam — Mathematical Methods of Physics**
>
> 考试时间：**3 小时**（180 分钟）
> 满分：**150 分**
> 题型：全部为解答题（共 7 大题）
>
> **说明**：本试卷覆盖整个学期内容，从一阶 ODE 到 PDE 及其解法。每道题包含多个小问，由浅入深。请写出完整的推导过程，仅给出最终答案不得满分。

---

## 试卷结构

| 题号 | 主题 | 分值 | 建议用时 |
|------|------|------|----------|
| 1 | 一阶 ODE：从齐次到非齐次到 Logistic | 20 | 25 min |
| 2 | 高阶线性 ODE + 系统 + 稳定性 | 25 | 30 min |
| 3 | 从离散模型到 PDE + 特征线法 | 25 | 30 min |
| 4 | 复分析：CR 条件 + 留数计算 + 实积分 | 25 | 30 min |
| 5 | 分离变量法 + 本征函数展开 | 25 | 30 min |
| 6 | Fourier 变换 + Green 函数 + 镜像法 | 20 | 25 min |
| 7 | Frobenius 方法 / 变分法（二选一风格） | 10 | 10 min |

---

## 试题部分

---

### 第一题（20 分）一阶 ODE 全链条

**(a)（5 分）** 求解一阶线性齐次方程 $\frac{dy}{dt} + p(t)y = 0$，并给出通解表达式。说明解的"叠加原理"在此的含义。

**(b)（7 分）** 求解非齐次方程：

$$\frac{dy}{dt} + \frac{2}{t}y = t^2, \quad t > 0, \quad y(1) = 1$$

请明确写出积分因子 $\mu(t)$ 的构造过程，并验证你的解满足初始条件。

**(c)（8 分）** Logistic 方程 $\frac{dX}{dt} = rX\left(1 - \frac{X}{K}\right)$ 描述种群增长。

- (i) 求通解 $X(t)$，初始条件 $X(0) = X_0$。
- (ii) 证明 $\lim_{t \to \infty} X(t) = K$。
- (iii) 若将 $r$ 替换为 $-a$（$a > 0$），令 $K = a/b$，写出新方程并求 $\lim_{t \to \infty} X(t)$，解释其物理意义。

---

### 第二题（25 分）高阶线性 ODE、系统与稳定性

**(a)（8 分）** 考虑二阶常系数齐次方程：

$$2\frac{d^2x}{dt^2} + 6\frac{dx}{dt} + 4x = 0$$

- (i) 写出特征方程并求特征根。
- (ii) 给出通解形式，并根据判别式判断阻尼类型。
- (iii) 定义能量 $E(t) = \frac{1}{2} \cdot 2(\dot{x})^2 + \frac{1}{2} \cdot 4x^2$，证明 $\frac{dE}{dt} \leq 0$，并说明物理含义。

**(b)（8 分）** 将方程化为等价的一阶系统 $\dot{\mathbf{x}} = A\mathbf{x}$，其中 $\mathbf{x} = \begin{pmatrix} x \\ \dot{x} \end{pmatrix}$。

- (i) 写出矩阵 $A$。
- (ii) 求 $A$ 的特征值，验证与 (a) 的特征根一致。
- (iii) 写出 $e^{At}$ 的表达式（利用 $A$ 的 Jordan 分解或直接计算），并由此得到 $\mathbf{x}(t)$。

**(c)（9 分）** 考虑非线性系统：

$$\begin{cases}
\dot{x} = x(3 - x - 2y) \\
\dot{y} = y(2 - x - y)
\end{cases}$$

- (i) 找出所有的平衡点（即 $\dot{x} = \dot{y} = 0$ 的点）。
- (ii) 对平衡点 $(1, 1)$ 做线性化，写出 Jacobian 矩阵并计算特征值。
- (iii) 判断 $(1, 1)$ 的稳定性类型（结点/鞍点/螺旋/中心）。说明理由。

---

### 第三题（25 分）从离散到 PDE + 特征线法

**(a)（10 分）** 一维随机游走与扩散方程。

考虑一维随机游走：每一步 $\Delta t$，粒子以概率 $p = 1/2$ 向右移动 $\Delta x$，以概率 $q = 1/2$ 向左移动 $\Delta x$。设 $P_m^n = P(m\Delta x, n\Delta t)$ 为 $n$ 步后位于 $m\Delta x$ 处的概率。

- (i) 写出 $P_m^{n+1}$ 与 $P_{m-1}^n, P_{m+1}^n$ 的递推关系。
- (ii) 在 $\Delta t \to 0, \Delta x \to 0$ 的极限下（令 $D = (\Delta x)^2/(2\Delta t)$ 保持有限），导出扩散方程 $\frac{\partial P}{\partial t} = D \frac{\partial^2 P}{\partial x^2}$。**要求写出中间展开步骤。**

**(b)（8 分）** 验证基本解：

$$G(x, t) = \frac{1}{\sqrt{4\pi D t}} \exp\left(-\frac{x^2}{4Dt}\right), \quad t > 0$$

满足扩散方程。并证明 $\int_{-\infty}^{\infty} G(x,t) dx = 1$（提示：使用 $\int_{-\infty}^{\infty} e^{-u^2} du = \sqrt{\pi}$）。

**(c)（7 分）** 特征线法。

求解一阶 PDE 初值问题：

$$\frac{\partial u}{\partial t} + 3x^2 \frac{\partial u}{\partial x} = 0, \quad u(x, 0) = \frac{1}{1 + x^2}$$

- (i) 写出特征线方程并求解。
- (ii) 给出 $u(x, t)$ 的显式表达式。

---

### 第四题（25 分）复分析综合

**(a)（6 分）** Cauchy–Riemann 方程与解析性。

设 $f(z) = z^3 = (x+iy)^3$。

- (i) 写出 $f(z)$ 的实部和虚部：$u(x,y)$ 和 $v(x,y)$。
- (ii) 验证 $u, v$ 满足 Cauchy–Riemann 方程。
- (iii) 验证 $u$ 和 $v$ 各自满足 Laplace 方程 $\nabla^2 u = \nabla^2 v = 0$。

**(b)（8 分）** 留数定理与实积分。

计算实积分：

$$I = \int_{-\infty}^{\infty} \frac{dx}{1 + x^4}$$

**提示**：(1) 考虑上半平面围道；(2) $1 + z^4 = 0$ 在单位圆上有四个根 $z_k = e^{i\pi(2k+1)/4}, k = 0,1,2,3$，其中上半平面有 $z_0 = e^{i\pi/4}, z_1 = e^{i3\pi/4}$；(3) 利用公式 $\operatorname{Res}(P/Q, a) = P(a)/Q'(a)$ 计算留数。

**(c)（6 分）** Laurent 级数。

对函数 $f(z) = \frac{1}{z^2(z-2)}$：

- (i) 在 $0 < |z| < 2$ 内将 $f(z)$ 展开为 Laurent 级数。
- (ii) 指出 $z = 0$ 是几阶极点并给出留数 $\operatorname{Res}(f, 0)$。

**(d)（5 分）** Liouville 定理应用。

设 $f(z)$ 是整函数（entire function），且 $|f(z)| \leq M|z|^3$ 对充分大的 $|z|$ 成立。证明 $f(z)$ 必为次数不超过 3 的多项式。

---

### 第五题（25 分）分离变量法与本征函数展开

考虑有限长杆的热传导问题（$0 \leq x \leq L$）：

$$\begin{cases}
\dfrac{\partial u}{\partial t} = \alpha^2 \dfrac{\partial^2 u}{\partial x^2}, & 0 < x < L, \; t > 0 \\[8pt]
u(0, t) = 0, \quad u(L, t) = 0, & t > 0 \\[4pt]
u(x, 0) = f(x), & 0 \leq x \leq L
\end{cases}$$

**(a)（6 分）** 设 $u(x,t) = X(x)T(t)$，分离变量并导出 $X(x)$ 和 $T(t)$ 分别满足的 ODE。指出分离常数的符号应如何选取并说明理由。

**(b)（8 分）** 利用边界条件 $X(0) = X(L) = 0$ 解出本征值 $\lambda_n$ 和本征函数 $X_n(x)$（$n = 1,2,3,\ldots$）。写出 $T_n(t)$。

**(c)（6 分）** 写出通解形式：

$$u(x,t) = \sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right) \exp\left(-\alpha^2\frac{n^2\pi^2}{L^2}t\right)$$

并给出利用初始条件 $f(x)$ 确定系数 $B_n$ 的公式。

**(d)（5 分）** 若 $f(x) = T_0$（常数，$0 < x < L$），计算 $B_n$，写出 $u(x,t)$ 的完整表达式。

---

### 第六题（20 分）Fourier 变换与 Green 函数

**(a)（8 分）** Fourier 变换解扩散方程。

对全空间扩散方程：

$$\frac{\partial u}{\partial t} = D \frac{\partial^2 u}{\partial x^2}, \quad x \in \mathbb{R}, \quad t > 0$$

设 $u(x,0) = \delta(x - x_0)$。

- (i) 对 $x$ 做 Fourier 变换 $\hat{u}(k,t) = \int_{-\infty}^{\infty} u(x,t) e^{-ikx} dx$，将 PDE 化为 $\hat{u}$ 关于 $t$ 的 ODE。
- (ii) 求解 $\hat{u}(k,t)$。
- (iii) 做 Fourier 逆变换，恢复 $u(x,t)$，验证其等于基本解 $\frac{1}{\sqrt{4\pi D t}} e^{-(x-x_0)^2/(4Dt)}$。（可使用已知公式 $\int_{-\infty}^{\infty} e^{-a k^2 + i b k} dk = \sqrt{\frac{\pi}{a}} e^{-b^2/(4a)}$）

**(b)（6 分）** Green 函数与 Poisson 方程。

- (i) 验证 $G(\mathbf{r}) = \frac{1}{2\pi} \ln|\mathbf{r}|$ 是二维 Laplace 算子的基本解，即 $\nabla^2 G = \delta(\mathbf{r})$（给出关键步骤）。
- (ii) 写出二维 Poisson 方程 $\nabla^2 u(\mathbf{r}) = \rho(\mathbf{r})$ 的解的积分表达式。

**(c)（6 分）** 镜像法。

考虑半空间扩散问题（$x > 0$）：

$$\frac{\partial u}{\partial t} = D \frac{\partial^2 u}{\partial x^2}, \quad x > 0, \quad u(0,t) = 0, \quad u(x,0) = \delta(x - x_0), \; x_0 > 0$$

利用镜像法（奇延拓）写出 $u(x,t)$ 的表达式。解释为什么奇延拓满足 $u(0,t) = 0$。

---

### 第七题（10 分）选做题

> **从以下 (A) 和 (B) 中任选一题作答。若两题都做，按得分高者计。**

---

**(A) Frobenius 方法（10 分）**

考虑 Legendre 方程（在 $x = 0$ 附近）：

$$(1 - x^2)y'' - 2xy' + \ell(\ell + 1)y = 0$$

- (i)（3 分）验证 $x = 0$ 是方程的常点（ordinary point）。设 $y = \sum_{n=0}^{\infty} c_n x^n$，导出系数的递推关系。
- (ii)（3 分）证明当 $\ell$ 为非负整数时，级数解截断为 $\ell$ 次多项式（Legendre 多项式）。
- (iii)（4 分）利用递推关系，取 $\ell = 2$，求 $P_2(x)$（设 $P_2(1) = 1$）。

---

**(B) 变分法与 Legendre 变换（10 分）**

- (i)（4 分）写出 Euler–Lagrange 方程。对泛函
  $$I[y] = \int_0^1 \left[\frac{1}{2}(y')^2 - \frac{1}{2}\omega^2 y^2\right] dx, \quad y(0) = 0, \; y(1) = 0$$
  求极值曲线满足的微分方程。

- (ii)（3 分）函数 $\phi(x) = \frac{1}{2}ax^2 + bx + c$（$a > 0$），求其 Legendre 变换 $\phi^*(p)$。

- (iii)（3 分）在热力学中，熵 $S(E,V,N) = N\left[\ln V + \frac{3}{2}\ln E - \frac{5}{2}\ln N\right]$。求其关于 $E$ 和 $V$ 的 Legendre 变换 $\psi(\beta, \alpha) = \sup_{E,V}\{\beta E + \alpha V - S\}$，并验证 $E = \partial\psi/\partial\beta, V = \partial\psi/\partial\alpha$。

---

## 参考答案

> **注意**：以下为参考答案要点。实际考试中应按步骤给分，仅给出最终结果不得满分。

---

### 第一题 参考答案

**(a)** 齐次方程 $\frac{dy}{dt} + p(t)y = 0$。

分离变量：$\frac{dy}{y} = -p(t)dt$，积分得 $\ln|y| = -\int p(t)dt + C$。

通解：$y(t) = C \exp\left(-\int p(t) dt\right)$。

**叠加原理**：若 $y_1, y_2$ 是齐次方程的解，则 $c_1 y_1 + c_2 y_2$ 也是解。这是因为方程是线性的：$(c_1y_1 + c_2y_2)' + p(c_1y_1 + c_2y_2) = c_1(y_1' + py_1) + c_2(y_2' + py_2) = 0$。

**(b)** $\frac{dy}{dt} + \frac{2}{t}y = t^2$，其中 $p(t) = 2/t, q(t) = t^2$。

积分因子：$\mu(t) = \exp\left(\int \frac{2}{t} dt\right) = \exp(2\ln t) = t^2$。

乘以 $\mu(t)$：$t^2 y' + 2t y = t^4$，即 $\frac{d}{dt}(t^2 y) = t^4$。

积分：$t^2 y = \frac{t^5}{5} + C$。

通解：$y(t) = \frac{t^3}{5} + \frac{C}{t^2}$。

由 $y(1) = 1$：$1 = \frac{1}{5} + C \Rightarrow C = \frac{4}{5}$。

特解：$y(t) = \frac{t^3}{5} + \frac{4}{5t^2}$。

验证：$y' = \frac{3t^2}{5} - \frac{8}{5t^3}$，$y' + \frac{2}{t}y = \frac{3t^2}{5} - \frac{8}{5t^3} + \frac{2}{t}\left(\frac{t^3}{5} + \frac{4}{5t^2}\right) = \frac{3t^2}{5} - \frac{8}{5t^3} + \frac{2t^2}{5} + \frac{8}{5t^3} = t^2$。$\checkmark$
$y(1) = \frac{1}{5} + \frac{4}{5} = 1$。$\checkmark$

**(c)(i)** Logistic 方程：

$$\frac{dX}{dt} = rX\left(1 - \frac{X}{K}\right)$$

分离变量：$\frac{dX}{X(1 - X/K)} = r\,dt$。

部分分式：$\left(\frac{1}{X} + \frac{1/K}{1 - X/K}\right)dX = r\,dt$。

积分：$\ln X - \ln(K - X) = rt + C \Rightarrow \ln\frac{X}{K-X} = rt + C$。

$\frac{X}{K-X} = Ae^{rt}$，其中 $A = e^C$。

$X(t) = \frac{AK e^{rt}}{1 + Ae^{rt}}$。

由 $X(0) = X_0$：$A = \frac{X_0}{K - X_0}$。

$$X(t) = \frac{X_0 K e^{rt}}{K + X_0(e^{rt} - 1)}$$

**(c)(ii)** $\lim_{t \to \infty} X(t) = \lim_{t \to \infty} \frac{X_0 K e^{rt}}{K + X_0 e^{rt} - X_0} = \lim_{t \to \infty} \frac{X_0 K}{K e^{-rt} + X_0 - X_0 e^{-rt}} = \frac{X_0 K}{X_0} = K$。

**意义**：$K$ 是环境容纳量 (carrying capacity)，种群长期趋于 $K$。

**(c)(iii)** 新方程：$\frac{dX}{dt} = -aX\left(1 - \frac{bX}{a}\right) = -aX + bX^2$。

解为：$X(t) = \frac{X_0 a}{(a - bX_0)e^{at} + bX_0}$（将 $r = -a, K = a/b$ 代入原解）。

$\lim_{t \to \infty} X(t) = 0$。

**物理意义**：$r$ 变为负表示种群衰减（而非增长），$X \to 0$ 意味着种群最终灭绝。这模拟了资源耗散或有毒物质积累导致的种群崩溃。

---

### 第二题 参考答案

**(a)(i)** 特征方程：$2\lambda^2 + 6\lambda + 4 = 0$，即 $\lambda^2 + 3\lambda + 2 = 0$。

$(\lambda + 1)(\lambda + 2) = 0 \Rightarrow \lambda_1 = -1, \lambda_2 = -2$。

**(a)(ii)** 判别式 $\Delta = b^2 - 4ac = 36 - 32 = 4 > 0$，两根为负实数。

**过阻尼 (overdamped)**。

通解：$x(t) = C_1 e^{-t} + C_2 e^{-2t}$。

**(a)(iii)** $E(t) = (\dot{x})^2 + 2x^2$。

$$\begin{aligned}
\frac{dE}{dt} &= 2\dot{x}\ddot{x} + 4x\dot{x} = 2\dot{x}\left(\ddot{x} + 2x\right) \\
&= 2\dot{x}\left(-3\dot{x} - 2x + 2x\right) \quad (\text{由 } 2\ddot{x} + 6\dot{x} + 4x = 0) \\
&= -6\dot{x}^2 \leq 0
\end{aligned}$$

**物理含义**：阻尼力 $-b\dot{x}$ 使系统能量单调耗散，$E$ 是 Lyapunov 函数，$E \to 0$ 意味着 $x \to 0, \dot{x} \to 0$。

**(b)(i)** 令 $\mathbf{x} = \begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} x \\ \dot{x} \end{pmatrix}$，则 $\dot{x}_1 = x_2, \dot{x}_2 = -2x_1 - 3x_2$。

$$A = \begin{pmatrix} 0 & 1 \\ -2 & -3 \end{pmatrix}$$

**(b)(ii)** $\det(A - \lambda I) = \begin{vmatrix} -\lambda & 1 \\ -2 & -3-\lambda \end{vmatrix} = \lambda(\lambda+3) + 2 = \lambda^2 + 3\lambda + 2 = 0$。

$\lambda_{1,2} = -1, -2$，与 (a) 一致。$\checkmark$

**(b)(iii)** $A$ 有两个不同的特征值，可直接对角化。但这里直接计算 $e^{At}$ 更方便。

$A$ 的特征向量：对 $\lambda_1 = -1$，$(A + I)\mathbf{v}_1 = 0 \Rightarrow \mathbf{v}_1 = \begin{pmatrix} 1 \\ -1 \end{pmatrix}$。

对 $\lambda_2 = -2$，$(A + 2I)\mathbf{v}_2 = 0 \Rightarrow \mathbf{v}_2 = \begin{pmatrix} 1 \\ -2 \end{pmatrix}$。

$P = \begin{pmatrix} 1 & 1 \\ -1 & -2 \end{pmatrix}, P^{-1} = \begin{pmatrix} 2 & 1 \\ -1 & -1 \end{pmatrix}$。

$e^{At} = P \begin{pmatrix} e^{-t} & 0 \\ 0 & e^{-2t} \end{pmatrix} P^{-1} = \begin{pmatrix} 2e^{-t} - e^{-2t} & e^{-t} - e^{-2t} \\ -2e^{-t} + 2e^{-2t} & -e^{-t} + 2e^{-2t} \end{pmatrix}$。

$x(t) = x(0)(2e^{-t} - e^{-2t}) + \dot{x}(0)(e^{-t} - e^{-2t})$，与 (a)(ii) 中的解等价。

**(c)(i)** 平衡点满足：

$$\begin{cases}
x(3 - x - 2y) = 0 \\
y(2 - x - y) = 0
\end{cases}$$

四组解：
- $(0, 0)$：$x=0, y=0$
- $(0, 2)$：$x=0, y=2$
- $(3, 0)$：$x=3, y=0$
- $(1, 1)$：解 $3 - x - 2y = 0, 2 - x - y = 0$，相减得 $1 - y = 0 \Rightarrow y = 1, x = 1$。

**(c)(ii)** Jacobian：

$$J(x,y) = \begin{pmatrix} 3 - 2x - 2y & -2x \\ -y & 2 - x - 2y \end{pmatrix}$$

在 $(1,1)$ 处：

$$J(1,1) = \begin{pmatrix} 3-2-2 & -2 \\ -1 & 2-1-2 \end{pmatrix} = \begin{pmatrix} -1 & -2 \\ -1 & -1 \end{pmatrix}$$

特征方程：$\det(J - \lambda I) = \begin{vmatrix} -1-\lambda & -2 \\ -1 & -1-\lambda \end{vmatrix} = (\lambda+1)^2 - 2 = 0$。

$\lambda^2 + 2\lambda - 1 = 0 \Rightarrow \lambda = -1 \pm \sqrt{2}$。

$\lambda_1 = -1 + \sqrt{2} \approx 0.414 > 0$，$\lambda_2 = -1 - \sqrt{2} \approx -2.414 < 0$。

**(c)(iii)** 因为两个特征值一正一负，$(1,1)$ 是**鞍点 (saddle point)**——不稳定。

---

### 第三题 参考答案

**(a)(i)** 递推关系：

$$P_m^{n+1} = \frac{1}{2}P_{m-1}^n + \frac{1}{2}P_{m+1}^n$$

（到达位置 $m$ 的两种方式：上一步在 $m-1$ 向右走，或上一步在 $m+1$ 向左走。）

**(a)(ii)** 连续极限推导：

$$\begin{aligned}
\frac{P_m^{n+1} - P_m^n}{\Delta t} &= \frac{\frac{1}{2}P_{m-1}^n - P_m^n + \frac{1}{2}P_{m+1}^n}{\Delta t} \\
&= \frac{(\Delta x)^2}{2\Delta t} \cdot \frac{P_{m+1}^n - 2P_m^n + P_{m-1}^n}{(\Delta x)^2}
\end{aligned}$$

右边是二阶中心差商 $\frac{P_{m+1}^n - 2P_m^n + P_{m-1}^n}{(\Delta x)^2}$。在连续极限 $\Delta t \to 0, \Delta x \to 0$ 且 $D = \frac{(\Delta x)^2}{2\Delta t}$ 保持有限时：

$$\frac{\partial P}{\partial t} = D \frac{\partial^2 P}{\partial x^2}$$

**(b)** 验证 $G_t = D G_{xx}$：

$$G_t = \frac{1}{\sqrt{4\pi D}}\left(-\frac{1}{2}t^{-3/2} + \frac{x^2}{4D}t^{-5/2}\right) e^{-x^2/(4Dt)}$$

$$G_x = \frac{1}{\sqrt{4\pi Dt}}\left(-\frac{x}{2Dt}\right) e^{-x^2/(4Dt)}$$

$$G_{xx} = \frac{1}{\sqrt{4\pi Dt}}\left(-\frac{1}{2Dt} + \frac{x^2}{4D^2 t^2}\right) e^{-x^2/(4Dt)}$$

$$D G_{xx} = \frac{1}{\sqrt{4\pi Dt}}\left(-\frac{1}{2t} + \frac{x^2}{4Dt^2}\right) e^{-x^2/(4Dt)} = G_t. \quad \checkmark$$

归一化：令 $u = x/\sqrt{4Dt}$，$dx = \sqrt{4Dt}\, du$。

$$\int_{-\infty}^{\infty} G(x,t) dx = \frac{1}{\sqrt{4\pi Dt}} \int_{-\infty}^{\infty} e^{-x^2/(4Dt)} dx = \frac{1}{\sqrt{\pi}} \int_{-\infty}^{\infty} e^{-u^2} du = 1. \quad \checkmark$$

**(c)(i)** 特征线方程：$\frac{dx}{dt} = 3x^2$。

分离变量：$\frac{dx}{3x^2} = dt$，积分：$-\frac{1}{3x} = t + C$。

设初始位置为 $x(0) = x_0$，则 $C = -\frac{1}{3x_0}$。

$$-\frac{1}{3x} = t - \frac{1}{3x_0} \Rightarrow \frac{1}{x} = -3t + \frac{1}{x_0} \Rightarrow x(t) = \frac{x_0}{1 - 3x_0 t}$$

**(c)(ii)** 沿特征线 $u$ 保持常数：$u(x,t) = u(x_0, 0) = \frac{1}{1 + x_0^2}$。

由特征线方程解出 $x_0$：
$$x_0 = \frac{x}{1 + 3xt}$$

因此：

$$u(x,t) = \frac{1}{1 + \left(\frac{x}{1 + 3xt}\right)^2} = \frac{1}{1 + \frac{x^2}{(1 + 3xt)^2}} = \frac{(1 + 3xt)^2}{(1 + 3xt)^2 + x^2}$$

---

### 第四题 参考答案

**(a)(i)** $f(z) = (x+iy)^3 = x^3 + 3ix^2y + 3i^2 xy^2 + i^3 y^3 = (x^3 - 3xy^2) + i(3x^2y - y^3)$。

所以 $u(x,y) = x^3 - 3xy^2$，$v(x,y) = 3x^2y - y^3$。

**(a)(ii)** 验证 CR：

$u_x = 3x^2 - 3y^2$，$v_y = 3x^2 - 3y^2$。$\Rightarrow u_x = v_y$。$\checkmark$

$u_y = -6xy$，$v_x = 6xy$。$\Rightarrow u_y = -v_x$。$\checkmark$

**(a)(iii)** $u_{xx} = 6x$，$u_{yy} = -6x$，$\nabla^2 u = 0$。$\checkmark$
$v_{xx} = 6y$，$v_{yy} = -6y$？不对，重新算：$v_x = 6xy$，$v_{xx} = 6y$。$v_y = 3x^2 - 3y^2$，$v_{yy} = -6y$。$\nabla^2 v = 6y - 6y = 0$。$\checkmark$

**(b)** 计算 $I = \int_{-\infty}^{\infty} \frac{dx}{1 + x^4}$。

取上半平面围道（实轴 $-R$ 到 $R$ + 上半圆）。由留数定理：

$$I = 2\pi i \sum_{\operatorname{Im} z_k > 0} \operatorname{Res}\left(\frac{1}{1 + z^4}, z_k\right)$$

$1 + z^4 = 0$ 的根：$z_k = e^{i\pi(2k+1)/4}$，$k = 0,1,2,3$。

上半平面：$z_0 = e^{i\pi/4}$，$z_1 = e^{i3\pi/4}$。

利用 $\operatorname{Res}(1/Q, z_k) = 1/Q'(z_k) = \frac{1}{4z_k^3}$：

$$\operatorname{Res}(z_0) = \frac{1}{4e^{i3\pi/4}} = \frac{1}{4}e^{-i3\pi/4}$$

$$\operatorname{Res}(z_1) = \frac{1}{4e^{i9\pi/4}} = \frac{1}{4}e^{-i9\pi/4} = \frac{1}{4}e^{-i\pi/4}$$

$$\begin{aligned}
I &= 2\pi i \cdot \frac{1}{4}\left(e^{-i3\pi/4} + e^{-i\pi/4}\right) \\
&= \frac{\pi i}{2}\left(\cos\frac{3\pi}{4} - i\sin\frac{3\pi}{4} + \cos\frac{\pi}{4} - i\sin\frac{\pi}{4}\right) \\
&= \frac{\pi i}{2}\left(-\frac{\sqrt{2}}{2} - i\frac{\sqrt{2}}{2} + \frac{\sqrt{2}}{2} - i\frac{\sqrt{2}}{2}\right) \\
&= \frac{\pi i}{2}\left(-i\sqrt{2}\right) = \frac{\pi\sqrt{2}}{2}
\end{aligned}$$

**(c)(i)** $f(z) = \frac{1}{z^2(z-2)} = -\frac{1}{2z^2} \cdot \frac{1}{1 - z/2}$。

在 $0 < |z| < 2$：$\frac{1}{1 - z/2} = \sum_{n=0}^{\infty} \left(\frac{z}{2}\right)^n$。

$$f(z) = -\frac{1}{2z^2} \sum_{n=0}^{\infty} \frac{z^n}{2^n} = -\sum_{n=0}^{\infty} \frac{z^{n-2}}{2^{n+1}} = -\frac{1}{2z^2} - \frac{1}{4z} - \frac{1}{8} - \frac{z}{16} - \cdots$$

**(c)(ii)** $z = 0$ 是**二阶极点**（Laurent 展开最高负幂为 $z^{-2}$）。

留数 $\operatorname{Res}(f, 0) = -\frac{1}{4}$（$a_{-1}$ 项系数）。

也可以用公式：$\operatorname{Res}(f, 0) = \lim_{z \to 0} \frac{d}{dz}[z^2 f(z)] = \lim_{z \to 0} \frac{d}{dz}\left[\frac{1}{z-2}\right] = \lim_{z \to 0} \frac{-1}{(z-2)^2} = -\frac{1}{4}$。$\checkmark$

**(d)** Liouville 定理的推广。

由 Cauchy 不等式：$|f^{(n)}(0)| \leq \frac{n!}{R^n} \max_{|z|=R} |f(z)| \leq \frac{n!}{R^n} \cdot M R^3 = n! M R^{3-n}$（对充分大的 $R$）。

对 $n \geq 4$：令 $R \to \infty$，得 $|f^{(n)}(0)| \leq 0$，即 $f^{(n)}(0) = 0$。

因此 $f$ 的 Taylor 展开在 $n \geq 4$ 时所有系数为零，$f(z)$ 是次数不超过 3 的多项式。$\square$

---

### 第五题 参考答案

**(a)** 设 $u(x,t) = X(x)T(t)$，代入 $u_t = \alpha^2 u_{xx}$：

$$X(x)T'(t) = \alpha^2 X''(x)T(t)$$

$$\frac{T'(t)}{\alpha^2 T(t)} = \frac{X''(x)}{X(x)} = -\lambda$$

空间 ODE：$X''(x) + \lambda X(x) = 0$。
时间 ODE：$T'(t) + \alpha^2 \lambda T(t) = 0$。

**分离常数符号选择**：取 $-\lambda$ 且 $\lambda > 0$。理由：(1) $T$ 的 ODE 为 $T' = -\alpha^2\lambda T$，$\lambda > 0$ 确保解指数衰减（物理上热传导不可逆）；(2) $X'' + \lambda X = 0$（$\lambda > 0$）给出三角函数解，能够满足齐次 Dirichlet 边界条件。

**(b)** $X'' + \lambda X = 0$，$X(0) = X(L) = 0$。

$\lambda > 0$：$X(x) = A\sin(\sqrt{\lambda}x) + B\cos(\sqrt{\lambda}x)$。

$X(0) = 0 \Rightarrow B = 0$。
$X(L) = 0 \Rightarrow A\sin(\sqrt{\lambda}L) = 0$。非平凡解要求 $\sin(\sqrt{\lambda}L) = 0$。

$\sqrt{\lambda_n}L = n\pi \Rightarrow \lambda_n = \frac{n^2\pi^2}{L^2}, \; n = 1,2,3,\ldots$

本征函数：$X_n(x) = \sin\left(\frac{n\pi x}{L}\right)$。

时间部分：$T_n'(t) + \alpha^2 \frac{n^2\pi^2}{L^2} T_n(t) = 0 \Rightarrow T_n(t) = e^{-\alpha^2 n^2\pi^2 t/L^2}$。

**(c)** 通解（叠加所有本征模态）：

$$u(x,t) = \sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right) e^{-\alpha^2 n^2\pi^2 t/L^2}$$

由 $u(x,0) = f(x)$：

$$f(x) = \sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right)$$

利用正弦函数的正交性 $\int_0^L \sin\frac{n\pi x}{L}\sin\frac{m\pi x}{L}dx = \frac{L}{2}\delta_{nm}$：

$$B_n = \frac{2}{L} \int_0^L f(x) \sin\left(\frac{n\pi x}{L}\right) dx$$

**(d)** $f(x) = T_0$（常数）：

$$B_n = \frac{2T_0}{L} \int_0^L \sin\left(\frac{n\pi x}{L}\right) dx = \frac{2T_0}{L} \left[-\frac{L}{n\pi}\cos\left(\frac{n\pi x}{L}\right)\right]_0^L = \frac{2T_0}{n\pi}(1 - \cos n\pi)$$

$\cos n\pi = (-1)^n$，所以 $B_n = \frac{2T_0}{n\pi}(1 - (-1)^n) = \begin{cases} \frac{4T_0}{n\pi}, & n \text{ 为奇数} \\ 0, & n \text{ 为偶数} \end{cases}$

令 $n = 2k-1$（$k = 1,2,3,\ldots$）：

$$u(x,t) = \frac{4T_0}{\pi} \sum_{k=1}^{\infty} \frac{1}{2k-1} \sin\left(\frac{(2k-1)\pi x}{L}\right) \exp\left(-\alpha^2\frac{(2k-1)^2\pi^2}{L^2}t\right)$$

---

### 第六题 参考答案

**(a)(i)** Fourier 变换：$\hat{u}(k,t) = \int_{-\infty}^{\infty} u(x,t) e^{-ikx} dx$。

$u_{xx}$ 的 Fourier 变换：$(ik)^2 \hat{u} = -k^2 \hat{u}$。

PDE 变为：$\frac{d\hat{u}}{dt} = -Dk^2 \hat{u}$。

初始条件：$\hat{u}(k,0) = \mathcal{F}[\delta(x - x_0)] = e^{-ikx_0}$。

**(a)(ii)** 解 ODE：$\hat{u}(k,t) = \hat{u}(k,0) e^{-Dk^2 t} = e^{-ikx_0} e^{-Dk^2 t}$。

**(a)(iii)** Fourier 逆变换：

$$\begin{aligned}
u(x,t) &= \frac{1}{2\pi} \int_{-\infty}^{\infty} \hat{u}(k,t) e^{ikx} dk \\
&= \frac{1}{2\pi} \int_{-\infty}^{\infty} e^{-Dk^2 t} e^{ik(x - x_0)} dk
\end{aligned}$$

利用公式 $\int_{-\infty}^{\infty} e^{-ak^2 + ibk} dk = \sqrt{\frac{\pi}{a}} e^{-b^2/(4a)}$（$a = Dt, b = x - x_0$）：

$$u(x,t) = \frac{1}{2\pi} \cdot \sqrt{\frac{\pi}{Dt}} \exp\left(-\frac{(x - x_0)^2}{4Dt}\right) = \frac{1}{\sqrt{4\pi Dt}} \exp\left(-\frac{(x - x_0)^2}{4Dt}\right)$$

这就是扩散方程的基本解。$\checkmark$

**(b)(i)** 对于 $r > 0$：

$$\nabla^2 \left(\frac{1}{2\pi}\ln r\right) = \frac{1}{2\pi} \cdot \frac{1}{r}\frac{d}{dr}\left(r \cdot \frac{1}{r}\right) = 0$$

对于 $r = 0$，在包含原点的区域上积分：

$$\int_{B_\epsilon} \nabla^2\left(\frac{1}{2\pi}\ln r\right) d^2r = \oint_{\partial B_\epsilon} \nabla\left(\frac{1}{2\pi}\ln r\right) \cdot \hat{n}\, ds = \frac{1}{2\pi} \oint \frac{1}{\epsilon} \cdot \epsilon\, d\theta = 1$$

因此 $\nabla^2\left(\frac{1}{2\pi}\ln|\mathbf{r}|\right) = \delta(\mathbf{r})$。$\checkmark$

**(b)(ii)** Poisson 方程 $\nabla^2 u(\mathbf{r}) = \rho(\mathbf{r})$ 的解：

$$u(\mathbf{r}) = \frac{1}{2\pi} \int_{\mathbb{R}^2} \ln|\mathbf{r} - \mathbf{r}'| \,\rho(\mathbf{r}')\, d^2r'$$

**(c)** 奇延拓：将初值延拓为奇函数 $\tilde{u}_0(x) = \begin{cases} \delta(x - x_0), & x > 0 \\ -\delta(x + x_0), & x < 0 \end{cases}$

基本解叠加：

$$\begin{aligned}
u(x,t) &= \frac{1}{\sqrt{4\pi Dt}} \left[\exp\left(-\frac{(x - x_0)^2}{4Dt}\right) - \exp\left(-\frac{(x + x_0)^2}{4Dt}\right)\right]
\end{aligned}$$

**为什么 $u(0,t) = 0$**：在 $x = 0$ 处，两项分别为 $\exp(-x_0^2/(4Dt))$ 和 $-\exp(-x_0^2/(4Dt))$，恰好相消。这是因为奇延拓保证了 $u(-x,t) = -u(x,t)$，所以 $u(0,t) = 0$ 自动满足。

---

### 第七题 (A) 参考答案 — Frobenius 方法

**(A)(i)** $x = 0$ 是常点（系数 $P(x) = -\frac{2x}{1-x^2}, Q(x) = \frac{\ell(\ell+1)}{1-x^2}$ 在 $x = 0$ 处解析）。

设 $y = \sum_{n=0}^{\infty} c_n x^n$，$y' = \sum_{n=0}^{\infty} (n+1)c_{n+1} x^n$，$y'' = \sum_{n=0}^{\infty} (n+2)(n+1)c_{n+2} x^n$。

代入 $(1-x^2)y'' - 2xy' + \ell(\ell+1)y = 0$：

$$\sum (n+2)(n+1)c_{n+2}x^n - \sum n(n-1)c_n x^n - 2\sum n c_n x^n + \ell(\ell+1)\sum c_n x^n = 0$$

整理 $x^n$ 系数：

$$(n+2)(n+1)c_{n+2} - [n(n-1) + 2n - \ell(\ell+1)]c_n = 0$$

$$(n+2)(n+1)c_{n+2} = [n(n+1) - \ell(\ell+1)]c_n$$

$$c_{n+2} = \frac{n(n+1) - \ell(\ell+1)}{(n+2)(n+1)} c_n$$

**(A)(ii)** 当 $n = \ell$（且 $\ell$ 为整数）时，分子 $n(n+1) - \ell(\ell+1) = \ell(\ell+1) - \ell(\ell+1) = 0$。

因此 $c_{\ell+2} = 0$，进而所有更高阶的系数都为零。级数在 $\ell$ 次截断，$y(x)$ 退化为 $\ell$ 次多项式——即 Legendre 多项式 $P_\ell(x)$。$\square$

**(A)(iii)** $\ell = 2$。递推关系：

$$c_{n+2} = \frac{n(n+1) - 6}{(n+2)(n+1)} c_n$$

偶次项（$c_0$ 相关）：$c_2 = \frac{0 \cdot 1 - 6}{2 \cdot 1} c_0 = -3c_0$，$c_4 = \frac{2 \cdot 3 - 6}{4 \cdot 3} c_2 = 0$。

奇次项（$c_1$ 相关）：$c_3 = \frac{1 \cdot 2 - 6}{3 \cdot 2} c_1 = -\frac{2}{3}c_1$，$c_5 = \frac{3 \cdot 4 - 6}{5 \cdot 4} c_3 = \frac{6}{20} c_3 = \frac{3}{10} \cdot \left(-\frac{2}{3}c_1\right) = -\frac{1}{5}c_1$，不截断。

要得到多项式解，取 $c_1 = 0$（奇次全为零），只保留偶次。

$P_2(x) = c_0(1 - 3x^2)$。

归一化 $P_2(1) = 1$：$c_0(1 - 3) = -2c_0 = 1 \Rightarrow c_0 = -\frac{1}{2}$。

$$P_2(x) = -\frac{1}{2}(1 - 3x^2) = \frac{3x^2 - 1}{2}$$

---

### 第七题 (B) 参考答案 — 变分法与 Legendre 变换

**(B)(i)** Euler–Lagrange 方程：$\frac{\partial F}{\partial y} - \frac{d}{dx}\left(\frac{\partial F}{\partial y'}\right) = 0$。

$F = \frac{1}{2}(y')^2 - \frac{1}{2}\omega^2 y^2$。

$\frac{\partial F}{\partial y} = -\omega^2 y$，$\frac{\partial F}{\partial y'} = y'$，$\frac{d}{dx}\left(\frac{\partial F}{\partial y'}\right) = y''$。

Euler–Lagrange 方程：$-\omega^2 y - y'' = 0 \Rightarrow y'' + \omega^2 y = 0$。

即**简谐振子方程**（与边界条件 $y(0) = y(1) = 0$ 配合，非平凡解仅当 $\omega = n\pi$）。

**(B)(ii)** $\phi(x) = \frac{1}{2}ax^2 + bx + c$（$a > 0$，凸函数）。

Legendre 变换：$\phi^*(p) = \sup_x \{px - \phi(x)\}$。

极值条件（关于 $x$ 求导）：$p - ax - b = 0 \Rightarrow x = \frac{p - b}{a}$。

代入：

$$\phi^*(p) = p \cdot \frac{p - b}{a} - \left[\frac{1}{2}a\left(\frac{p-b}{a}\right)^2 + b\frac{p-b}{a} + c\right]$$

$$= \frac{p^2 - bp}{a} - \left[\frac{(p-b)^2}{2a} + \frac{b(p-b)}{a} + c\right]$$

$$= \frac{p^2 - bp}{a} - \frac{p^2 - 2bp + b^2}{2a} - \frac{bp - b^2}{a} - c$$

$$= \frac{2p^2 - 2bp - p^2 + 2bp - b^2 - 2bp + 2b^2}{2a} - c$$

$$= \frac{p^2 - 2bp + b^2}{2a} - c = \frac{(p - b)^2}{2a} - c$$

**(B)(iii)** $S(E,V,N) = N\left[\ln V + \frac{3}{2}\ln E - \frac{5}{2}\ln N\right]$。

$$\begin{aligned}
\psi(\beta,\alpha) &= \sup_{E,V} \{\beta E + \alpha V - S(E,V,N)\} \\
&= \sup_E \{\beta E - N\frac{3}{2}\ln E\} + \sup_V \{\alpha V - N\ln V\} + N\frac{5}{2}\ln N
\end{aligned}$$

对 $E$ 求极值：$\beta - \frac{3N}{2E} = 0 \Rightarrow E = \frac{3N}{2\beta}$。

对 $V$ 求极值：$\alpha - \frac{N}{V} = 0 \Rightarrow V = \frac{N}{\alpha}$。

代入：

$$\begin{aligned}
\psi(\beta,\alpha) &= \beta \cdot \frac{3N}{2\beta} - N\frac{3}{2}\ln\left(\frac{3N}{2\beta}\right) + \alpha \cdot \frac{N}{\alpha} - N\ln\left(\frac{N}{\alpha}\right) + N\frac{5}{2}\ln N \\
&= \frac{3N}{2} - N\frac{3}{2}\ln\left(\frac{3N}{2}\right) + N\frac{3}{2}\ln\beta + N - N\ln N + N\ln\alpha + N\frac{5}{2}\ln N \\
&= \frac{5N}{2} + N\ln\alpha + N\frac{3}{2}\ln\beta - N\frac{3}{2}\ln\left(\frac{3N}{2}\right) - N\ln N + N\frac{5}{2}\ln N
\end{aligned}$$

验证对偶关系：

$$\frac{\partial\psi}{\partial\beta} = \frac{3N}{2\beta} = E \;\checkmark \qquad \frac{\partial\psi}{\partial\alpha} = \frac{N}{\alpha} = V \;\checkmark$$

---

> **试卷结束。祝考试顺利！**

---

*PHYS 2003 Mathematical Methods of Physics — Mock Exam v1.0*

---

# 附录 B：矢量分析公式汇总

> **Vector Calculus Formulas — Gradient, Divergence, Curl & Laplacian**

---

## B.1 一维 (1D)

在一维空间中，矢量分析退化为标量微积分：

| 算子 | 表达式 | 说明 |
|------|--------|------|
| **梯度** $\nabla f$ | $\frac{df}{dx}$ | 标量场的"导数" |
| **散度** $\nabla \cdot \mathbf{F}$ | $\frac{dF}{dx}$ | 矢量场 $F(x)\hat{x}$ 的"导数" |
| **旋度** $\nabla \times \mathbf{F}$ | 无定义 | 一维空间不存在旋度 |
| **Laplacian** $\nabla^2 f$ | $\frac{d^2f}{dx^2}$ | 标量场的二阶导数 |

一维中不存在旋度概念，因为旋度本质上是二维以上的"面"性质。

---

## B.2 二维 (2D)

### B.2.1 直角坐标 (Cartesian Coordinates) $(x, y)$

| 算子 | 表达式 |
|------|--------|
| **梯度** | $\nabla f = \frac{\partial f}{\partial x}\hat{x} + \frac{\partial f}{\partial y}\hat{y}$ |
| **散度** | $\nabla \cdot \mathbf{F} = \frac{\partial F_x}{\partial x} + \frac{\partial F_y}{\partial y}$ |
| **旋度 (标量)** | $\nabla \times \mathbf{F} = \frac{\partial F_y}{\partial x} - \frac{\partial F_x}{\partial y}$ |
| **Laplacian** | $\nabla^2 f = \frac{\partial^2 f}{\partial x^2} + \frac{\partial^2 f}{\partial y^2}$ |

> **注**：二维旋度是一个**标量**（或理解为指向 $z$ 方向的矢量 $\nabla \times \mathbf{F} = (\frac{\partial F_y}{\partial x} - \frac{\partial F_x}{\partial y})\hat{z}$）。

### B.2.2 极坐标 (Polar Coordinates) $(r, \theta)$

坐标变换：$x = r\cos\theta,\; y = r\sin\theta$，$r \geq 0,\; 0 \leq \theta < 2\pi$

| 算子 | 表达式 |
|------|--------|
| **梯度** | $\nabla f = \frac{\partial f}{\partial r}\hat{r} + \frac{1}{r}\frac{\partial f}{\partial \theta}\hat{\theta}$ |
| **散度** | $\nabla \cdot \mathbf{F} = \frac{1}{r}\frac{\partial}{\partial r}(rF_r) + \frac{1}{r}\frac{\partial F_\theta}{\partial \theta}$ |
| **旋度 (标量)** | $\nabla \times \mathbf{F} = \frac{1}{r}\frac{\partial}{\partial r}(rF_\theta) - \frac{1}{r}\frac{\partial F_r}{\partial \theta}$ |
| **Laplacian** | $\nabla^2 f = \frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial f}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2 f}{\partial \theta^2}$ |

> **推导要点**：由链式法则 $\frac{\partial}{\partial x} = \cos\theta\frac{\partial}{\partial r} - \frac{\sin\theta}{r}\frac{\partial}{\partial \theta}$、$\frac{\partial}{\partial y} = \sin\theta\frac{\partial}{\partial r} + \frac{\cos\theta}{r}\frac{\partial}{\partial \theta}$ 代入直角坐标公式即可得到。

---

## B.3 三维 (3D)

### B.3.1 直角坐标 (Cartesian Coordinates) $(x, y, z)$

| 算子 | 表达式 |
|------|--------|
| **梯度** | $\nabla f = \frac{\partial f}{\partial x}\hat{x} + \frac{\partial f}{\partial y}\hat{y} + \frac{\partial f}{\partial z}\hat{z}$ |
| **散度** | $\nabla \cdot \mathbf{F} = \frac{\partial F_x}{\partial x} + \frac{\partial F_y}{\partial y} + \frac{\partial F_z}{\partial z}$ |
| **旋度** | $\nabla \times \mathbf{F} = \begin{vmatrix} \hat{x} & \hat{y} & \hat{z} \\ \frac{\partial}{\partial x} & \frac{\partial}{\partial y} & \frac{\partial}{\partial z} \\ F_x & F_y & F_z \end{vmatrix} = \left(\frac{\partial F_z}{\partial y} - \frac{\partial F_y}{\partial z}\right)\hat{x} + \left(\frac{\partial F_x}{\partial z} - \frac{\partial F_z}{\partial x}\right)\hat{y} + \left(\frac{\partial F_y}{\partial x} - \frac{\partial F_x}{\partial y}\right)\hat{z}$ |
| **Laplacian** | $\nabla^2 f = \frac{\partial^2 f}{\partial x^2} + \frac{\partial^2 f}{\partial y^2} + \frac{\partial^2 f}{\partial z^2}$ |

### B.3.2 柱坐标 (Cylindrical Coordinates) $(r, \theta, z)$

坐标变换：$x = r\cos\theta,\; y = r\sin\theta,\; z = z$，$r \geq 0,\; 0 \leq \theta < 2\pi$

| 算子 | 表达式 |
|------|--------|
| **梯度** | $\nabla f = \frac{\partial f}{\partial r}\hat{r} + \frac{1}{r}\frac{\partial f}{\partial \theta}\hat{\theta} + \frac{\partial f}{\partial z}\hat{z}$ |
| **散度** | $\nabla \cdot \mathbf{F} = \frac{1}{r}\frac{\partial}{\partial r}(rF_r) + \frac{1}{r}\frac{\partial F_\theta}{\partial \theta} + \frac{\partial F_z}{\partial z}$ |
| **旋度** | $\nabla \times \mathbf{F} = \left(\frac{1}{r}\frac{\partial F_z}{\partial \theta} - \frac{\partial F_\theta}{\partial z}\right)\hat{r} + \left(\frac{\partial F_r}{\partial z} - \frac{\partial F_z}{\partial r}\right)\hat{\theta} + \frac{1}{r}\left(\frac{\partial}{\partial r}(rF_\theta) - \frac{\partial F_r}{\partial \theta}\right)\hat{z}$ |
| **Laplacian** | $\nabla^2 f = \frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial f}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2 f}{\partial \theta^2} + \frac{\partial^2 f}{\partial z^2}$ |

### B.3.3 球坐标 (Spherical Coordinates) $(r, \theta, \phi)$

坐标变换：$x = r\sin\theta\cos\phi,\; y = r\sin\theta\sin\phi,\; z = r\cos\theta$，$r \geq 0,\; 0 \leq \theta \leq \pi,\; 0 \leq \phi < 2\pi$

| 算子 | 表达式 |
|------|--------|
| **梯度** | $\nabla f = \frac{\partial f}{\partial r}\hat{r} + \frac{1}{r}\frac{\partial f}{\partial \theta}\hat{\theta} + \frac{1}{r\sin\theta}\frac{\partial f}{\partial \phi}\hat{\phi}$ |
| **散度** | $\nabla \cdot \mathbf{F} = \frac{1}{r^2}\frac{\partial}{\partial r}(r^2 F_r) + \frac{1}{r\sin\theta}\frac{\partial}{\partial \theta}(\sin\theta F_\theta) + \frac{1}{r\sin\theta}\frac{\partial F_\phi}{\partial \phi}$ |
| **旋度** | $\nabla \times \mathbf{F} = \frac{1}{r\sin\theta}\left[\frac{\partial}{\partial \theta}(\sin\theta F_\phi) - \frac{\partial F_\theta}{\partial \phi}\right]\hat{r} + \frac{1}{r}\left[\frac{1}{\sin\theta}\frac{\partial F_r}{\partial \phi} - \frac{\partial}{\partial r}(rF_\phi)\right]\hat{\theta} + \frac{1}{r}\left[\frac{\partial}{\partial r}(rF_\theta) - \frac{\partial F_r}{\partial \theta}\right]\hat{\phi}$ |
| **Laplacian** | $\nabla^2 f = \frac{1}{r^2}\frac{\partial}{\partial r}\left(r^2\frac{\partial f}{\partial r}\right) + \frac{1}{r^2\sin\theta}\frac{\partial}{\partial \theta}\left(\sin\theta\frac{\partial f}{\partial \theta}\right) + \frac{1}{r^2\sin^2\theta}\frac{\partial^2 f}{\partial \phi^2}$ |

---

## B.4 重要矢量恒等式

设 $f, g$ 为标量场，$\mathbf{F}, \mathbf{G}$ 为矢量场。

$$\nabla(fg) = f\nabla g + g\nabla f$$

$$\nabla \cdot (f\mathbf{F}) = f\nabla \cdot \mathbf{F} + \nabla f \cdot \mathbf{F}$$

$$\nabla \times (f\mathbf{F}) = f\nabla \times \mathbf{F} + \nabla f \times \mathbf{F}$$

$$\nabla \cdot (\mathbf{F} \times \mathbf{G}) = \mathbf{G} \cdot (\nabla \times \mathbf{F}) - \mathbf{F} \cdot (\nabla \times \mathbf{G})$$

$$\nabla \times (\nabla \times \mathbf{F}) = \nabla(\nabla \cdot \mathbf{F}) - \nabla^2 \mathbf{F}$$

$$\nabla \times (\nabla f) = \mathbf{0} \quad \text{(梯度场无旋)}$$

$$\nabla \cdot (\nabla \times \mathbf{F}) = 0 \quad \text{(旋度场无散)}$$

$$\nabla^2(fg) = f\nabla^2 g + 2\nabla f \cdot \nabla g + g\nabla^2 f$$

---

## B.5 积分定理

### Gauss 散度定理 (Divergence Theorem)

$$\int_V \nabla \cdot \mathbf{F} \, dV = \oint_{\partial V} \mathbf{F} \cdot \hat{n} \, dS$$

> 体积分中的"源" = 边界上的"通量"。

### Stokes 旋度定理 (Stokes' Theorem)

$$\int_S (\nabla \times \mathbf{F}) \cdot \hat{n} \, dS = \oint_{\partial S} \mathbf{F} \cdot d\mathbf{r}$$

> 曲面上的"涡旋" = 边界上的"环量"。

### Green 恒等式

第一 Green 恒等式：
$$\int_V (f\nabla^2 g + \nabla f \cdot \nabla g) \, dV = \oint_{\partial V} f \frac{\partial g}{\partial n} \, dS$$

第二 Green 恒等式（对称形式）：
$$\int_V (f\nabla^2 g - g\nabla^2 f) \, dV = \oint_{\partial V} \left(f\frac{\partial g}{\partial n} - g\frac{\partial f}{\partial n}\right) dS$$

---

## B.6 Helmholtz 分解

任意良好的矢量场 $\mathbf{F}$ 可以唯一分解为：

$$\mathbf{F} = -\nabla\phi + \nabla \times \mathbf{A}$$

其中：
- $-\nabla\phi$ 是**无旋部分**（irrotational / curl-free）
- $\nabla \times \mathbf{A}$ 是**无散部分**（solenoidal / divergence-free）

且 $\phi$ 满足 Poisson 方程 $\nabla^2\phi = -\nabla \cdot \mathbf{F}$。

---

# 附录 C：main.pdf Part 1–5 原文

> **PHYS2003 Review — Hong Qian (June 18, 2026)**
>
> 以下内容摘录自 main.pdf 第 1–5 部分的英文原文，按原始结构整理。

---

## C.1 Ordinary Differential Equations (ODE)

### C.1.1 ODE with Constant Coefficients

There are two completely equivalent expressions for such an ODE:

**Matrix form:**
$$\frac{d\mathbf{x}}{dt} = A\mathbf{x}$$
where $A$ is an $n \times n$ constant matrix, and $\mathbf{x}$ is an $n$-vector.

**Scalar $n$-th order form:**
$$\frac{d^n y(t)}{dt^n} + b\frac{d^{n-1}y(t)}{dt^{n-1}} + c\frac{d^{n-2}y(t)}{dt^{n-2}} + \cdots + w\frac{dy}{dt} + y = 0$$

The general solution has the form:
$$y(t) = C_1 e^{\lambda_1 t} + C_2 e^{\lambda_2 t} + \cdots + C_n e^{\lambda_n t}$$

**Matrix exponential solution:**
$$\mathbf{x}(t) = e^{At}\mathbf{x}(0), \quad e^{At} \triangleq \sum_{k=0}^{\infty} \frac{A^k t^k}{k!}$$

> When there are double roots for $\lambda$'s, the corresponding eigenfunctions are $e^{\lambda t}$ and $t e^{\lambda t}$. All these are hidden in the matrix exponential formula.

### C.1.2 ODEs with Varying Coefficients

$$\frac{d^2 x}{dt^2} + \alpha(t)\frac{dx}{dt} + \beta(t)x(t) = 0$$

Or written in the form more common in PDE derivations:
$$\frac{d^2 y}{dx^2} + \alpha(x)\frac{dy}{dx} + \beta(x)y(x) = 0$$

**Key concepts:**

- **Regular point**: Solution via **Frobenius method** based on power series.
- **Regular singular point**: Still solvable by Frobenius method with an indicial equation determining the behavior at the singular point.
- **Boundary value problem (BVP)**: ODEs from PDEs come with boundary conditions rather than initial conditions — e.g., $y(a) = y_a$ and $y(b) = y_b$.
- BVP may NOT have a solution for arbitrary parameters — this leads to **eigenvalues**.

> The discrete eigenvalues match the optical spectral lines from atoms — one of the most important parts of quantum mechanics.

**Sturm–Liouville Theory:**

The second-order ODE with variable coefficients becomes the Sturm–Liouville operator with boundary conditions:

$$\frac{d}{dx}\left[p(x)\frac{dy}{dx}\right] + q(x)y(x) = \lambda w(x)y$$

Define the Sturm–Liouville operator:
$$L[y] \triangleq \frac{1}{w(x)}\left[\frac{d}{dx}\left(p(x)\frac{dy}{dx}\right) + q(x)y(x)\right]$$

**Self-adjointness (Hermitian property):**

Define inner product: $\langle\phi, \psi\rangle = \int \phi(x)\psi(x)w(x)dx$.

The operator $L$ is self-adjoint if $\langle L\phi, \psi\rangle = \langle\phi, L\psi\rangle$.

By integration by parts:
$$\langle L\phi, \psi\rangle = \langle\phi, L\psi\rangle + \left[p(x)\left(\psi\frac{d\phi}{dx} - \phi\frac{d\psi}{dx}\right)\right]_a^b$$

The boundary term vanishes under:
- **Dirichlet**: $\phi(a) = \phi(b) = 0$
- **Neumann**: $\phi'(a) = \phi'(b) = 0$
- **Robin (mixed)**: $\alpha\phi(a) + \beta\phi'(a) = 0$

This verifies that all three boundary condition types yield a self-adjoint Sturm–Liouville operator.

---

## C.2 Partial Differential Equations (PDE)

### C.2.1 Physical Origins

**Wave equation** (hyperbolic, similar to $x^2 - y^2$):
$$\frac{1}{c^2}\frac{\partial^2 u}{\partial t^2} - \frac{\partial^2 u}{\partial x^2} - \frac{\partial^2 u}{\partial y^2} - \frac{\partial^2 u}{\partial z^2} = 0$$

**Heat/Diffusion equation** (parabolic, similar to $x = y^2$):
$$\frac{\partial u}{\partial t} - D\frac{\partial^2 u}{\partial x^2} = 0$$

**Laplace equation** (elliptic, similar to $x^2 + y^2 + z^2$):
$$\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} + \frac{\partial^2 u}{\partial z^2} = 0$$

### C.2.2 Separation of Variables

Assume $u(x,y,z,t) = X(x)Y(y)Z(z)T(t)$ and substitute into the Helmholtz equation:
$$c^{-2}\frac{\partial^2 u}{\partial t^2} - \frac{\partial^2 u}{\partial x^2} - \frac{\partial^2 u}{\partial y^2} - \frac{\partial^2 u}{\partial z^2} = -\mu u$$

This yields:
$$c^{-2}\frac{1}{T}\frac{d^2T}{dt^2} - \frac{1}{X}\frac{d^2X}{dx^2} - \frac{1}{Y}\frac{d^2Y}{dy^2} - \frac{1}{Z}\frac{d^2Z}{dz^2} = -\mu$$

Each term must be constant individually:
$$\begin{aligned}
c^{-2}\frac{d^2T}{dt^2} &= \alpha T & \frac{d^2X}{dx^2} &= \beta X \\
\frac{d^2Y}{dy^2} &= \gamma Y & \frac{d^2Z}{dz^2} &= \delta Z
\end{aligned}$$
with $\alpha - \beta - \gamma - \delta = -\mu$.

> The PDE under separation of variables becomes many second-order ODEs — Sturm–Liouville eigenvalue systems!

In spherical coordinates, the radial part becomes (from the Laplacian):
$$r^2\frac{\partial^2 R}{\partial r^2} + 2r\frac{\partial R}{\partial r} + \cdots$$

This directly leads to the eigenvalue problem of general Sturm–Liouville theory.

---

## C.3 Function of Complex Variables

### C.3.1 Analytic Function and Cauchy–Riemann Relation

The most important concept is **analyticity**: differentiability of a complex function leads to the Cauchy–Riemann condition between the real and imaginary parts.

This is analogous to a vector field derived from a potential function $U(x,y)$:
$$F(x,y) = \frac{\partial U}{\partial x}, \quad G(x,y) = \frac{\partial U}{\partial y}$$

Integration over any closed path is zero; the vector field has zero curl:
$$\frac{\partial F}{\partial y} = \frac{\partial G}{\partial x} = \frac{\partial^2 U}{\partial x \partial y}$$

An analytic function that is differentiable once in a neighborhood implies it is differentiable infinitely many times — it has a **Taylor series representation**.

### C.3.2 Cauchy Theorem and Cauchy Formula

**Cauchy theorem**: A contour integral over a loop is zero if the function is analytic inside.

**Cauchy formula**: A complex function can be expressed in terms of a contour integral.

For a contour integral containing a singularity, the function has a **Laurent expansion** with negative powers at the singularity. The integral depends **only on the $z^{-1}$ term** — this leads to the concept of a **residue**.

> A complex contour integral needs only to compute the residue(s).

### C.3.3 Conformal Mapping

Discussed briefly but **not on the exam**.

---

## C.4 Fourier Series and Fourier Transforms

Fourier series and Fourier transform are really **infinite-dimensional linear algebra** using bases — sine and cosine functions are a set of bases for the infinite-dimensional Hilbert space of functions.

**Key practical facts:**

- Fourier transform of a convolution = product of Fourier transforms.
- Fourier transform of a Gaussian is a Gaussian:
  $$\int_{-\infty}^{\infty} e^{i\xi x} e^{-\frac{(x-\mu)^2}{2\sigma^2}} dx \propto e^{-\frac{\sigma^2\xi^2}{2}}$$
  (Important in quantum mechanics — uncertainty principle).

**General eigenfunction expansions**: In principle, there are infinite series in terms of complete bases from eigenfunctions of other differential equations: **Bessel functions**, **Legendre polynomials**, etc. The logic is completely identical to Fourier series.

---

## C.5 Green's Functions

Green's function method solves **linear inhomogeneous problems**. Inhomogeneity can be:

- In the equation: $L[y] = f$
- In the boundary conditions: e.g., $u(0) = a$, $u(L) = b$

### Core Idea

Solve $L[G] = \delta(x - x_0)$ first. Let its solution be $G(x, x_0)$. Then:
$$y(x) = \int G(x, \xi)f(\xi)\,d\xi$$

In the mathematical theory of differential equations, it is considered **solved** once expressed as an integral.

### Eigenfunction Expansion Perspective

Let $\{\phi_n(x)\}$ be a complete orthonormal set of eigenfunctions: $L[\phi_n] = \lambda_n \phi_n$.

Expand both $y$ and $f$:
$$y(x) = \sum_n a_n \phi_n(x), \quad f(x) = \sum_n b_n \phi_n(x)$$

Then $L[y] = \sum_n a_n \lambda_n \phi_n(x) = \sum_n b_n \phi_n(x)$, so:
$$a_n = \frac{b_n}{\lambda_n}$$

Therefore:
$$y(x) = \sum_n \frac{b_n}{\lambda_n} \phi_n(x) = \sum_n \frac{1}{\lambda_n} \phi_n(x) \int f(\xi)\phi_n(\xi)\,d\xi$$

The Green's function is:
$$G(x,\xi) = \sum_n \frac{\phi_n(x)\phi_n(\xi)}{\lambda_n}$$

### Dirac Notation

In Dirac notation, $|\phi_n\rangle$ is column vector, $\langle\phi_n|$ is row vector:

$$\sum_n |\phi_n\rangle\langle\phi_n| = I \quad \text{(completeness / identity)}$$

$$L = \sum_n \lambda_n |\phi_n\rangle\langle\phi_n|, \quad L^{-1} = \sum_n \lambda_n^{-1} |\phi_n\rangle\langle\phi_n|$$

This is the **inverse operator** of $L$ — the Green's function is precisely $L^{-1}$ expressed in coordinate representation.

---

> *These notes from main.pdf represent Prof. Hong Qian's perspective on the course structure, emphasizing the conceptual unity across ODEs, PDEs, complex analysis, Fourier methods, and Green's functions.*
