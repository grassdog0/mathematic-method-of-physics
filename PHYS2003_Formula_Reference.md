# PHYS 2003 数学物理方法 公式速查手册

> **Mathematical Methods of Physics — Condensed Formula Reference**
>
> 仅含公式与关键词，推导、证明、例题均已省略。配合教材和讲义使用。

---

## 1. 方程分类框架

| 维度 | 分类 |
|------|------|
| 自变量个数 | ODE（常微分方程）vs PDE（偏微分方程） |
| 线性性 | Linear（线性）vs Nonlinear（非线性） |
| 系数 | Constant coefficient（常系数）vs Variable coefficient（变系数） |
| 定解条件 | IVP（初值问题）vs BVP（边值问题） |
| 数域 | Real（实变量）vs Complex（复变量） |

---

## 2. 常微分方程 (ODE)

### 2.1 一阶方程

**分离变量型**：$\displaystyle\frac{dy}{dt} = f(t)g(y) \;\Rightarrow\; \int\frac{dy}{g(y)} = \int f(t)dt$

**一阶线性齐次**：$y' + p(t)y = 0 \;\Rightarrow\; y(t) = C\exp\!\bigl(-\int p(t)dt\bigr)$

**一阶线性非齐次**：$y' + p(t)y = q(t)$

- 积分因子：$\mu(t) = \exp\!\bigl(\int p(t)dt\bigr)$
- 通解：$y(t) = \frac{1}{\mu(t)}\bigl(\int\mu(t)q(t)dt + C\bigr) = y_h(t) + y_p(t)$

**Logistic 方程**：$\displaystyle\frac{dX}{dt} = rX\!\left(1 - \frac{X}{K}\right)$

$$X(t) = \frac{X_0 K e^{rt}}{K + X_0(e^{rt} - 1)}, \quad \lim_{t\to\infty}X(t) = K$$

### 2.2 高阶线性常系数齐次 ODE

标准形式：$a_n y^{(n)} + a_{n-1}y^{(n-1)} + \cdots + a_0 y = 0$

**特征方程**：$a_n\lambda^n + \cdots + a_0 = 0$（代入 $y = e^{\lambda t}$）

**二阶分类**（$a\ddot{x} + b\dot{x} + cx = 0,\; \Delta = b^2 - 4ac$）：

| $\Delta$ | 类型 | 通解 |
|----------|------|------|
| $>0$ | 过阻尼 | $x = Ae^{\lambda_1 t} + Be^{\lambda_2 t}$ |
| $=0$ | 临界阻尼 | $x = (A + Bt)e^{\lambda t}$ |
| $<0$ | 欠阻尼 | $x = e^{-\frac{b}{2a}t}(A\cos\omega t + B\sin\omega t),\;\omega = \frac{\sqrt{4ac-b^2}}{2a}$ |

**能量函数**：$E(t) = \frac12 a\dot{x}^2 + \frac12 cx^2,\quad \frac{dE}{dt} = -b\dot{x}^2 \leq 0$

### 2.3 高阶非齐次方程

**叠加原理**：$y = \sum c_i y_i + y_p$（齐次通解 + 特解）

**待定系数法**：$y_p$ 形式 $= f(t)$ 的形式 $\times\, t^m$（$m =$ 共振重数）

**常数变易法**：$y_p = \sum u_i(t)y_i(t)$，$u_i'$ 由线性方程组确定

### 2.4 线性 ODE 系统

矩阵形式：$\dot{\mathbf{x}} = A\mathbf{x} \;\Rightarrow\; \mathbf{x}(t) = e^{At}\mathbf{x}(0)$

$$e^{At} = I + At + \frac{A^2t^2}{2!} + \cdots$$

**Jordan 分解**：$A = \lambda I + N,\; N^k = 0 \;\Rightarrow\; e^{At} = e^{\lambda t}\sum_{i=0}^{k-1}\frac{N^i t^i}{i!}$

**Liouville 公式**：$\displaystyle W(t) = W(t_0)\exp\!\bigl(\int_{t_0}^t \operatorname{tr}A(s)ds\bigr)$

**离散递推**（$x_{n+1} = ax_n + bx_{n-1}$）：特征方程 $\lambda^2 - a\lambda - b = 0$

- $\lambda_1 \neq \lambda_2$：$x_n = A\lambda_1^n + B\lambda_2^n$
- $\lambda_1 = \lambda_2$：$x_n = (C + Dn)\lambda^n$

### 2.5 非线性 ODE 定性分析

**平衡点**：$f(x_*,y_*) = g(x_*,y_*) = 0$

**Jacobian 线性化**：$J = \begin{pmatrix} f_x & f_y \\ g_x & g_y \end{pmatrix}_{(x_*,y_*)}$

**二维稳定性分类**（$\tau = \operatorname{tr}J,\;\Delta = \det J$）：

| 条件 | 类型 |
|------|------|
| $\Delta < 0$ | 鞍点（不稳定） |
| $\Delta > 0,\tau < 0,\tau^2 > 4\Delta$ | 稳定结点 |
| $\Delta > 0,\tau > 0,\tau^2 > 4\Delta$ | 不稳定结点 |
| $\Delta > 0,\tau < 0,\tau^2 < 4\Delta$ | 稳定螺旋 |
| $\Delta > 0,\tau > 0,\tau^2 < 4\Delta$ | 不稳定螺旋 |
| $\Delta > 0,\tau = 0$ | 中心 |

**鞍结分岔**：$\dot{x} = x^2 + \lambda$
- $\lambda < 0$：无平衡点；$\lambda = 0$：$x=0$（临界）；$\lambda > 0$：$x = \pm\sqrt{\lambda}$

**Lotka–Volterra**：守恒量 $ue^{-u}v^\gamma e^{-\gamma v} = K$

---

## 3. 从 ODE 到 PDE

### 3.1 随机游走 $\to$ 扩散方程

离散：$P_m^{n+1} = \frac12 P_{m-1}^n + \frac12 P_{m+1}^n$

连续极限（$D = (\Delta x)^2/(2\Delta t)$ 有限）：

$$\frac{\partial P}{\partial t} = D\frac{\partial^2 P}{\partial x^2}$$

### 3.2 耦合振子 $\to$ 波动方程

$m\ddot{u}_n = k(u_{n+1} - 2u_n + u_{n-1})$，连续极限（$a^2 = k(\Delta x)^2/m$）：

$$\frac{\partial^2 u}{\partial t^2} = a^2\frac{\partial^2 u}{\partial x^2}$$

### 3.3 一阶 PDE 特征线法

**输运方程**：$\displaystyle\frac{\partial v}{\partial t} + F(x)\frac{\partial v}{\partial x} = 0$，沿 $\frac{dx}{dt} = F(x)$，$v$ 常数

**守恒律**：$\displaystyle\frac{\partial u}{\partial t} + \frac{\partial}{\partial x}(F(x)u) = 0$，总量 $\int u\,dx$ 守恒

---

## 4. 偏微分方程 (PDE)

### 4.1 二阶 PDE 分类

$A u_{xx} + 2B u_{xy} + C u_{yy} + \cdots = G$，判别式 $\Delta = B^2 - AC$

| $\Delta$ | 类型 | 标准例 |
|----------|------|--------|
| $<0$ | 椭圆型 | $\nabla^2 u = 0$ |
| $=0$ | 抛物型 | $u_t = D u_{xx}$ |
| $>0$ | 双曲型 | $u_{tt} = a^2 u_{xx}$ |

### 4.2 扩散方程

$$\frac{\partial u}{\partial t} = D\frac{\partial^2 u}{\partial x^2}$$

**基本解**：$\displaystyle G(x,t) = \frac{1}{\sqrt{4\pi Dt}}\exp\!\left(-\frac{x^2}{4Dt}\right),\; t > 0$

性质：$\int G\,dx = 1,\quad \lim_{t\to0^+}G = \delta(x)$

**Poisson 积分公式**：$\displaystyle u(x,t) = \int_{-\infty}^{\infty} u_0(x')G(x-x',t)dx'$

### 4.3 波动方程

$$\frac{\partial^2 u}{\partial t^2} = a^2\frac{\partial^2 u}{\partial x^2}$$

**d'Alembert 公式**：

$$u(x,t) = \frac12[g(x-at) + g(x+at)] + \frac{1}{2a}\int_{x-at}^{x+at} h(z)dz$$

**边界条件**：$u(0,t)=0$（Dirichlet）$\to$ 奇延拓；$u_x(0,t)=0$（Neumann）$\to$ 偶延拓

---

## 5. 复分析 (Complex Analysis)

### 5.1 基本概念

$z = x + iy = re^{i\theta},\quad f(z) = u(x,y) + iv(x,y)$

**Cauchy–Riemann 方程**：

$$u_x = v_y,\quad u_y = -v_x \qquad \text{（笛卡尔）}$$

$$\frac{\partial u}{\partial r} = \frac{1}{r}\frac{\partial v}{\partial\theta},\quad \frac{1}{r}\frac{\partial u}{\partial\theta} = -\frac{\partial v}{\partial r} \qquad \text{（极坐标）}$$

**调和共轭**：$v = \int(-u_y dx + u_x dy) + C$

**几何意义**：$\nabla u \perp \nabla v,\; |\nabla u| = |\nabla v|$（$f'(z_0) \neq 0$ 处共形映射）

### 5.2 奇点分类

**支点**：$\sqrt{z-a}$ 在 $z=a$ 和 $\infty$ 处为支点

**孤立奇点**（按 Laurent 展开负幂项）：

| 类型 | 负幂项 |
|------|--------|
| 可去奇点 | 无 |
| $m$ 阶极点 | $a_{-m} \neq 0$，更低的幂为零 |
| 本性奇点 | 无穷多 |

### 5.3 Cauchy 理论

**Cauchy 积分定理**：$f$ 解析 $\Rightarrow \oint_\gamma f(z)dz = 0$

**Cauchy 积分公式**：

$$f^{(n)}(z_0) = \frac{n!}{2\pi i}\oint_\gamma \frac{f(z)}{(z-z_0)^{n+1}}dz$$

**Cauchy 不等式**：$|f^{(n)}(z_0)| \leq \frac{n!M}{r^n}$

**Liouville 定理**：有界整函数必为常数

**最大模原理**：非恒常解析函数的模在内部取不到最大值

### 5.4 级数展开

**Taylor**（$|z-z_0| < R$）：$f(z) = \sum_{n=0}^{\infty} a_n(z-z_0)^n,\; a_n = f^{(n)}(z_0)/n!$

**Laurent**（$r < |z-z_0| < R$）：$f(z) = \sum_{n=-\infty}^{\infty} a_n(z-z_0)^n$

> 先确认区域，再做展开！

**常见展开**：$f(z) = \frac{1}{z(z-1)}$

- $0 < |z| < 1$：$f(z) = -\frac{1}{z} - \sum_{n=0}^{\infty} z^n$
- $|z| > 1$：$f(z) = \sum_{n=1}^{\infty} z^{-n-1}$

### 5.5 留数定理

$$\oint_\gamma f(z)dz = 2\pi i\sum_{k=1}^m \operatorname{Res}(f, a_k)$$

**留数计算**：

- 一阶极点（$f = P/Q$）：$\displaystyle\operatorname{Res}(f,a) = \frac{P(a)}{Q'(a)}$

- $m$ 阶极点：$\displaystyle\operatorname{Res}(f,a) = \frac{1}{(m-1)!}\lim_{z\to a}\frac{d^{m-1}}{dz^{m-1}}\bigl[(z-a)^m f(z)\bigr]$

### 5.6 双曲函数关系

$\sin(ix) = i\sinh x,\;\cos(ix) = \cosh x,\;\tan(ix) = i\tanh x$

$\arctan(iy) = \frac{i}{2}\ln\left(\frac{1+y}{1-y}\right)$

---

## 6. 变系数 ODE 与 Frobenius 方法

### 6.1 Euler–Cauchy 方程

$x^2 y'' + p_1 x y' + p_0 y = 0$

变换 $x = e^t$：$\displaystyle\frac{d^2y}{dt^2} + (p_1-1)\frac{dy}{dt} + p_0 y = 0$

矩阵形式：$\begin{pmatrix} y(x) \\ xy'(x) \end{pmatrix} = x^A\begin{pmatrix} y(1) \\ y'(1) \end{pmatrix}$

### 6.2 Frobenius 方法

正则奇点处 $y(x) = \sum_{n=0}^{\infty} a_n x^{n+r}$

**指标方程**：$r(r-1) + p(0)r + q(0) = 0$

两根差为整数时，第二个解可能含 $\ln x$ 项。

### 6.3 Legendre 方程

$$(1-x^2)y'' - 2xy' + \ell(\ell+1)y = 0$$

递推：$c_{k+2} = \frac{k(k+1) - \ell(\ell+1)}{(k+2)(k+1)}c_k$

$\ell$ 为整数时级数截断 $\to$ Legendre 多项式

**Rodrigues 公式**：$P_\ell(x) = \frac{1}{2^\ell\ell!}\frac{d^\ell}{dx^\ell}(x^2-1)^\ell$

**连带 Legendre 函数**：$P_\ell^m(x) = (1-x^2)^{m/2}\frac{d^m}{dx^m}P_\ell(x)$

---

## 7. 曲线坐标与分离变量法

### 7.1 常见坐标系的 Laplacian

**二维极坐标** $(r,\theta)$：
$$\nabla^2 f = \frac{1}{r}\frac{\partial}{\partial r}\!\left(r\frac{\partial f}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2 f}{\partial \theta^2}$$

**三维柱坐标** $(r,\theta,z)$：
$$\nabla^2 f = \frac{1}{r}\frac{\partial}{\partial r}\!\left(r\frac{\partial f}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2 f}{\partial \theta^2} + \frac{\partial^2 f}{\partial z^2}$$

**三维球坐标** $(r,\theta,\phi)$：
$$\nabla^2 f = \frac{1}{r^2}\frac{\partial}{\partial r}\!\left(r^2\frac{\partial f}{\partial r}\right) + \frac{1}{r^2\sin\theta}\frac{\partial}{\partial\theta}\!\left(\sin\theta\frac{\partial f}{\partial\theta}\right) + \frac{1}{r^2\sin^2\theta}\frac{\partial^2 f}{\partial \phi^2}$$

### 7.2 分离变量法标准流程

1. 设 $u(x,t) = X(x)T(t)$（或 $u = XYT$）
2. 代入 PDE $\to \frac{\text{只含}x}{\text{只含}x} = \frac{\text{只含}t}{\text{只含}t} = -\lambda$
3. 解空间本征值问题 $X'' + \lambda X = 0$ + 边界条件
4. 解时间方程
5. 叠加：$u = \sum$（或 $\int$）$(A e^{-D\lambda t} + \cdots) X_\lambda(x)$
6. 由初始条件确定系数（利用正交性）

**分离常数符号选择**：

| $\lambda$ | 空间解 | 典型适用 |
|-----------|--------|----------|
| $\lambda > 0$ | $\sin,\cos$ | Dirichlet / Neumann 齐次边界 |
| $\lambda = 0$ | 线性 | Neumann 零特征值 |
| $\lambda < 0$ | 指数 | 很少满足齐次边条件 |

**极坐标 Laplace 方程**：$u(r,\theta) = R(r)\Theta(\theta)$
- $\Theta'' + m^2\Theta = 0$（周期 $2\pi$）
- $r^2R'' + rR' - m^2R = 0$（Euler 型）
- 解：$u = \sum_{m=0}^{\infty} r^m(A_m\cos m\theta + B_m\sin m\theta)$

**球坐标 Helmholtz 方程**：$u = R(r)\Theta(\theta)\Phi(\phi)T(t)$
- $\Phi'' + m^2\Phi = 0 \to e^{im\phi}$
- $\Theta$：连带 Legendre 方程
- $R$：球 Bessel 方程
- $T' + k^2T = 0$

### 7.3 Sturm–Liouville 理论

$$L[y] = \frac{1}{w(x)}\left[\frac{d}{dx}\!\left(p(x)\frac{dy}{dx}\right) + q(x)y\right] = \lambda y$$

**性质**：$\lambda_n \in \mathbb{R}$ 离散；$\int y_n y_m w\,dx = 0\;(n \neq m)$；$\{y_n\}$ 完备

**化为 SL 形式**：对 $y'' + a(x)y' + \cdots$，乘 $f(x) = e^{\int a(x)dx}$

**自伴条件**：$\langle L\phi,\psi\rangle_w = \langle\phi,L\psi\rangle_w$，边界项为零 $\Leftarrow$ Dirichlet / Neumann / Robin

---

## 8. 傅里叶分析与格林函数

### 8.1 Fourier 级数（周期 $L$）

$$f(x) = \frac{a_0}{2} + \sum_{k=1}^{\infty}\left[a_k\cos\!\left(\frac{2k\pi x}{L}\right) + b_k\sin\!\left(\frac{2k\pi x}{L}\right)\right]$$

$$a_k = \frac{2}{L}\int_0^L f(x)\cos\!\left(\frac{2k\pi x}{L}\right)dx,\quad b_k = \frac{2}{L}\int_0^L f(x)\sin\!\left(\frac{2k\pi x}{L}\right)dx$$

**Parseval**：$\displaystyle\frac{2}{L}\int_0^L f^2 dx = \frac{a_0^2}{4} + \sum_{k=1}^{\infty}(a_k^2 + b_k^2)$

### 8.2 Fourier 变换

$$\hat{f}(k) = \int_{-\infty}^{\infty} f(x)e^{-ikx}dx,\quad f(x) = \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(k)e^{ikx}dk$$

**高斯**：$\mathcal{F}[e^{-x^2/(2\sigma^2)}] = \sqrt{2\pi\sigma^2}\,e^{-\sigma^2 k^2/2}$

**卷积定理**：$\mathcal{F}[f * g] = \mathcal{F}[f] \cdot \mathcal{F}[g]$

### 8.3 Green 函数

**基本思想**：$L[G(x,x_0)] = \delta(x - x_0) \;\Rightarrow\; y(x) = \int G(x,\xi)f(\xi)d\xi$

**二维 Laplace**：$G(\mathbf{r},\mathbf{r}') = \frac{1}{2\pi}\ln|\mathbf{r} - \mathbf{r}'|$（$\nabla^2 G = \delta$）

**镜像法**（半空间 $x > -L$）：

| 边界条件 | 延拓 | Green 函数修正 |
|----------|------|---------------|
| Dirichlet $u(-L,t)=0$ | 奇 | $G|_{\text{free}} - G|_{\text{image}}$ |
| Neumann $u_x(-L,t)=0$ | 偶 | $G|_{\text{free}} + G|_{\text{image}}$ |

---

## 9. 变分法与 Legendre 变换

### 9.1 Euler–Lagrange 方程

$$I[y] = \int_{x_A}^{x_B} F(x,y,y',y'')dx$$

$$\frac{\partial F}{\partial y} - \frac{d}{dx}\!\left(\frac{\partial F}{\partial y'}\right) + \frac{d^2}{dx^2}\!\left(\frac{\partial F}{\partial y''}\right) = 0$$

自然边界条件：$\frac{\partial F}{\partial y''}\big|_{x_A} = \frac{\partial F}{\partial y''}\big|_{x_B} = 0$

### 9.2 Legendre 变换

$$\phi^*(p) = \sup_x\{px - \phi(x)\}$$

**性质**：$\phi^*$ 凸，$\phi^{**} = \phi$（对凸函数）；$p = \phi'(x)$ 时取极值

**例**：$\phi(x) = \frac12 ax^2 + bx + c \;\Rightarrow\; \phi^*(p) = \frac{(p-b)^2}{2a} - c$

**热力学**：$\psi(\beta,\alpha) = \sup_{E,V}\{\beta E + \alpha V - S\}$

- $\beta = 1/(k_BT),\; \alpha = p/(k_BT)$
- $E = \partial\psi/\partial\beta,\; V = \partial\psi/\partial\alpha$
- 导出 $pV = Nk_BT,\; E = \frac32 Nk_BT$

### 9.3 Lagrange 乘子法

$\min f(x,y)$ s.t. $g(x,y) = c$

$\mathcal{L} = f - \lambda(g - c),\;\partial\mathcal{L}/\partial x = \partial\mathcal{L}/\partial y = \partial\mathcal{L}/\partial\lambda = 0$

---

## 10. 扰动理论与反应扩散

### 10.1 特征值扰动（$A = A_0 + \epsilon A_1$）

一阶修正：$\lambda_1^{(i)} = (\mathbf{x}_0^{(i)})^T A_1 \mathbf{x}_0^{(i)}$

$$\mathbf{x}_1^{(i)} = \sum_{j \neq i}\frac{(\mathbf{x}_0^{(j)})^T A_1 \mathbf{x}_0^{(i)}}{\lambda_0^{(i)} - \lambda_0^{(j)}}\mathbf{x}_0^{(j)}$$

### 10.2 Turing 不稳定性

反应扩散：$\partial_t\binom{u}{v} = \binom{D_1\partial_x^2 u + au + bv}{D_2\partial_x^2 v + cu + dv}$

Fourier 模态：$\frac{d}{dt}\binom{\tilde{u}_k}{\tilde{v}_k} = \begin{pmatrix} a - D_1\lambda_k^2 & b \\ c & d - D_2\lambda_k^2 \end{pmatrix}\binom{\tilde{u}_k}{\tilde{v}_k}$

稳定性：无扩散时 $\det A > 0,\operatorname{tr}A < 0$；有扩散时 $\det M_k < 0$ for some $k$（要求 $D_1 \neq D_2$）

### 10.3 对流-扩散方程

$$\frac{\partial P}{\partial t} = D\frac{\partial^2 P}{\partial x^2} - V\frac{\partial P}{\partial x}$$

变换 $P(x,t) = u(x-Vt,t)$ $\to$ 纯扩散 $u_t = Du_{xx}$

解：$P(x,t) = \frac{1}{\sqrt{4\pi Dt}}\exp\!\left(-\frac{(x-Vt-x_0)^2}{4Dt}\right)$

---

## 11. 离散动力系统

### 11.1 Logistic 映射

$x_{n+1} = r x_n(1 - x_n)$

- 不动点：$x^* = 0,\;1-1/r$（$r > 1$）
- 周期 2：$x^{**} = \frac{r+1\pm\sqrt{(r+1)(r-3)}}{2r}$（$r > 3$）

### 11.2 不变密度（$r=4$）

$\rho(x) = \frac{1}{\pi\sqrt{x(1-x)}}$

变换 $x = \sin^2(\pi\theta)$ 揭示与 $\theta_{n+1} = 2\theta_n \bmod 1$ 的等价性

---

## 附录 A1：矢量分析公式

### 直角坐标（3D）

$$\nabla f = (\partial_x f,\;\partial_y f,\;\partial_z f)$$

$$\nabla \cdot \mathbf{F} = \partial_x F_x + \partial_y F_y + \partial_z F_z$$

$$\nabla \times \mathbf{F} = (\partial_y F_z - \partial_z F_y,\;\partial_z F_x - \partial_x F_z,\;\partial_x F_y - \partial_y F_x)$$

$$\nabla^2 f = \partial_x^2 f + \partial_y^2 f + \partial_z^2 f$$

### 极坐标（2D）

$\nabla f = \partial_r f\,\hat{r} + \frac{1}{r}\partial_\theta f\,\hat{\theta}$

$\nabla \cdot \mathbf{F} = \frac{1}{r}\partial_r(rF_r) + \frac{1}{r}\partial_\theta F_\theta$

$\nabla^2 f = \frac{1}{r}\partial_r(r\partial_r f) + \frac{1}{r^2}\partial_\theta^2 f$

### 柱坐标（3D）

$\nabla^2 f = \frac{1}{r}\partial_r(r\partial_r f) + \frac{1}{r^2}\partial_\theta^2 f + \partial_z^2 f$

### 球坐标（3D）

$\nabla f = \partial_r f\,\hat{r} + \frac{1}{r}\partial_\theta f\,\hat{\theta} + \frac{1}{r\sin\theta}\partial_\phi f\,\hat{\phi}$

$\nabla \cdot \mathbf{F} = \frac{1}{r^2}\partial_r(r^2 F_r) + \frac{1}{r\sin\theta}\partial_\theta(\sin\theta F_\theta) + \frac{1}{r\sin\theta}\partial_\phi F_\phi$

$\nabla^2 f = \frac{1}{r^2}\partial_r(r^2\partial_r f) + \frac{1}{r^2\sin\theta}\partial_\theta(\sin\theta\,\partial_\theta f) + \frac{1}{r^2\sin^2\theta}\partial_\phi^2 f$

### 重要恒等式

$$\nabla \times (\nabla f) = \mathbf{0},\quad \nabla \cdot (\nabla \times \mathbf{F}) = 0$$

$$\nabla \times (\nabla \times \mathbf{F}) = \nabla(\nabla \cdot \mathbf{F}) - \nabla^2\mathbf{F}$$

$$\nabla \cdot (f\mathbf{F}) = f\nabla \cdot \mathbf{F} + \nabla f \cdot \mathbf{F}$$

$$\nabla \times (f\mathbf{F}) = f\nabla \times \mathbf{F} + \nabla f \times \mathbf{F}$$

### 积分定理

**Gauss**：$\int_V \nabla \cdot \mathbf{F}\,dV = \oint_{\partial V} \mathbf{F} \cdot \hat{n}\,dS$

**Stokes**：$\int_S (\nabla \times \mathbf{F}) \cdot \hat{n}\,dS = \oint_{\partial S} \mathbf{F} \cdot d\mathbf{r}$

---

## 附录 A2：常用积分公式

$$\int_{-\infty}^{\infty} e^{-ax^2}dx = \sqrt{\frac{\pi}{a}},\quad \int_{-\infty}^{\infty} x^{2n}e^{-ax^2}dx = \frac{(2n-1)!!}{2^n a^n}\sqrt{\frac{\pi}{a}}$$

$$\int_{-\infty}^{\infty} e^{-ax^2 + bx}dx = \sqrt{\frac{\pi}{a}}\,e^{b^2/(4a)},\quad \int_{-\infty}^{\infty} e^{-ikx}dx = 2\pi\delta(k)$$

$$\int_0^{\infty} e^{-ax}\sin(bx)dx = \frac{b}{a^2+b^2},\quad \int_0^{\infty} e^{-ax}\cos(bx)dx = \frac{a}{a^2+b^2}$$

$$\int_{-\infty}^{\infty} e^{-ak^2 + ibk}dk = \sqrt{\frac{\pi}{a}}\,e^{-b^2/(4a)}$$

---

## 附录 A3：中英术语对照

| English | 中文 |
|---------|------|
| ODE | 常微分方程 |
| PDE | 偏微分方程 |
| IVP / BVP | 初值问题 / 边值问题 |
| Integrating factor | 积分因子 |
| Characteristic equation | 特征方程 |
| Matrix exponential | 矩阵指数 |
| Wronskian | 朗斯基行列式 |
| Phase portrait | 相图 |
| Bifurcation | 分岔 |
| Critical slowing down | 临界慢化 |
| Analytic function | 解析函数 |
| Cauchy–Riemann | 柯西-黎曼条件 |
| Branch point | 支点 |
| Pole / Essential singularity | 极点 / 本性奇点 |
| Residue theorem | 留数定理 |
| Conformal mapping | 共形映射 |
| Separation of variables | 分离变量法 |
| Method of characteristics | 特征线法 |
| Eigenvalue / Eigenfunction | 特征值 / 特征函数 |
| Sturm–Liouville | 斯特姆-刘维尔 |
| Fourier series / transform | 傅里叶级数 / 变换 |
| Green's function | 格林函数 |
| Method of images | 镜像法 |
| Euler–Lagrange | 欧拉-拉格朗日 |
| Legendre transform | Legendre 变换 |
| Turing instability | Turing 不稳定性 |

---

## 核心逻辑链

> 一阶齐次 ODE $\to$ 一阶非齐次（积分因子）$\to$ 高阶 ODE（特征方程）$\to$ ODE 系统（矩阵指数）$\to$ 非线性（线性化+稳定性）$\to$ 连续极限（扩散/波方程）$\to$ 一阶 PDE（特征线）$\to$ 分离变量（本征值问题）$\to$ 特殊函数（Legendre/Bessel）$\to$ Fourier 变换 $\to$ Green 函数 $\to$ 变分对偶

---

> *PHYS 2003 Mathematical Methods of Physics — Condensed Formula Reference*
