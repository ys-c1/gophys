"""
正向弹跳模型与可辨识性分析。

参数约定（两个参数都定义成"保留率"，方向一致）：
  e : 恢复系数 restitution，碰撞瞬间法向速度乘以 e          （引擎 solver.go:53）
  d : 阻尼保留率 damping，飞行中 v -> v * d**t，即
      dv/dt = -g - lambda v, lambda = -ln d
      d=1 无阻尼；d 越小，空气衰减越重。
高度以"格"计，g 取 1 格/步^2（量纲自洽，结果只依赖无量纲组合）。

一次下落 H，碰地后回弹最高点（相对地面）：
  下落段 dv/dt = g - lambda v（向下为正）
  碰前速度大小  u = g/lambda * (1 - exp(-lambda T)),  T 由 H 隐式给出
  回弹初速      v0 = e u
  回弹顶点      h  = (v0 - g/lambda ln(1 + lambda v0/g)) / lambda
无阻尼极限 lambda->0 退化为 h = e^2 H。
"""
import numpy as np

G = 1.0  # 格 / 步^2


def _lam(d):
    # 数值稳定：d 接近 1 时 lambda 很小，走小量展开
    d = np.asarray(d, dtype=float)
    lam = -np.log(np.clip(d, 1e-12, 1.0))
    return lam


def _fall_T_vec(H, lam, g=G):
    """向量化求下落时间 T，解 F(T)=gT/lam - g(1-e^{-lam T})/lam^2 - H = 0。

    牛顿法，F_T = g(1-e^{-lam T})/lam（已由数值对拍确认）；
    初值取无阻尼 T0=sqrt(2H/g)，阻尼下 T>=T0，单调收敛。
    """
    H = np.asarray(H, dtype=float)
    lam = np.asarray(lam, dtype=float)
    small = lam < 1e-9
    lam_s = np.where(small, 1e-9, lam)
    T = np.sqrt(2.0 * np.maximum(H, 1e-12) / g)
    for _ in range(60):
        em = np.exp(-lam_s * T)
        F = g * T / lam_s - g * (1.0 - em) / lam_s**2 - H
        FT = g * (1.0 - em) / lam_s
        step = F / FT
        T = T - step
        if np.nanmax(np.abs(step)) < 1e-13:
            break
    T_lin = np.sqrt(2.0 * H / g)
    return np.where(small, T_lin, T)


def impact_speed(H, d, g=G):
    """从高 H 静止释放，碰地瞬间的速度大小 u。

    下落段（向下为正）：du/dt = g - lambda u, u(0)=0
      位移 y(T) = g T/lambda - g (1-e^{-lambda T})/lambda^2 = H
      碰速   u  = g (1-e^{-lambda T})/lambda
    """
    lam = _lam(d)
    H = np.asarray(H, dtype=float)
    lam_s = np.where(lam < 1e-9, 1e-9, lam)
    T = _fall_T_vec(H, lam_s, g)
    u = g * (1.0 - np.exp(-lam_s * T)) / lam_s
    u_lin = np.sqrt(2.0 * g * H)
    u = np.where(lam < 1e-9, u_lin, u)
    return u


def apex_height(H, e, d, g=G):
    """从 H 落下，碰地回弹后的最高高度 h（格）。支持广播。"""
    H = np.asarray(H, dtype=float)
    e = np.asarray(e, dtype=float)
    d = np.asarray(d, dtype=float)
    lam = _lam(d)
    u = impact_speed(H, d, g)
    v0 = e * u
    safe = lam > 1e-9
    # 通式 h = (v0 - g/lambda ln(1 + lambda v0/g)) / lambda
    lam_s = np.where(safe, lam, 1e-12)
    h = (v0 - g / lam_s * np.log1p(lam_s * v0 / g)) / lam_s
    # 小 lambda 展开: h = v0^2/(2g) - lambda v0^3/(3 g^2) + lambda^2 v0^4/(4 g^3)...
    h_lin = v0**2 / (2.0 * g) - lam * v0**3 / (3.0 * g**2)
    h = np.where(safe, h, h_lin)
    return h


def apex_analytic_smalllam(H, e, d, g=G):
    """小阻尼解析近似，用于偏导同号证明的闭式表达。"""
    lam = _lam(d)
    base = e**2 * H
    # 下落 u≈sqrt(2gH)(1-lam T0/3 + O(lam^2)), T0=sqrt(2H/g)
    T0 = np.sqrt(2.0 * H / g)
    u = np.sqrt(2.0 * g * H) * (1.0 - lam * T0 / 3.0)
    v0 = e * u
    # 上升顶点 h = v0^2/(2g) - lam v0^3/(3g^2) + O(lam^2)
    h = v0**2 / (2.0 * g) - lam * v0**3 / (3.0 * g**2)
    return h, base


def _fall_T(H, lam, g=G):
    """下落时间 T，转发向量化实现。"""
    return _fall_T_vec(H, lam, g)


def apex_partials(H, e, d, g=G):
    """精确解析偏导 (dh/de, dh/dd)，标量输入。

    上升顶点写成 h = v0/lambda - g/lambda^2 ln L,
      v0 = e u,  L = 1 + lambda v0/g,  dL/dv0 = lambda/g
      记 A = v0/lambda, B = g/lambda^2 ln L, h = A - B
    dh/dv0 = 1/lambda - 1/(lambda L) = (1/lambda)(1 - 1/L)
    dh/de  = u * dh/dv0 = u^2/(g L)
    下落约束 F(T,lambda)=0，T'(lambda) = -F_lambda/F_T:
      F_T = g(1-e^{-lambda T})/lambda
      F_l = -gT/lambda^2 - g[T e^{-lambda T}/lambda^2
                             - 2(1-e^{-lambda T})/lambda^3]
      u_lambda = g/lambda [e^{-lambda T}(T+lambda T') - (1-e^{-lambda T})/lambda]
    dh/dlambda = (dA-dB)|v0固定 + dh/dv0 * e * u_lambda
    dh/dd = dh/dlambda * (-1/d)                     (>0)
    """
    lam = float(_lam(np.array(d)))
    if lam < 1e-9:  # 无阻尼：h=e^2H, dh/dd=0
        return 2.0 * e * H, 0.0
    T = float(_fall_T(np.array(H), np.array(lam), g))
    em = np.exp(-lam * T)
    u = g * (1.0 - em) / lam
    # T'(lambda) = -F_lambda/F_T，其中
    #   F   = gT/lambda - g(1-e^{-lambda T})/lambda^2 - H
    #   F_T = g(1-e^{-lambda T})/lambda
    #   F_l = -gT/lambda^2 - g[T e^{-lambda T}/lambda^2
    #                          - 2(1-e^{-lambda T})/lambda^3]
    q = 1.0 - em
    F_T = g * q / lam
    F_l = (-g * T / lam**2
           - g * (T * em / lam**2 - 2.0 * q / lam**3))
    Tp = -F_l / F_T
    # u = g q / lambda 的全导数（T 随 lambda 变）
    u_lam = g * ((em * (T + lam * Tp)) * lam - q) / lam**2   # 恒负
    v0 = e * u
    L = 1.0 + lam * v0 / g
    dh_dv0 = (1.0 / lam) * (1.0 - 1.0 / L)
    dhde = u * dh_dv0
    dA = -v0 / lam**2
    dB = -2.0 * g / lam**3 * np.log(L) + g / lam**2 * (v0 / g) / L
    dhdlam_fixed = dA - dB
    dhdlam = dhdlam_fixed + dh_dv0 * e * u_lam
    dhdd = dhdlam * (-1.0 / d)
    return dhde, dhdd
