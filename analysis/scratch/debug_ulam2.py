"""用牛顿求解器内部的解析导数，直接组装 u_lambda，避免手算隐式求导。"""
import numpy as np

g = 1.0
H = 20.0
d = 0.95
lam = -np.log(d)

# F(T,lam) = gT/lam - g(1-e^{-lam T})/lam^2 - H
def F(T, L):
    return g * T / L - g * (1 - np.exp(-L * T)) / L**2 - H

def FT(T, L):
    return g * np.exp(-L * T) / L

def FL(T, L):
    e = np.exp(-L * T)
    return (-g * T / L**2
            + g * (2 * (1 - e) - L * T * e) / L**3)

# 牛顿求 T
T = np.sqrt(2 * H / g)
for _ in range(200):
    T -= F(T, lam) / FT(T, lam)
em = np.exp(-lam * T)
u = g * (1 - em) / lam

# T' = -FL/FT
Tp = -FL(T, lam) / FT(T, lam)
# 机械展开：u = g(1-e^{-lam T})/lam, T=T(lam), Tp 已由牛顿内部导数求得
# d/dlam (1-e^{-lam T}) = e^{-lam T} (T + lam Tp)
num = em * (T + lam * Tp)          # 分子的导数
u_lam = g * (num * lam - (1 - em) * 1.0) / lam**2
print("T=%.8f Tp=%.6f" % (T, Tp))
print("u_lam(机械展开)=%.6f" % u_lam)

# 数值真值
def u_of(L):
    t = np.sqrt(2 * H / g)
    for _ in range(200):
        t -= F(t, L) / FT(t, L)
    return g * (1 - np.exp(-L * t)) / L
eps = 1e-6
num = (u_of(lam + eps) - u_of(lam - eps)) / (2 * eps)
print("u_lam(数值)    =%.6f" % num)
print("相对误差 %.2e" % (abs(float(u_lam) - num) / abs(num)))
