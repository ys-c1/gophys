import numpy as np

g = 1.0
H = 20.0
lam = -np.log(0.95)

def solve_T(L):
    T = np.sqrt(2 * H / g)
    for _ in range(300):
        f = g * T / L - g * (1 - np.exp(-L * T)) / L**2 - H
        fp = g * np.exp(-L * T) / L
        T -= f / fp
    return T

T = solve_T(lam)
em = np.exp(-lam * T)

def FT(T, L):
    # dF/dT = g/lam - g e^{-lam T}/lam  (两项相减)
    return g / L * (1 - np.exp(-L * T))

# F = g T lam^-1 - g(1-e^{-lam T}) lam^-2 - H，T 固定时对 lam 求导
# 项1: d[gT/lam]/dlam        = -gT/lam^2
# 项2: 令 q=1-e^{-lam T}, q'=T e^{-lam T}（T固定）
#      d[g q lam^-2]/dlam   = g [q' lam^-2 - 2q lam^-3]
# F_lam = 项1 - 项2
def FL(T, L):
    e = np.exp(-L * T)
    q = 1 - e
    qp = T * e
    term1 = -g * T / L**2
    term2 = g * (qp / L**2 - 2 * q / L**3)
    return term1 - term2

# 数值 F_lam（T 固定，只动 lam）做基准
def F_of(T_, L):
    return g * T_ / L - g * (1 - np.exp(-L * T_)) / L**2 - H
e2 = 1e-6
FL_num = (F_of(T, lam + e2) - F_of(T, lam - e2)) / (2 * e2)
print("FL 解析=%.6f  数值=%.6f" % (FL(T, lam), FL_num))

Tp_an = -FL(T, lam) / FT(T, lam)
eps = 1e-6
Tp_num = (solve_T(lam + eps) - solve_T(lam - eps)) / (2 * eps)
print("T=%.8f" % T)
print("Tp 解析=%.6f  数值=%.6f" % (Tp_an, Tp_num))

# 直接对 u 用超稳五阶差分 + 高精度牛顿，作为最终基准
def u_of(L):
    t = solve_T(L)
    return g * (1 - np.exp(-L * t)) / L

for e in (1e-4, 1e-5, 1e-6):
    f5 = (-u_of(lam + 2*e) + 8*u_of(lam + e) - 8*u_of(lam - e)
          + u_of(lam - 2*e)) / (12*e)
    print("u_lam 五阶差分 eps=%.0e : %.8f" % (e, f5))
