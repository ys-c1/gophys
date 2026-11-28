import numpy as np
import model

g = model.G
H, e, d = 20.0, 0.80, 0.95
lam = -np.log(d)
T = float(model._fall_T(np.array(H), np.array(lam), g))
em = np.exp(-lam * T)
u = g * (1 - em) / lam
v0 = e * u
L = 1 + lam * v0 / g

# 数值各分量
eps = 1e-7
# 固定 v0 时 h 对 lambda 的偏导（人为固定 v0 不便直接数值，改数值全导后减掉 v0 通道）
def h_of_lambda(lam_, v0_):
    return (v0_ - g / lam_ * np.log(1 + lam_ * v0_ / g)) / lam_

dh_dv0_num = (h_of_lambda(lam, v0 + eps) - h_of_lambda(lam, v0 - eps)) / (2 * eps)
dh_dlam_fixed_num = (h_of_lambda(lam + eps, v0) -
                     h_of_lambda(lam - eps, v0)) / (2 * eps)
# u 对 lambda 的数值导数
def u_of_lambda(lam_):
    T_ = float(model._fall_T(np.array(H), np.array(lam_), g))
    return g * (1 - np.exp(-lam_ * T_)) / lam_
u_lam_num = (u_of_lambda(lam + eps) - u_of_lambda(lam - eps)) / (2 * eps)
dhdlam_full_num = (h_of_lambda(lam + eps, e * u_of_lambda(lam + eps)) -
                   h_of_lambda(lam - eps, e * u_of_lambda(lam - eps))) / (2 * eps)

# 解析各分量
dh_dv0_an = (1 / lam) * (1 - 1 / L)
u_lam_an = -u / lam + g * T / (1 - em)
dA = -v0 / lam**2
dB = -2 * g / lam**3 * np.log(L) + g / lam**2 * (v0 / g) / L
dhdlam_fixed_an = dA - dB
dhdlam_full_an = dhdlam_fixed_an + dh_dv0_an * e * u_lam_an

print("T=%.5f u=%.5f v0=%.5f L=%.5f" % (T, u, v0, L))
print("dh/dv0   解析 %.6f  数值 %.6f" % (dh_dv0_an, dh_dv0_num))
print("u_lambda 解析 %.6f  数值 %.6f" % (u_lam_an, u_lam_num))
print("dh/dlam|v0固定 解析 %.6f  数值 %.6f" % (dhdlam_fixed_an, dh_dlam_fixed_num))
print("  其中 dA=%.6f  dB=%.6f" % (dA, dB))
print("dh/dlam 全导 解析 %.6f  数值 %.6f" % (dhdlam_full_an, dhdlam_full_num))
print("dh/dd 全导 解析 %.6f  数值 %.6f" %
      (dhdlam_full_an * (-1 / d), dhdlam_full_num * (-1 / d)))
