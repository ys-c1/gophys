import numpy as np
import model

g = model.G
H = 20.0
d = 0.95
lam = -np.log(d)
T = float(model._fall_T(np.array(H), np.array(lam), g))
em = np.exp(-lam * T)
u = g * (1 - em) / lam
u_lam_an = u / lam - g * T / (1 - em)


def u_of_lambda(lam_):
    T_ = float(model._fall_T(np.array(H), np.array(lam_), g))
    return g * (1 - np.exp(-lam_ * T_)) / lam_


# 多档步长 + 高阶差分，看收敛值
print("步长          一阶前差      中心差分      五阶中心")
for eps in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
    f1 = (u_of_lambda(lam + eps) - u_of_lambda(lam)) / eps
    fc = (u_of_lambda(lam + eps) - u_of_lambda(lam - eps)) / (2 * eps)
    # 五点中心差分 O(h^4)
    f5 = (-u_of_lambda(lam + 2 * eps) + 8 * u_of_lambda(lam + eps)
          - 8 * u_of_lambda(lam - eps) + u_of_lambda(lam - 2 * eps)) / (12 * eps)
    print("%.0e  %12.5f %12.5f %12.5f" % (eps, f1, fc, f5))
print("解析值 %12.5f" % u_lam_an)

# 高精度 T 求解（加细二分），重算数值导数，排除求解器精度问题
def u_precise(lam_):
    # 用牛顿法求 T，解析导数，高精度
    T_ = np.sqrt(2 * H / g)
    for _ in range(200):
        f = g * T_ / lam_ - g * (1 - np.exp(-lam_ * T_)) / lam_**2 - H
        fp = g * np.exp(-lam_ * T_) / lam_
        T_ -= f / fp
    return g * (1 - np.exp(-lam_ * T_)) / lam_, T_

up, Tp = u_precise(lam)
print("\n高精度: T=%.10f (二分 %.10f) u=%.10f (二分 %.10f)" % (Tp, T, up, u))
for eps in (1e-4, 1e-5, 1e-6, 1e-7):
    fc = (u_precise(lam + eps)[0] - u_precise(lam - eps)[0]) / (2 * eps)
    f5 = (-u_precise(lam + 2 * eps)[0] + 8 * u_precise(lam + eps)[0]
          - 8 * u_precise(lam - eps)[0] + u_precise(lam - 2 * eps)[0]) / (12 * eps)
    print("eps=%.0e 中心 %12.6f 五阶 %12.6f" % (eps, fc, f5))
print("解析值 %12.6f" % u_lam_an)
