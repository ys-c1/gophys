"""
第一步：单次弹跳高度对 (e,d) 的偏导同号证明 + 数值核验。

链式结构（一次下落 H）：
  T 解自下落位移约束  F(lambda,T)=gT/lambda - g(1-e^{-lambda T})/lambda^2 - H = 0
  碰速 u = g(1-e^{-lambda T})/lambda
  回弹 v0 = e u
  顶点 h = (v0 - g/lambda ln(1+lambda v0/g))/lambda,  lambda=-ln d
"""
import numpy as np

import model

H, E, D = 20.0, 0.80, 0.95


def partials(H, e, d, eps=1e-7):
    """中心差分数值偏导。"""
    he = (model.apex_height(H, e + eps, d) -
          model.apex_height(H, e - eps, d)) / (2 * eps)
    hd = (model.apex_height(H, e, d + eps) -
          model.apex_height(H, e, d - eps)) / (2 * eps)
    return he, hd


print("一、数值偏导（中心差分）")
print(" H     e     d       dh/de      dh/dd     同号")
for H in (10, 20, 40):
    for e, d in [(0.80, 0.95), (0.70, 0.90), (0.60, 0.99), (0.90, 0.80)]:
        he, hd = partials(H, e, d)
        print("%3d  %.2f  %.2f  %9.4f %10.4f   %s"
              % (H, e, d, he, hd, "是" if he * hd > 0 else "否"))

print("\n二、小阻尼解析极限 lambda->0 的闭式偏导")
print(" h ≈ e^2 H [1 - (2/3)(1+e) lambda T0],  T0=sqrt(2H/g)")
g = model.G
for H in (10.0, 20.0, 40.0):
    lam = -np.log(D)
    T0 = np.sqrt(2 * H / g)
    # 对 e 的偏导（保留主项与一阶 lambda 修正）
    dhde_an = 2 * E * H * (1 - (2 / 3) * lam * T0 * (1 + 1.5 * E))
    # 对 d 的偏导：dh/dd = dh/dlambda * (-1/d)
    dhdlam = E**2 * H * (-(2 / 3) * (1 + E) * T0)
    dhdd_an = dhdlam * (-1 / D)
    he, hd = partials(H, E, D)
    print(" H=%2d  解析 dh/de=%9.4f (数值 %.4f)   解析 dh/dd=%9.4f (数值 %.4f)"
          % (H, dhde_an, he, dhdd_an, hd))

print("\n三、单调性结构论证（符号与 H,e 无关）")
print(" dh/de = u^2/g /(1+lambda v0/g)  >0   [u>0, 分母>0]")
print(" dh/dd = (dh/dlambda)(-1/d),  d>0")
print("  其中 du/dlambda<0（阻力越大碰速越低）, 上升顶点随 lambda 单调降 => dh/dlambda<0")
print("  故 dh/dd>0；两偏导在 e,d∈(0,1] 内恒为正，单看一次高度无法区分两参数。")
