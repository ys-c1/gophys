import numpy as np
import model

# 无阻尼极限 d=1: 应退化为 h=e^2 H
for e, H in [(0.7, 10), (0.7, 20), (0.7, 40), (0.9, 10)]:
    h = model.apex_height(H, e, 1.0)
    print("d=1", e, H, "h=%.6f  e2H=%.6f  err=%.2e" % (h, e * e * H, abs(h - e * e * H)))

# 真值 e=0.70 d=0.85
print()
for H in (10, 20, 40):
    h = float(model.apex_height(H, 0.70, 0.85))
    print("H=%2d  h=%.4f  rounded=%.1f  ratio h/H=%.4f" % (H, h, round(h), h / H))

# 偏导数值检查
e, d, H = 0.7, 0.85, 20.0
de = 1e-6
he = (model.apex_height(H, e + de, d) - model.apex_height(H, e - de, d)) / (2 * de)
dd = 1e-7
hd = (model.apex_height(H, e, d + dd) - model.apex_height(H, e, d - dd)) / (2 * dd)
print()
print("dh/de=%.5f  dh/dd=%.5f  同号: %s" % (he, hd, he * hd > 0))
