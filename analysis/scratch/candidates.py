import numpy as np
import model

print("温和阻尼候选（含取整量化误差）")
print("e      d      lam     h(10) m qerr  h(20) m qerr  h(40) m qerr   r12     r14")
for e, d in [(0.75, 0.97), (0.80, 0.97), (0.85, 0.95), (0.80, 0.95),
             (0.85, 0.97), (0.90, 0.95), (0.85, 0.99), (0.80, 0.98)]:
    hs = [float(model.apex_height(H, e, d)) for H in (10, 20, 40)]
    ms = [int(round(x)) for x in hs]
    qe = [0.5 / m for m in ms]
    r12, r14 = hs[1] / hs[0], hs[2] / hs[0]
    print("%.2f  %.2f  %.4f  %5.2f %2d %4.1f%% %5.2f %2d %4.1f%% %5.2f %2d %4.1f%% %.4f %.4f"
          % (e, d, -np.log(d),
             hs[0], ms[0], 100 * qe[0], hs[1], ms[1], 100 * qe[1],
             hs[2], ms[2], 100 * qe[2], r12, r14))
