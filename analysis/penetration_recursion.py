# -*- coding: utf-8 -*-
"""
穿透位置修正的离散递推分析（对应 internal/solver/solver.go:79 的 Baumgarte 位置修正
corr = Normal * (Depth * beta / invSum)，两球沿法线被推开的总量 = beta * Depth）。

递推模型（沿接触法线的一维间距误差，单位：格；g_n 为第 n 步修正后的间距误差，
正=分离方向的过冲量，负=残留穿透）：
  一步内两件事——
  1) 修正：求解器把上一步的间距误差按修正系数 beta 沿法线整体重排，
     修正贡献为 beta * g_n；
  2) 重新穿透：两球相对运动每步把当前间距压回比例 r（每步穿透比例），
     贡献为 -r * g_n。
  合成一步的线性递推：
        g_{n+1} = (beta - r) * g_n,   q = beta - r
  通解：
        g_n = g_0 * q^n = g_0 * (beta - r)^n

收敛条件 |q| < 1，即 |beta - r| < 1，r >= 0、beta > 0 时：
        0 < beta < 1 + r,   上界 beta_max = 1 + r
  - beta > 1（且 r=0）：q=beta>1，误差每步乘 beta，等比放大，符号不变，
    两球沿同一方向越弹越远，与告警现象一致；
  - 存在重新穿透 r>0 时，发散门槛抬高到 beta > 1+r。
"""

import sys


def sequence(beta, r, g0=1.0, n=20):
    """前 n 步（n=0 为初值，共 n+1 点）的间距序列与相邻步之比。"""
    q = beta - r
    gs = [g0]
    for _ in range(n):
        gs.append(gs[-1] * q)
    ratios = [gs[i + 1] / gs[i] for i in range(n)]  # 数值核验：应恒等于 q
    return q, gs, ratios


def main():
    betas = [0.2, 0.5, 1.2]
    r_cases = [0.0, 0.1]  # 无重新穿透 / 每步 10% 重新穿透
    n = 20
    lines = []
    p = lambda s="": lines.append(s)

    for r in r_cases:
        p("=" * 80)
        p(f"每步穿透比例 r = {r}    收敛区间 0 < beta < 1+r = {1+r}")
        p("=" * 80)
        for beta in betas:
            q, gs, ratios = sequence(beta, r, n=n)
            verdict = "收敛" if abs(q) < 1 else ("发散：误差等比放大" if abs(q) > 1 else "临界")
            p("")
            p(f"修正系数 beta = {beta}    递推乘子 q = beta - r = {q}    => {verdict}")
            p(" 步号  间距 g_n（格）                 相邻步之比 g_n/g_(n-1)")
            p("-" * 80)
            p(f"  0    {gs[0]: .12e}")
            for i in range(1, n + 1):
                p(f" {i:2d}    {gs[i]: .12e}         {ratios[i-1]: .12e}")
            if abs(q) > 1:
                kind = "同向放大（越弹越远）" if q > 0 else "振荡放大（符号交替）"
                p(f">>> 放大比 |q| = {abs(q)}，{kind}")
        p("")

    p("=" * 80)
    p("收敛上界 beta_max = 1 + r 随每步穿透比例 r 变化")
    p("=" * 80)
    for r in [0.0, 0.05, 0.1, 0.2, 0.5]:
        q = 1.2 - r
        p(f"r = {r:4.2f}   beta_max = {1+r:4.2f}   beta=1.2 时 q = {q: .2f} "
          f"-> {'发散' if abs(q) > 1 else '收敛'}")

    out = "\n".join(lines)
    print(out)
    with open("/home/ys/feedback/uidreczz28eyMHJUqd5/analysis/sequences.txt", "w", encoding="utf-8") as f:
        f.write(out + "\n")


if __name__ == "__main__":
    sys.exit(main())
