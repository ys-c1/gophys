// 引擎级交叉核验：镜像 internal/solver/solver.go:79-85 的位置修正向量运算，
// 验证等质量两球一次修正的总间距改变量 = beta * Depth；
// 再在标量层面复算递推 g_{n+1} = (beta - r) g_n 的前 20 步。
package main

import "fmt"

type vec2 struct{ x, y float64 }

func (a vec2) add(b vec2) vec2      { return vec2{a.x + b.x, a.y + b.y} }
func (a vec2) sub(b vec2) vec2      { return vec2{a.x - b.x, a.y - b.y} }
func (a vec2) scale(k float64) vec2 { return vec2{a.x * k, a.y * k} }
func (a vec2) dot(b vec2) float64   { return a.x*b.x + a.y*b.y }
func (a vec2) len() float64 {
	d := a.dot(a)
	z := d
	for i := 0; i < 32; i++ {
		z = 0.5 * (z + d/z)
	}
	return z
}

// mirrorResolve 复刻 solver.go resolve() 末尾的位置修正段（等质量 m=1）。
func mirrorResolve(pa, pb vec2, beta float64, radius float64) (vec2, vec2, float64) {
	const invMassA, invMassB = 1.0, 1.0
	invSum := invMassA + invMassB
	d := pb.sub(pa)
	dist := d.len()
	n := d.scale(1 / dist)
	depth := 2*radius - dist // 与 collide.go: Depth = sum - dist 一致

	before := dist
	corr := n.scale(depth * beta / invSum) // solver.go:79
	pa = pa.sub(corr.scale(invMassA))
	pb = pb.add(corr.scale(invMassB))
	after := pb.sub(pa).len()
	return pa, pb, after - before // 返回总间距改变量
}

func main() {
	radius := 1.0
	fmt.Println("== 单次修正核验：总间距改变量 vs beta*Depth（Depth 初值 1 格）==")
	for _, beta := range []float64{0.2, 0.5, 1.2} {
		pa := vec2{0, 0}
		pb := vec2{2*radius - 1.0, 0} // 穿透 1 格
		_, _, delta := mirrorResolve(pa, pb, beta, radius)
		fmt.Printf("beta=%.1f  间距改变量=%+.6f 格  beta*Depth=%.6f 格  相等=%v\n",
			beta, delta, beta*1.0, abs(delta-beta) < 1e-12)
	}

	fmt.Println("\n== 标量递推 g_{n+1}=(beta-r)g_n 交叉核验（g0=1 格，前 20 步）==")
	for _, r := range []float64{0.0, 0.1} {
		fmt.Printf("-- r=%.1f，收敛上界 beta_max=1+r=%.1f --\n", r, 1+r)
		for _, beta := range []float64{0.2, 0.5, 1.2} {
			q := beta - r
			g := 1.0
			g20 := g
			for i := 1; i <= 20; i++ {
				g *= q
				if i == 20 {
					g20 = g
				}
			}
			tag := "收敛"
			if abs(q) > 1 {
				tag = fmt.Sprintf("发散，放大比=%.12g", q)
			}
			fmt.Printf("beta=%.1f q=%.2f g20=%.12g 格  %s\n", beta, q, g20, tag)
		}
	}
}

func abs(x float64) float64 {
	if x < 0 {
		return -x
	}
	return x
}
