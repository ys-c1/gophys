// 干净的次序对照实验：固定法向/切向基的点质量坡面接触。
// 严格复刻 solver.go 的冲量公式（invMass 标量、无转动），
// 只切换“法向先”还是“切向先”，以及摩擦额度 maxF 用哪个法向冲量。
package main

import (
	"fmt"
	"math"
)

const (
	g     = 9.8
	dt    = 1.0 / 60
	steps = 3600
)

type v2 struct{ x, y float64 }

func (a v2) add(b v2) v2      { return v2{a.x + b.x, a.y + b.y} }
func (a v2) scale(k float64) v2 { return v2{a.x * k, a.y * k} }
func (a v2) dot(b v2) float64  { return a.x*b.x + a.y*b.y }

func basis(thetaDeg float64) (n, t v2) {
	th := thetaDeg * math.Pi / 180
	n = v2{-math.Sin(th), math.Cos(th)} // 指向坡外
	t = v2{math.Cos(th), math.Sin(th)}  // 沿坡向下，g·t>0
	return
}

type order int

const (
	normalFirst order = iota
	tangentFirst
)

// budget 选择摩擦额度：
//   fresh = 本帧新算出的法向冲量（正确次序自然得到的）
//   stale = 上一帧的法向冲量（切向先时法向“还没定”，只能用旧的）
type budget int

const (
	fresh budget = iota
	stale
)

// 单次 contact 的一帧求解（iters=每帧迭代；warm=是否跨帧 warm-start）
func solve(ord order, bd budget, thetaDeg, mu float64, iters int, warm bool) (vtFinal float64) {
	n, t := basis(thetaDeg)
	im := 1.0
	vel := v2{0, 0}
	var warmN, warmT float64

	for k := 0; k < steps; k++ {
		vel = vel.add(v2{0, -g}.scale(dt))
		if warm {
			vel = vel.add(n.scale(warmN * im)).add(t.scale(warmT * im))
		}
		var accN, accT float64
		var budgetN float64

		for it := 0; it < iters; it++ {
			switch ord {
			case normalFirst:
				vn := vel.dot(n)
				if vn < 0 {
					jn := -vn / im
					vel = vel.add(n.scale(jn * im))
					accN += jn
					budgetN = accN // 法向已定，用累积
				}
				vt0 := vel.dot(t)
				jt := -vt0 / im
				lim := mu * budgetN
				if jt > lim {
					jt = lim
				}
				if jt < -lim {
					jt = -lim
				}
				vel = vel.add(t.scale(jt * im))
				accT += jt
			case tangentFirst:
				// 切向先：法向本帧还没结算。
				if bd == fresh {
					budgetN = accN // 帧内此前累积（首趟为0）
				} else {
					budgetN = warmN // 用上一帧的法向冲量
				}
				vt0 := vel.dot(t)
				jt := -vt0 / im
				lim := mu * budgetN
				if jt > lim {
					jt = lim
				}
				if jt < -lim {
					jt = -lim
				}
				vel = vel.add(t.scale(jt * im))
				accT += jt
				vn := vel.dot(n)
				if vn < 0 {
					jn := -vn / im
					vel = vel.add(n.scale(jn * im))
					accN += jn
				}
			}
		}
		warmN, warmT = accN, accT
	}
	return vel.dot(t)
}

func sliding(vt float64) bool { return math.Abs(vt) > 1e-3 }

// 二分临界 μ
func crit(ord order, bd budget, theta float64, iters int, warm bool) float64 {
	lo, hi := 0.0, 2.0
	if !sliding(solve(ord, bd, theta, hi, iters, warm)) {
		return math.NaN()
	}
	for i := 0; i < 70; i++ {
		mid := (lo + hi) / 2
		if sliding(solve(ord, bd, theta, mid, iters, warm)) {
			hi = mid
		} else {
			lo = mid
		}
	}
	return (lo + hi) / 2
}

func main() {
	angles := []float64{10, 17, 24}
	type cfg struct {
		name              string
		ord               order
		bd                budget
		iters             int
		warm              bool
	}
	cfgs := []cfg{
		{"normal-first (1 iter, no warm)", normalFirst, fresh, 1, false},
		{"tangent-first (1 iter, no warm, fresh-budget)", tangentFirst, fresh, 1, false},
		{"tangent-first (1 iter, warm, stale-budget)", tangentFirst, stale, 1, true},
		{"normal-first (8 iter, no warm)", normalFirst, fresh, 8, false},
		{"tangent-first (8 iter, warm, stale-budget)", tangentFirst, stale, 8, true},
	}

	fmt.Println("== 稳态沿坡速度 vt（>1e-3 判滑动）==")
	for _, c := range cfgs {
		fmt.Printf("\n%-42s\n", c.name)
		for _, mu := range []float64{0.3, 0.5} {
			fmt.Printf("  μ=%.1f |", mu)
			for _, a := range angles {
				vt := solve(c.ord, c.bd, a, mu, c.iters, c.warm)
				fmt.Printf(" θ=%-4.0f vt=%9.4f |", a, vt)
			}
			fmt.Println()
		}
		fmt.Printf("  临界μ |")
		for _, a := range angles {
			mu := crit(c.ord, c.bd, a, c.iters, c.warm)
			fmt.Printf(" θ=%-4.0f μ*=%7.4f tanθ=%6.4f |", a, mu, math.Tan(a*math.Pi/180))
		}
		fmt.Println()
	}
}
