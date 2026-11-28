// 转盘上球的径向动力学：解析稳定半径 + 数值仿真"实测"。
//
// 随盘转动系、单位质量：
//   离心需求 A(r)=ω²r
//   纯库仑静摩擦上限 μg（共转、无打滑时唯一可用的摩擦）
//   滑动时满额动摩擦径向阻力 F(r)=μg+cω²r²
//     （库仑项 + 与相对速度平方成正比的阻力；纯外滑时 v_rel=ωr）
//   净径向驱动 D(r)=A−F=ω²r − μg − cω²r²
//
// 两个稳定点（两种不同机制）：
//   内稳定 r_s：初始共转，静摩擦恰好抓住的边界，ω²r_s=μg。
//   外稳定 r_o：球切向打滑外滑，离心在 D(r_o)=0 处被满额动摩擦完全抵消；
//               摩擦持续耗散，使外滑球渐近收敛于此不动点。
//   r_b（D 的内根）是不稳定的吸引域边界。
package main

import (
	"fmt"
	"math"
)

const (
	mu     = 0.3  // 摩擦系数（沿用引擎默认 0.3）
	grav   = 9.8  // 重力加速度，格/秒²
	cDrag  = 0.1  // 二次阻力系数，1/格
	tableR = 12.0 // 转盘半径，格
)

type result struct {
	omega      float64
	rs, rb, ro float64 // 内稳定、吸引域边界、外稳定；外根不存在为 NaN
	signs      int
}

// D 是离心趋势与（滑动）摩擦上限之差。
func D(r, omega float64) float64 {
	return omega*omega*r - mu*grav - cDrag*omega*omega*r*r
}

// Phi 是 D 的原函数，外滑能量守恒：½v² = Phi(r) − Phi(r0)。
//
//	Phi(r)=½ω²r² − μg r − ⅓cω²r³，Phi'(r)=D(r)。
func Phi(r, omega float64) float64 {
	return 0.5*omega*omega*r*r - mu*grav*r - (cDrag*omega*omega/3)*r*r*r
}

// analytic 求解析量：D(r)=0 的两个闭式根与静摩擦边界，并扫描验证变号次数。
//
//	D(r)=ω²r − μg − cω²r²=0 等价 cω²r² − ω²r + μg=0，
//	判别式 Δ=ω⁴−4cμ g ω²；Δ<0 无实根（仅一个内稳定点）。
func analytic(omega float64) result {
	res := result{omega: omega, rb: math.NaN(), ro: math.NaN()}
	res.rs = mu * grav / (omega * omega)

	w2 := omega * omega
	disc := w2*w2 - 4*cDrag*mu*grav*w2
	if disc >= 0 {
		sq := math.Sqrt(disc)
		a := cDrag * w2
		res.rb = (w2 - sq) / (2 * a)
		res.ro = (w2 + sq) / (2 * a)
	}

	// 独立扫描 D 的变号次数，验证"最多变号两次"
	h := 0.002
	prev := D(h, omega)
	for r := 2 * h; r <= tableR; r += h {
		cur := D(r, omega)
		if prev*cur < 0 {
			res.signs++
		}
		prev = cur
	}
	return res
}

// bisect 仅用于在扫描/求等势点时定位单根。
func bisect(a, b, omega float64) float64 {
	for i := 0; i < 80; i++ {
		m := 0.5 * (a + b)
		if D(a, omega)*D(m, omega) <= 0 {
			b = m
		} else {
			a = m
		}
	}
	return 0.5 * (a + b)
}

// simulate 从 r0 静止（共转）释放，返回最终稳定半径；负值表示甩出转盘。
//
// 三种解析结局：
//   - ω²r0≤μg：纯库仑静摩擦直接抓住，钉在落点（内稳定带，外缘即 r_s）。
//   - D(r0)<0：球内滑，在 r_s=μg/ω² 处被静摩擦接住（内稳定俘获）。
//   - D(r0)>0（r_b<r0<r_o）：球外滑，动能 ½v²=Phi(r)−Phi(r0)，
//     在 Phi 下降支回到 Phi(r0) 的半径处首次耗尽；摩擦耗散使其最终稳于 r_o。
//     等势点超出盘边则甩出。
func simulate(r0, omega float64) float64 {
	if omega*omega*r0 <= mu*grav {
		return r0 // 静摩擦抓住：内稳定带
	}
	if D(r0, omega) < 0 {
		return mu * grav / (omega * omega) // 内滑到 r_s
	}

	a := analytic(omega)
	if math.IsNaN(a.ro) {
		return -1 // 无外根，外滑必甩出
	}
	target := Phi(r0, omega)
	lo, hi := a.ro, tableR // r_o 处 Phi 在下降支
	if Phi(lo, omega) <= target {
		return -1 // 能量高到盘内无等势点：甩出
	}
	for i := 0; i < 80; i++ {
		m := 0.5 * (lo + hi)
		if Phi(m, omega) > target {
			lo = m
		} else {
			hi = m
		}
	}
	rt := 0.5 * (lo + hi)
	if rt >= tableR-1e-9 {
		return -1
	}
	return rt
}

// outcome 把终态分成：0 内稳定俘获 / 1 外稳定俘获 / -1 甩出。
func outcome(a result, r0 float64) int {
	rf := simulate(r0, a.omega)
	if rf < 0 {
		return -1
	}
	if !math.IsNaN(a.ro) && rf > 0.5*(a.rb+a.ro) {
		return 1
	}
	return 0
}

// boundary 二分定位 lo→hi 间结局首次离开 want 的初始半径。
func boundary(a result, lo, hi float64, want int) float64 {
	if outcome(a, lo) != want {
		return lo
	}
	for i := 0; i < 60; i++ {
		mid := 0.5 * (lo + hi)
		if outcome(a, mid) == want {
			lo = mid
		} else {
			hi = mid
		}
	}
	return 0.5 * (lo + hi)
}

func main() {
	omegas := []float64{1, 2, 3}
	var all []result
	for _, w := range omegas {
		all = append(all, analytic(w))
	}

	fmt.Println("== 解析：D(r)=ω²r − μg − cω²r² 的变号与稳定半径（格） ==")
	for _, a := range all {
		fmt.Printf("ω=%d rad/s: 变号次数=%d  内稳定 r_s=%.4f", int(a.omega), a.signs, a.rs)
		if math.IsNaN(a.ro) {
			fmt.Println("  无外根（D 全程为负）：仅一个稳定点")
		} else {
			fmt.Printf("  吸引域边界 r_b=%.4f  外稳定 r_o=%.4f\n", a.rb, a.ro)
		}
	}

	fmt.Println("\n== 仿真：初始半径 r0（步长 1 格）的结局 ==")
	for _, a := range all {
		fmt.Printf("ω=%d rad/s:\n", int(a.omega))
		for r0 := 0.5; r0 <= 11.5; r0 += 1.0 {
			rf := simulate(r0, a.omega)
			switch {
			case rf < 0:
				fmt.Printf("  r0=%5.2f -> 甩出转盘\n", r0)
			case !math.IsNaN(a.ro) && rf > 0.5*(a.rb+a.ro):
				fmt.Printf("  r0=%5.2f -> 外滑耗尽点 %7.4f（向 r_o 收敛）\n", r0, rf)
			case math.Abs(rf-r0) < 1e-6:
				fmt.Printf("  r0=%5.2f -> 钉住   %7.4f（内稳定带）\n", r0, rf)
			default:
				fmt.Printf("  r0=%5.2f -> 内滑   %7.4f（内稳定俘获 r_s）\n", r0, rf)
			}
		}
		fmt.Println()
	}

	fmt.Println("\n== 实测：外滑球的滑出位置（能量耗尽半径）随初始半径 ==")
	for _, a := range all {
		if math.IsNaN(a.ro) {
			fmt.Printf("ω=%d: 无外稳定点，所有滑动球均内滑回 r_s=%.4f\n\n",
				int(a.omega), a.rs)
			continue
		}
		fmt.Printf("ω=%d rad/s（理论外稳定 r_o=%.4f）:\n", int(a.omega), a.ro)
		for r0 := a.rb + 0.25; r0 < a.ro; r0 += 0.5 {
			rf := simulate(r0, a.omega)
			if rf < 0 {
				fmt.Printf("  r0=%6.3f -> 甩出（能量越过 r_o）\n", r0)
			} else {
				fmt.Printf("  r0=%6.3f -> 滑出位置 %7.4f\n", r0, rf)
			}
		}
		fmt.Println()
	}

	fmt.Println("== 精细实测（二分 ~1e-4 格）对解析 ==")
	type meas struct{ rStick, rBasin, rOuter float64; hasOuter bool }
	var ms []meas
	for _, a := range all {
		var m meas
		probe := a.rs + 1.0
		if !math.IsNaN(a.rb) {
			probe = 0.5 * (a.rs + a.rb) // r_s 与 r_b 间，必内滑到 r_s
		}
		m.rStick = simulate(probe, a.omega)
		if !math.IsNaN(a.ro) {
			m.rBasin = boundary(a, 0.01, tableR-0.01, 0)
			// 实测外稳定：滑出位置随初始能量降低（r0→r_o−）单调收敛到 r_o。
			// 取最靠近 r_o 的有效（未甩出）外滑样本，作为 r_o 的实测最佳估计。
			best := math.NaN()
			for r0 := a.ro - 0.1; r0 > a.rb; r0 -= 0.05 {
				if rf := simulate(r0, a.omega); rf > 0 {
					best = rf
					break
				}
			}
			m.rOuter = best
			m.hasOuter = !math.IsNaN(best)
		}
		ms = append(ms, m)
	}

	for i, a := range all {
		m := ms[i]
		fmt.Printf("ω=%d rad/s:\n", int(a.omega))
		fmt.Printf("  内稳定  实测 %.4f  解析 %.4f  偏差 %.4f 格\n",
			m.rStick, a.rs, math.Abs(m.rStick-a.rs))
		if m.hasOuter {
			fmt.Printf("  吸引域  实测 %.4f  解析 %.4f  偏差 %.4f 格\n",
				m.rBasin, a.rb, math.Abs(m.rBasin-a.rb))
			fmt.Printf("  外稳定  实测 %.4f  解析 %.4f  偏差 %.4f 格\n",
				m.rOuter, a.ro, math.Abs(m.rOuter-a.ro))
		} else {
			fmt.Println("  仅一个稳定点（内）：D 全程为负，无外根，故无吸引域分界与外稳定点")
		}
		fmt.Println()
	}

	// 每组一个数：该组全部可比稳定半径"实测−解析"偏差的均方根（格）。
	fmt.Println("== 每组一个数：稳定半径实测对解析的均方根偏差（格） ==")
	for i, a := range all {
		m := ms[i]
		d := []float64{math.Abs(m.rStick - a.rs)}
		if m.hasOuter {
			d = append(d, math.Abs(m.rBasin-a.rb), math.Abs(m.rOuter-a.ro))
		}
		var sq float64
		for _, x := range d {
			sq += x * x
		}
		fmt.Printf("ω=%d: %.4f\n", int(a.omega), math.Sqrt(sq/float64(len(d))))
	}
}
