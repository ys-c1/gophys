// 斜面摩擦评审的可复现实验。全部数字由仓库自身的求解器（api.Step）产生。
//
//	go run ./review
//
// 平面由 api.AddPlane 提供，是精确半平面：外法向 u=(-sinθ, cosθ)，下滑切向
// t=(-cosθ, -sinθ)。场景：半径 1 m、质量 1 kg 的圆，g=9.8 m/s²，dt=1/60 s。
package main

import (
	"fmt"
	"math"

	"gophys/api"
)

const (
	g   = 9.8
	dt  = 1.0 / 60
	rad = 1.0
)

func phiDeg(mu float64) float64 { return math.Atan(mu) * 180 / math.Pi }

func opt(mu float64, iters int) api.Options {
	o := api.DefaultOptions()
	o.Friction = mu
	o.Iterations = iters
	o.GravityY = -g
	return o
}

// world 建斜面 + 圆；startGap>0 悬空，199<0 嵌入。
func world(thDeg, mu float64, iters int, startGap float64) (*api.World, int, api.Vec2, api.Vec2) {
	th := thDeg * math.Pi / 180
	ux, uy := -math.Sin(th), math.Cos(th)
	tx, ty := -math.Cos(th), -math.Sin(th)
	w, err := api.NewWorld(opt(mu, iters))
	if err != nil {
		panic(err)
	}
	ci := w.AddBody(api.Vec2{X: (rad + startGap) * ux, Y: (rad + startGap) * uy}, rad, 1)
	w.AddPlane(api.Vec2{}, api.Vec2{X: ux, Y: uy})
	return w, ci, api.Vec2{X: tx, Y: ty}, api.Vec2{X: ux, Y: uy}
}

func main() {
	table12()
	fmt.Println()
	critTable()
	fmt.Println()
	overPushTable()
	fmt.Println()
	dtTable()
	fmt.Println()
	seatedBands()
	fmt.Println()
	flushCells()
}

// 表一：三组倾角 × 两档 μ × 两档 N。协议 P：离面 1 mm 释放→静置 1 s（安放）
// →清零速度→观察 60 s。位移 >1 mm 记“滑动”。
func table12() {
	fmt.Println("表一  协议 P：离面1mm释放→静置1s→清零→观察60s")
	fmt.Printf("%4s %3s %5s | %9s | %6s | %6s | %13s | %12s\n",
		"μ", "N", "θ", "φ=atanμ", "理论", "实测", "位移(m)", "末速(m/s)")
	for _, mu := range []float64{0.3, 0.6} {
		for _, it := range []int{4, 16} {
			for _, th := range []float64{15, 25, 35} {
				pred := "静止"
				if math.Tan(th*math.Pi/180) > mu {
					pred = "滑动"
				}
				slip, vt := seated(th, mu, it, 60*60)
				obs := "静止"
				if math.Abs(slip) > 1e-3 {
					obs = "滑动"
				}
				tag := ""
				if pred != obs {
					tag = fmt.Sprintf("  ✗ 偏差 %+.2f°", th-phiDeg(mu))
				}
				fmt.Printf("%4.2f %3d %5.0f | %9.4f | %6s | %6s | %13.6f | %12.2e%s\n",
					mu, it, th, phiDeg(mu), pred, obs, slip, vt, tag)
			}
			fmt.Println()
		}
	}
}

// seated 是协议 P 的通用实现：从 1 mm 间隙释放→静置 60 帧→清零→观察 frames 帧。
func seated(thDeg, mu float64, iters, frames int) (slip, vt float64) {
	w, ci, t, _ := world(thDeg, mu, iters, 1e-3)
	for i := 0; i < 60; i++ {
		api.Step(w, opt(mu, iters), dt)
	}
	w.Bodies[ci].Vel = api.Vec2{}
	rel := w.Bodies[ci].Pos
	for i := 0; i < frames; i++ {
		api.Step(w, opt(mu, iters), dt)
	}
	b := w.Bodies[ci]
	d := b.Pos.Sub(rel)
	return d.X*t.X + d.Y*t.Y, b.Vel.X*t.X + b.Vel.Y*t.Y
}

// sustained：贴面释放 60 s 末速 >0.01 m/s 视为持续滑动。
func sustained(thDeg, mu float64, iters int) bool {
	w, ci, t, _ := world(thDeg, mu, iters, 0)
	for i := 0; i < 60*60; i++ {
		api.Step(w, opt(mu, iters), dt)
	}
	b := w.Bodies[ci]
	return math.Abs(b.Vel.X*t.X+b.Vel.Y*t.Y) > 1e-2
}

func critTable() {
	fmt.Println("表二  实测临界角（持续滑动判据：贴面释放 60 s 末速 >0.01 m/s）")
	fmt.Printf("%5s | %4s | %11s | %11s | %12s\n", "μ", "N", "θ_c", "φ=atanμ", "θ_c−φ(度)")
	for _, mu := range []float64{0.3, 0.6} {
		phi := phiDeg(mu)
		for _, N := range []int{1, 2, 4, 8, 16, 32, 64} {
			lo, hi := phi-15, phi+3
			for !sustained(lo, mu, N) && lo > phi-25 {
				lo--
			}
			for !sustained(hi, mu, N) && hi < phi+10 {
				hi++
			}
			for k := 0; k < 34; k++ {
				mid := 0.5 * (lo + hi)
				if sustained(mid, mu, N) {
					hi = mid
				} else {
					lo = mid
				}
			}
			fmt.Printf("%5.2f | %4d | %11.4f | %11.4f | %+12.4f\n", mu, N, lo, phi, lo-phi)
		}
		fmt.Println()
	}
}

// overPushTable：圆以穿透 d 放到水平面上，跑一帧，测帧末间隙。
// 若位置修正正确（每帧总推出 ≤ d），间隙应在 [−d, 0]；实测却随 N 线性增长。
func overPushTable() {
	fmt.Println("表三  单帧位置修正的过推（初始嵌入 d=1 mm 的水平面，一帧后的法向间隙）")
	fmt.Printf("%5s | %14s | %16s\n", "N", "实测间隙(m)", "正确上界(≤0)")
	for _, it := range []int{1, 2, 4, 8, 16, 32, 64} {
		w, ci, _, u := world(0, 0, it, -1e-3)
		api.Step(w, opt(0, it), dt)
		gap := w.Bodies[ci].Pos.X*u.X + w.Bodies[ci].Pos.Y*u.Y - rad
		fmt.Printf("%5d | %+14.3e | %16s\n", it, gap, "0")
	}
}

func dtTable() {
	fmt.Println("表四  低于摩擦角的残余滑移随 dt 变化（θ=16.6° < φ=16.70°，μ=0.3，N=4，贴面释放）")
	fmt.Printf("%10s | %12s\n", "dt", "60 s 滑移(m)")
	for _, k := range []int{30, 60, 120, 240, 480} {
		dtv := 1.0 / float64(k)
		w, ci, t, _ := world(16.6, 0.3, 4, 0)
		start := w.Bodies[ci].Pos
		for i := 0; i < 60*k; i++ {
			api.Step(w, opt(0.3, 4), dtv)
		}
		d := w.Bodies[ci].Pos.Sub(start)
		fmt.Printf("%10.6f | %12.3e\n", dtv, d.X*t.X+d.Y*t.Y)
	}
}

// seatedBands：协议 P 下 θ<φ 区间里出现持续滑移（位移>1 mm）的带。
func seatedBands() {
	fmt.Println("表五  协议 P 下 θ<φ 区间内的持续滑移带（步长 0.1°）")
	for _, mu := range []float64{0.3, 0.6} {
		phi := phiDeg(mu)
		for _, it := range []int{4, 16} {
			fmt.Printf("μ=%.2f N=%d φ=%.2f：", mu, it, phi)
			in := false
			var start float64
			n := 0
			for th := phi - 8; th <= phi+1.01; th += 0.1 {
				slip, _ := seated(th, mu, it, 60*60)
				f := math.Abs(slip) > 1e-3
				if f && !in {
					in, start = true, th
				}
				if !f && in {
					fmt.Printf("[%.1f,%.1f) ", start, th)
					in, n = false, n+1
				}
			}
			if in {
				fmt.Printf("[%.1f,%.1f] ", start, phi+1)
				n++
			}
			if n == 0 {
				fmt.Print("（无）")
			}
			fmt.Println()
		}
	}
}

// flushCells：另一种（不静置的）协议——圆恰好贴面放置（圆心到面距离=R），直接观察 60 s。
// 用来复现“一放就滑”的观感，并把位移拆成“安放瞬移”和“之后是否持续滑动”。
func flushCells() {
	fmt.Println("表六  贴面放置、不静置，直接 60 s：位移拆成前 2 s（安放瞬移）与后 58 s")
	fmt.Printf("%4s %3s %5s | %9s | %6s | %12s | %12s | %11s\n",
		"μ", "N", "θ", "φ=atanμ", "理论", "前2s(m)", "后58s(m)", "末速(m/s)")
	for _, mu := range []float64{0.3, 0.6} {
		for _, it := range []int{4, 16} {
			for _, th := range []float64{15, 25, 35} {
				pred := "静止"
				if math.Tan(th*math.Pi/180) > mu {
					pred = "滑动"
				}
				w, ci, t, _ := world(th, mu, it, 0)
				start := w.Bodies[ci].Pos
				var s2 float64
				for i := 0; i < 60*60; i++ {
					api.Step(w, opt(mu, it), dt)
					if i == 2*60-1 {
						d := w.Bodies[ci].Pos.Sub(start)
						s2 = d.X*t.X + d.Y*t.Y
					}
				}
				b := w.Bodies[ci]
				d := b.Pos.Sub(start)
				late := (d.X*t.X + d.Y*t.Y) - s2
				vt := b.Vel.X*t.X + b.Vel.Y*t.Y
				obs := "静止"
				if math.Abs(late) >= 1e-3 {
					obs = "滑动"
				}
				tag := ""
				if pred != obs {
					tag = fmt.Sprintf("  ✗ 判错，偏差 %+.2f°", th-phiDeg(mu))
				}
				fmt.Printf("%4.2f %3d %5.0f | %9.4f | %6s | %12.4f | %12.6f | %11.2e%s\n",
					mu, it, th, phiDeg(mu), pred, s2, late, vt, tag)
			}
			fmt.Println()
		}
	}
}
