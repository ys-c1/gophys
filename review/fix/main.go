// 定位根因 + 验证修复。直接调用 internal/solver 的现有逻辑之外，复制一份
// solver.Step 以便切换“位置修正是否在迭代循环内”。
//
//	go run ./review/fix
package main

import (
	"fmt"
	"math"

	"gophys/internal/collide"
	"gophys/internal/model"
)

const (
	g   = 9.8
	dt  = 1.0 / 60
	rad = 1.0
)

func phiDeg(mu float64) float64 { return math.Atan(mu) * 180 / math.Pi }

// Step 与 internal/solver.Step 等价；corrInLoop=false 时把位置修正移出迭代循环。
func Step(w *model.World, iters int, friction float64, corrInLoop bool) {
	for i := range w.Bodies {
		if !w.Bodies[i].Static {
			w.Bodies[i].Vel = w.Bodies[i].Vel.Add(w.Gravity.Scale(dt))
		}
	}
	cs := make([]model.Contact, 0, 4)
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			if c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j); ok {
				cs = append(cs, c)
			}
		}
	}
	for it := 0; it < iters; it++ {
		for _, c := range cs {
			a, b := &w.Bodies[c.A], &w.Bodies[c.B]
			rv := b.Vel.Sub(a.Vel)
			vn := rv.Dot(c.Normal)
			if vn > 0 {
				continue
			}
			inv := a.InvMass + b.InvMass
			if inv <= 0 {
				continue
			}
			jn := -vn / inv
			imp := c.Normal.Scale(jn)
			if !a.Static {
				a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
			}
			if !b.Static {
				b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
			}
			tangent := model.Vec2{X: -c.Normal.Y, Y: c.Normal.X}
			vt := b.Vel.Sub(a.Vel).Dot(tangent)
			jt := -vt / inv
			maxF := friction * jn
			if jt > maxF {
				jt = maxF
			}
			if jt < -maxF {
				jt = -maxF
			}
			imp2 := tangent.Scale(jt)
			if !a.Static {
				a.Vel = a.Vel.Sub(imp2.Scale(a.InvMass))
			}
			if !b.Static {
				b.Vel = b.Vel.Add(imp2.Scale(b.InvMass))
			}
			if corrInLoop {
				corr := c.Normal.Scale(c.Depth * 0.5 / inv)
				if !a.Static {
					a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
				}
				if !b.Static {
					b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
				}
			}
		}
	}
	if !corrInLoop {
		// 用修正后的实际穿透重新求解，总推出 0.5·depth，与迭代次数无关
		for _, c := range cs {
			a, b := &w.Bodies[c.A], &w.Bodies[c.B]
			inv := a.InvMass + b.InvMass
			if inv <= 0 {
				continue
			}
			cur, ok := collide.Pair(&w.Bodies[c.A], &w.Bodies[c.B], c.A, c.B)
			if !ok {
				continue
			}
			corr := cur.Normal.Scale(cur.Depth * 0.5 / inv)
			if !a.Static {
				a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
			}
			if !b.Static {
				b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
			}
		}
	}
	for i := range w.Bodies {
		if !w.Bodies[i].Static {
			w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
		}
	}
}

func incline(thDeg, mu float64, iters int, corrInLoop bool) *model.World {
	th := thDeg * math.Pi / 180
	ux, uy := -math.Sin(th), math.Cos(th)
	return &model.World{
		Gravity: model.Vec2{Y: -g},
		Bodies: []model.Body{
			{Pos: model.Vec2{X: (rad + 1e-3) * ux, Y: (rad + 1e-3) * uy}, Mass: 1, InvMass: 1, Radius: rad},
			{Pos: model.Vec2{}, Static: true, Shape: model.ShapePlane, Normal: model.Vec2{X: ux, Y: uy}},
		},
	}
}

// slideAfterSeating：从 1 mm 间隙释放→静置 1 s→清零→观察 60 s，返回沿坡位移
func slideAfterSeating(thDeg, mu float64, iters int, corrInLoop bool) float64 {
	th := thDeg * math.Pi / 180
	tx, ty := -math.Cos(th), -math.Sin(th)
	w := incline(thDeg, mu, iters, corrInLoop)
	for i := 0; i < 60; i++ {
		Step(w, iters, mu, corrInLoop)
	}
	w.Bodies[0].Vel = model.Vec2{}
	rel := w.Bodies[0].Pos
	for i := 0; i < 60*60; i++ {
		Step(w, iters, mu, corrInLoop)
	}
	d := w.Bodies[0].Pos.Sub(rel)
	return d.X*tx + d.Y*ty
}

func bands(mu float64, iters int, corrInLoop bool) (n int) {
	phi := phiDeg(mu)
	in := false
	var start float64
	out := ""
	for th := phi - 8; th <= phi+1.01; th += 0.1 {
		f := math.Abs(slideAfterSeating(th, mu, iters, corrInLoop)) > 1e-3
		if f && !in {
			in, start = true, th
		}
		if !f && in {
			out += fmt.Sprintf("[%.1f,%.1f) ", start, th)
			in, n = false, n+1
		}
	}
	if in {
		out += fmt.Sprintf("[%.1f,%.1f] ", start, phi+1)
		n++
	}
	fmt.Printf("   %s\n", out)
	return
}

func main() {
	fmt.Println("判据：从 1 mm 间隙释放→静置 1 s→清零速度→观察 60 s；位移 >1 mm 记“动”。")
	fmt.Println("列出的区间都 < φ（即本应静止）。")
	for _, mu := range []float64{0.3, 0.6} {
		for _, it := range []int{4, 16} {
			fmt.Printf("\nμ=%.2f N=%d φ=%.2f\n", mu, it, phiDeg(mu))
			fmt.Print("  仓库（位置修正在迭代循环内）：\n")
			bands(mu, it, true)
			fmt.Print("  修复（位置修正移出循环）：\n")
			bands(mu, it, false)
		}
	}
}
