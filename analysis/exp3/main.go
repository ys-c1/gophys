// 驱动真实的 internal/solver.Step（不是重实现），把小圆放在超大静圆上模拟坡面，
// 测量不同倾角/摩擦下的稳态沿坡速度，核对提交代码的真实结算行为。
package main

import (
	"fmt"
	"math"

	"gophys/internal/model"
	"gophys/internal/solver"
)

func main() {
	const (
		g      = 9.8
		dt     = 1.0 / 60
		frames = 1800
		iters  = 8
		R      = 500.0 // 静圆半径，局部近似平面
		r      = 1.0
	)
	angles := []float64{10, 17, 24}
	mus := []float64{0.3, 0.5}

	fmt.Printf("real solver.Step  iters=%d frames=%d R=%.0f (incline approx)\n\n", iters, frames, R)
	fmt.Printf("%-6s %-5s %-12s %-12s %-10s\n", "theta", "mu", "vt_steady", "speed", "verdict")
	for _, th := range angles {
		a := th * math.Pi / 180
		nx, ny := -math.Sin(a), math.Cos(a) // 坡外法线，决定小圆初始位置
		for _, mu := range mus {
			w := &model.World{Gravity: model.Vec2{X: 0, Y: -g}}
			// 静圆在原点；小圆放在法线方向 R+r 处
			w.Bodies = append(w.Bodies,
				model.Body{Pos: model.Vec2{X: 0, Y: 0}, Radius: R, Static: true},
				model.Body{Pos: model.Vec2{X: nx * (R + r), Y: ny * (R + r)},
					Vel: model.Vec2{X: 0, Y: 0}, Radius: r, Mass: 1, InvMass: 1})
			for k := 0; k < frames; k++ {
				solver.Step(w, dt, iters, 0, mu)
				// 每帧把小圆投回接触距离，模拟无限长坡面（消除大圆曲率漂移）
				m := &w.Bodies[1]
				dx, dy := m.Pos.X, m.Pos.Y
				L := math.Hypot(dx, dy)
				if math.Abs(L-(R+r)) > 1e-12 {
					s := (R + r) / L
					m.Pos.X = dx * s
					m.Pos.Y = dy * s
				}
			}
			m := w.Bodies[1]
			// 末态法线/切线由当前位置重算
			L := math.Hypot(m.Pos.X, m.Pos.Y)
			nnx, nny := m.Pos.X/L, m.Pos.Y/L
			ttx, tty := -nny, nnx
			vt := m.Vel.X*ttx + m.Vel.Y*tty
			verdict := "HOLDS"
			if math.Abs(vt) > 1e-3 {
				verdict = "SLIDES"
			}
			fmt.Printf("%-6.0f %-5.1f %-12.5f %-12.5f %-10s\n", th, mu, vt, math.Hypot(m.Vel.X, m.Vel.Y), verdict)
		}
	}
}
