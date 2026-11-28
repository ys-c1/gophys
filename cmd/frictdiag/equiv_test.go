package main

import (
	"math"
	"testing"

	"gophys/internal/model"
	"gophys/internal/solver"
)

// TestRepoMatchesSolver 断言诊断工具的 Repo 模式与 internal/solver.Step 逐位一致，
// 因此报告里所有对照都建立在真实求解器行为之上。
func TestRepoMatchesSolver(t *testing.T) {
	th := 26.565051177 * math.Pi / 180
	g := 9.8
	dt := 1.0 / 60
	cfg := Config{Mode: Repo, Mu: 0.45, Theta: th, G: g, Dt: dt, Iters: 8, Frames: 300}

	// 仓库路径
	const R = 1e6
	const r = 0.5
	w := model.World{
		Bodies: []model.Body{
			{Pos: model.Vec2{X: 0, Y: -R}, Radius: R, Static: true, Mass: -1},
			{Pos: model.Vec2{X: 0, Y: r}, Radius: r, Mass: 1, InvMass: 1},
		},
		Gravity: model.Vec2{X: g * math.Sin(th), Y: -g * math.Cos(th)},
	}
	// 诊断路径
	s := NewSim(cfg)

	for f := 0; f < cfg.Frames; f++ {
		solver.Step(&w, dt, cfg.Iters, 0, cfg.Mu)
		s.Step()
		for i := range w.Bodies {
			if w.Bodies[i].Pos != s.w.Bodies[i].Pos || w.Bodies[i].Vel != s.w.Bodies[i].Vel {
				t.Fatalf("帧 %d 体 %d 不一致: repo pos=%v vel=%v / diag pos=%v vel=%v",
					f, i, w.Bodies[i].Pos, w.Bodies[i].Vel, s.w.Bodies[i].Pos, s.w.Bodies[i].Vel)
			}
		}
	}
}
