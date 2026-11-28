package solver

import (
	"math"
	"testing"

	"gophys/internal/model"
)

func stack(n int) *model.World {
	w := &model.World{Gravity: model.Vec2{Y: -9.8}}
	w.Bodies = append(w.Bodies, model.Body{Pos: model.Vec2{Y: -100}, Radius: 100, Static: true})
	for i := 1; i <= n; i++ {
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{Y: float64(2*i - 1)}, Mass: 1, InvMass: 1, Radius: 1,
		})
	}
	return w
}

// TestAuditedMatchesStep 保证审计路径不改变原求解器的任何数值行为。
func TestAuditedMatchesStep(t *testing.T) {
	for _, n := range []int{1, 3, 10} {
		w1, w2 := stack(n), stack(n)
		for s := 0; s < 120; s++ {
			Step(w1, 1.0/60, 8, 0, 0.3)
			StepAudited(w2, 1.0/60, 8, 0, 0.3)
		}
		for i := range w1.Bodies {
			if math.Abs(w1.Bodies[i].Pos.X-w2.Bodies[i].Pos.X) > 0 ||
				math.Abs(w1.Bodies[i].Pos.Y-w2.Bodies[i].Pos.Y) > 0 ||
				math.Abs(w1.Bodies[i].Vel.X-w2.Bodies[i].Vel.X) > 0 ||
				math.Abs(w1.Bodies[i].Vel.Y-w2.Bodies[i].Vel.Y) > 0 {
				t.Fatalf("N=%d body=%d 审计路径与原路径数值不一致", n, i)
			}
		}
	}
}

// TestCorrectionWorkNonNegative 位置修正位移恒沿分离方向，
// 对任何非负法向力其做功 W = Fn·Δ 恒非负（静止接触即净注入）。
func TestCorrectionWorkNonNegative(t *testing.T) {
	w := stack(10)
	for s := 0; s < 120; s++ {
		_, events := StepAudited(w, 1.0/60, 8, 0, 0.3)
		for _, e := range events {
			if e.RelSep < 0 {
				t.Fatalf("step=%d 接触(%d,%d) 修正分离位移为负: %v", s, e.A, e.B, e.RelSep)
			}
			// 法向力取静态承载（正），注入功必须 >= 0
			load := float64(10-e.B+1) * 9.8
			if work := load * e.RelSep; work < 0 {
				t.Fatalf("step=%d 接触(%d,%d) 修正功为负: %v", s, e.A, e.B, work)
			}
		}
	}
}

// TestCapBoundary 用 1e-3 J/步的上限复现层数判定：N=1 过线，N>=2 越界。
func TestCapBoundary(t *testing.T) {
	const limit = 1e-3
	steady := func(n, steps, iters int) float64 {
		w := stack(n)
		var sum float64
		cnt := 0
		for s := 0; s < steps; s++ {
			_, events := StepAudited(w, 1.0/60, iters, 0, 0.3)
			stepW := 0.0
			for _, e := range events {
				load := float64(n-e.B+1) * 9.8
				stepW += load * e.RelSep
			}
			if s >= steps/2 {
				sum += stepW
				cnt++
			}
		}
		return sum / float64(cnt)
	}
	if got := steady(1, 300, 1); got >= limit {
		t.Fatalf("N=1 应低于上限，实际 %.3e J/步", got)
	}
	for n := 2; n <= 5; n++ {
		if got := steady(n, 300, 1); got < limit {
			t.Fatalf("N=%d 应越界，实际 %.3e J/步", n, got)
		}
	}
}
