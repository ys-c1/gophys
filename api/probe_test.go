package api

import (
	"fmt"
	"testing"
)

func runFirstContact(t *testing.T, ma, mb, dtApproach, dtContact float64, iters int) {
	const R = 1.0
	const u = 1.0 // cell/s，向下
	const eps = 1e-9
	const preSteps = 3

	opt := DefaultOptions()
	opt.Iterations = iters
	opt.Friction = 0
	opt.Restitution = 0
	w, err := NewWorld(opt)
	if err != nil {
		t.Fatal(err)
	}
	// A 在上，B 在下，相距 (preSteps)*u*dtApproach + eps，A 以 u 向下。
	gap := float64(preSteps)*u*dtApproach + eps
	w.AddBody(Vec2{X: 0, Y: 2*R + gap}, R, ma)
	w.AddBody(Vec2{X: 0, Y: 0}, R, mb)
	w.Bodies[0].Vel = Vec2{Y: -u}

	var (
		depth, dGap, vA, vB float64
		detected            bool
		stepIdx             int
	)
	for i := 0; i < preSteps+2; i++ {
		beforeA, beforeB := w.Bodies[0].Pos.Y, w.Bodies[1].Pos.Y
		cs, _ := Step(w, opt, dtApproach)
		afterA, afterB := w.Bodies[0].Pos.Y, w.Bodies[1].Pos.Y
		if cs > 0 {
			detected = true
			stepIdx = i
			depth = 2*R - (beforeB - beforeA)
			dGap = (afterB - afterA) - (beforeB - beforeA)
			vA, vB = w.Bodies[0].Vel.Y, w.Bodies[1].Vel.Y
			break
		}
	}
	if !detected {
		t.Logf("未检测到接触")
		return
	}
	// 相对速度（分离为正）
	vnAfter := vA - vB // A 在上，向下为负；A 相对 B 向上为正表示分离
	invSum := 1/ma + 1/mb
	predRel := float64(iters) * 0.5 * depth
	predCA := predRel * (1 / ma) / invSum
	predCB := predRel * (1 / mb) / invSum
	fmt.Printf("m=%g:%g it=%d step=%d depth=%.9f  dGap=%.9f  dGap/depth=%.4f (pred %.4f)  vA=%.9f vB=%.9f vnAfter=%.3e  cA/d=%.4f cB/d=%.4f\n",
		ma, mb, iters, stepIdx, depth, dGap, dGap/depth, predRel/depth, vA, vB, vnAfter,
		(predCA/depth), (predCB/depth))
	_ = predCA
	_ = predCB
}

func TestProbeFirstContact(t *testing.T) {
	dt := 1.0 / 60
	for _, iters := range []int{1, 2, 3, 4, 8} {
		for _, m := range [][2]float64{{1, 1}, {1, 4}, {4, 1}, {2, 3}, {3, 2}, {1, 1000}, {1000, 1}} {
			runFirstContact(t, m[0], m[1], dt, dt, iters)
		}
		fmt.Println()
	}
}
