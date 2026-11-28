package api

import (
	"math"
	"testing"
)

func TestDeterministic(t *testing.T) {
	var first []Vec2
	for run := 0; run < 2; run++ {
		w, err := NewWorld(DefaultOptions())
		if err != nil {
			t.Fatal(err)
		}
		w.AddBody(Vec2{X: 0, Y: 3}, 1, 1)
		w.AddBody(Vec2{X: 0, Y: 0}, 1, -1)
		for i := 0; i < 60; i++ {
			if _, err := Step(w, DefaultOptions(), 1.0/60); err != nil {
				t.Fatal(err)
			}
		}
		pos := make([]Vec2, len(w.Bodies))
		for i, b := range w.Bodies {
			pos[i] = b.Pos
		}
		if run == 0 {
			first = pos
			continue
		}
		for i := range pos {
			if math.Abs(pos[i].X-first[i].X) > 1e-12 || math.Abs(pos[i].Y-first[i].Y) > 1e-12 {
				t.Fatalf("非确定性: %v vs %v", pos[i], first[i])
			}
		}
	}
}

func TestNoPenetration(t *testing.T) {
	w, _ := NewWorld(DefaultOptions())
	w.AddBody(Vec2{X: 0, Y: 1.5}, 1, 1)
	w.AddBody(Vec2{X: 0, Y: 0}, 1, -1)
	for i := 0; i < 120; i++ {
		Step(w, DefaultOptions(), 1.0/60)
	}
	d := w.Bodies[0].Pos.Sub(w.Bodies[1].Pos).Len()
	if d < 2-1e-6 {
		t.Fatalf("穿透未分离: 距离=%v", d)
	}
}

func TestRejects(t *testing.T) {
	if _, err := NewWorld(Options{Iterations: 0, Restitution: 0, Friction: 0.3}); err == nil {
		t.Fatal("迭代次数为零应报错")
	}
	if _, err := NewWorld(Options{Iterations: 8, Restitution: 2, Friction: 0.3}); err == nil {
		t.Fatal("恢复系数越界应报错")
	}
}

// TestPureRolling 带自旋的球撞墙后应在预测帧数内进入纯滚：
// 切向相对速度 vt = vx + ωR 每帧减 3μg·dt（实心圆盘），
// 收敛后 |vx/ω| = R。
func TestPureRolling(t *testing.T) {
	opt := DefaultOptions()
	opt.GravityY = -9.8
	w, err := NewWorld(opt)
	if err != nil {
		t.Fatal(err)
	}
	w.AddBody(Vec2{X: 0, Y: -1000001}, 1000000, -1) // 墙，近似平面
	ball := w.AddBody(Vec2{X: 0, Y: -1e-6}, 1, 1)
	w.Bodies[ball].Vel = Vec2{X: 4 * math.Cos(math.Pi/4), Y: -4 * math.Sin(math.Pi/4)}
	w.Bodies[ball].AngVel = 8
	dt := 1.0 / 60
	// 预测：撞击帧摩擦冲量 μ·jn 削去 3μ·vn，之后每帧削 3μg·dt。
	vt0 := 4*math.Cos(math.Pi/4) + 8
	vt1 := vt0 - 3*opt.Friction*(4*math.Sin(math.Pi/4)+9.8*dt)
	want := 1 + int(math.Ceil((vt1-0.01)/(3*opt.Friction*9.8*dt)))
	got := -1
	for i := 1; i <= 200; i++ {
		n, err := Step(w, opt, dt)
		if err != nil {
			t.Fatal(err)
		}
		if n == 0 {
			continue
		}
		b := w.Bodies[ball]
		if math.Abs(b.Vel.X+b.AngVel) < 0.01 {
			got = i
			break
		}
	}
	if got != want {
		t.Fatalf("纯滚帧数: got %d, want %d", got, want)
	}
	b := w.Bodies[ball]
	if r := b.Vel.X / b.AngVel; math.Abs(r+1) > 1e-6 {
		t.Fatalf("纯滚比值 vx/ω 应为 -R=-1, got %v", r)
	}
}
