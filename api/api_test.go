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
