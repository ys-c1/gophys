package main

import (
	"math"
	"testing"
)

func TestAnalyticMatchesSimulation(t *testing.T) {
	const dt, steps = 1e-3, 2000
	for _, c := range configs {
		for _, e := range []float64{1.0, 0.5} {
			_, _, _, rM := run(c, e, dt, steps)
			rA := analyticR(c.masses, e)
			if math.Abs(rM-rA) > 1e-6 {
				t.Errorf("%s e=%v: 解析 %v 仿真 %v", c.name, e, rA, rM)
			}
		}
	}
}

func TestBoundaryConfig(t *testing.T) {
	// e=1 边界配置应恰好给出一半动能；e=0.5 下可行域为空，实际仅 81/512。
	c := configs[0]
	if got := analyticR(c.masses, 1.0); math.Abs(got-0.5) > 1e-12 {
		t.Fatalf("e=1 边界 R=%v", got)
	}
	if got := analyticR(c.masses, 0.5); math.Abs(got-81.0/512) > 1e-12 {
		t.Fatalf("e=0.5 边界配置 R=%v", got)
	}
}

func TestEliminationRoots(t *testing.T) {
	// e=1，k=16：a 的可行区间端点为 3±2√2，且端点处 b=1。
	r := 3 - 2*math.Sqrt2
	if math.Abs(r-configs[0].masses[1]) > 1e-12 {
		t.Fatalf("r=%v", r)
	}
	// 区域内点 a=1 时，b 的两个根为 3±2√2。
	for _, want := range []float64{3 - 2*math.Sqrt2, 3 + 2*math.Sqrt2} {
		if got := math.Pow(1+1.0, 4) * g(1) * g(want); math.Abs(got-0.5) > 1e-12 {
			t.Fatalf("b=%v 时 R=%v", want, got)
		}
	}
	// 临界恢复系数。
	ec := math.Pow(2, 0.75) - 1
	if math.Abs(ec-0.68179283) > 1e-7 {
		t.Fatalf("e_c=%v", ec)
	}
}
