package tunnel

import (
	"math"
	"testing"
)

func TestMinSubsteps(t *testing.T) {
	cases := []struct {
		speed, dt, thick float64
		want             int
	}{
		{0, 1.0 / 60, 0.5, 1},
		{30, 1.0 / 60, 0.5, 1}, // 0.5 恰好等于墙厚，安全
		{30.000001, 1.0 / 60, 0.5, 2},
		{300, 1.0 / 60, 0.5, 10}, // 5 / 0.5
		{1000, 1.0 / 60, 0.5, 34},
		{1000, 1.0 / 60, 1.0, 17},
	}
	for _, c := range cases {
		got, err := MinSubsteps(c.speed, c.dt, c.thick)
		if err != nil {
			t.Fatalf("MinSubsteps(%v,%v,%v): %v", c.speed, c.dt, c.thick, err)
		}
		if got != c.want {
			t.Fatalf("MinSubsteps(%v,%v,%v)=%d, 期望 %d", c.speed, c.dt, c.thick, got, c.want)
		}
	}
}

func TestMinSubstepsScalesLinearly(t *testing.T) {
	const dt, thick = 1.0 / 60, 0.5
	base, err := MinSubsteps(100, dt, thick)
	if err != nil {
		t.Fatal(err)
	}
	if base != 4 { // 100/60 / 0.5 = 3.333
		t.Fatalf("MinSubsteps(100)=%d，期望 4", base)
	}
	for _, k := range []float64{2, 3, 4, 8} {
		got, err := MinSubsteps(100*k, dt, thick)
		if err != nil {
			t.Fatal(err)
		}
		dist := 100 * k * dt
		// n 是让 n*墙厚 覆盖 位移 的最小整数。
		if float64(got)*thick < dist {
			t.Fatalf("速度 %v 倍时步数=%d 不足，%d*%.2f < %.4f", k, got, got, thick, dist)
		}
		if float64(got-1)*thick >= dist {
			t.Fatalf("速度 %v 倍时步数=%d 不是最小", k, got)
		}
	}
	// 墙厚翻倍，所需步数不增。
	thickDouble, _ := MinSubsteps(100, dt, 2*thick)
	if thickDouble > base {
		t.Fatalf("墙厚翻倍后步数反而增大: %d > %d", thickDouble, base)
	}
}

func TestMinSubstepsRejects(t *testing.T) {
	bad := []struct{ speed, dt, thick float64 }{
		{100, 0, 0.5},
		{100, 1.0 / 60, 0},
		{100, 1.0 / 60, -1},
		{-100, 1.0 / 60, 0.5},
		{math.NaN(), 1.0 / 60, 0.5},
	}
	for _, c := range bad {
		if _, err := MinSubsteps(c.speed, c.dt, c.thick); err == nil {
			t.Fatalf("应拒绝 speed=%v dt=%v thick=%v", c.speed, c.dt, c.thick)
		}
	}
}

func TestWindowMS(t *testing.T) {
	if got, err := WindowMS(0, 0.5); err != nil || !math.IsInf(got, 1) {
		t.Fatalf("零速度窗口应为 +Inf，得到 %v, %v", got, err)
	}
	if got, err := WindowMS(1000, 0.5); err != nil || math.Abs(got-0.5) > 1e-12 {
		t.Fatalf("WindowMS(1000,0.5)=%v, %v，期望 0.5", got, err)
	}
	// 窗口与墙厚成正比：墙厚翻倍，窗口翻倍。
	a, err := WindowMS(300, 0.5)
	if err != nil {
		t.Fatal(err)
	}
	b, err := WindowMS(300, 1.0)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(b-2*a) > 1e-12 {
		t.Fatalf("窗口未随墙厚线性变化: %v vs %v", b, 2*a)
	}
	for _, bad := range []struct{ speed, thick float64 }{{100, 0}, {100, -0.5}, {-1, 0.5}, {math.NaN(), 0.5}} {
		if _, err := WindowMS(bad.speed, bad.thick); err == nil {
			t.Fatalf("应拒绝 speed=%v thick=%v", bad.speed, bad.thick)
		}
	}
}

func TestSweepOutcomes(t *testing.T) {
	w := Wall{Near: 0, Thickness: 0.5}
	cases := []struct {
		name      string
		x0, speed float64
		dt        float64
		n         int
		want      Outcome
	}{
		{"慢速命中", -1, 30, 1.0 / 60, 8, Hit},
		{"快速一帧跨墙", -1, 1000, 1.0 / 60, 1, Tunnel},
		{"未到墙", -100, 10, 1.0 / 60, 8, Miss},
		{"恰到墙内", 0, 0.1, 1.0 / 60, 8, Hit},
	}
	for _, c := range cases {
		got, err := Sweep(w, c.x0, c.speed, c.dt, c.n, 16)
		if err != nil {
			t.Fatalf("%s: %v", c.name, err)
		}
		if got != c.want {
			t.Fatalf("%s: 得到 %v，期望 %v", c.name, got, c.want)
		}
	}
}

// TestCrossover 验证穿越与不穿越的分界就是“子步位移是否大于墙厚”。
func TestCrossover(t *testing.T) {
	const dt = 1.0 / 60
	speeds := []float64{100, 200, 300, 800, 1000}
	thick := []float64{0.5, 1.0}
	for _, v := range speeds {
		for _, tk := range thick {
			for _, n := range []int{2, 4, 8} {
				r, err := Measure(Spec{Speed: v, Thickness: tk, Substeps: n, Dt: dt, Trials: 32})
				if err != nil {
					t.Fatal(err)
				}
				shouldTunnel := r.SubDisp > tk
				if shouldTunnel && r.Crossings == 0 {
					t.Fatalf("v=%v t=%v n=%d: 子步位移 %.6f 超过墙厚，但 32 个相位无一穿越", v, tk, n, r.SubDisp)
				}
				if !shouldTunnel && r.Crossings != 0 {
					t.Fatalf("v=%v t=%v n=%d: 子步位移 %.6f 未超过墙厚，却穿越 %d 次", v, tk, n, r.SubDisp, r.Crossings)
				}
				if r.Crossings != r.Predicted {
					t.Fatalf("v=%v t=%v n=%d: 实测 %d，解析 %d", v, tk, n, r.Crossings, r.Predicted)
				}
			}
		}
	}
}

// TestSufficientSubsteps 验证取到下界步数后，任意相位都不再穿越。
func TestSufficientSubsteps(t *testing.T) {
	const dt = 1.0 / 60
	for _, v := range []float64{50, 100, 300, 800, 1000, 3000} {
		for _, tk := range []float64{0.5, 1.0} {
			n, err := MinSubsteps(v, dt, tk)
			if err != nil {
				t.Fatal(err)
			}
			r, err := Measure(Spec{Speed: v, Thickness: tk, Substeps: n, Dt: dt, Trials: 256})
			if err != nil {
				t.Fatal(err)
			}
			if r.Crossings != 0 {
				t.Fatalf("v=%v t=%v n=%d(下界): 仍穿越 %d 次", v, tk, n, r.Crossings)
			}
		}
	}
}

// TestRadiusIndependence 验证把半径改掉不影响穿越次数：判定只用圆心。
func TestRadiusIndependence(t *testing.T) {
	const dt = 1.0 / 60
	for _, v := range []float64{100, 300, 800, 1000} {
		for _, tk := range []float64{0.5, 1.0} {
			for _, n := range []int{2, 4, 8} {
				a, err := Measure(Spec{Speed: v, Thickness: tk, Substeps: n, Dt: dt, Trials: 32, Radius: 0})
				if err != nil {
					t.Fatal(err)
				}
				b, err := Measure(Spec{Speed: v, Thickness: tk, Substeps: n, Dt: dt, Trials: 32, Radius: 1})
				if err != nil {
					t.Fatal(err)
				}
				if a.Crossings != b.Crossings {
					t.Fatalf("v=%v t=%v n=%d: 半径改变后有差异 %d vs %d", v, tk, n, a.Crossings, b.Crossings)
				}
			}
		}
	}
}

// TestPredictedMatchesMeasured 是本任务的核心核对：每个组合的实测穿越次数
// 与解析相位计数一致，总偏差为零。
func TestPredictedMatchesMeasured(t *testing.T) {
	const dt = 1.0 / 60
	var specs []Spec
	for _, v := range []float64{100, 200, 300, 800, 1000} {
		for _, tk := range []float64{0.5, 1.0} {
			for _, n := range []int{2, 4, 8} {
				specs = append(specs, Spec{Speed: v, Thickness: tk, Substeps: n, Dt: dt, Trials: 32})
			}
		}
	}
	results, dev, err := MeasureAll(specs)
	if err != nil {
		t.Fatal(err)
	}
	if dev.Absolute != 0 {
		t.Fatalf("实测与解析偏差=%d，非零", dev.Absolute)
	}
	for _, r := range results {
		if r.Crossings != r.Predicted {
			t.Fatalf("v=%v t=%v n=%d: 实测 %d，解析 %d", r.Spec.Speed, r.Spec.Thickness, r.Spec.Substeps, r.Crossings, r.Predicted)
		}
	}
}
