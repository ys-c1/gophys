package roll

import (
	"math"
	"testing"
)

const (
	testG  = 9.8
	testR  = 0.5
	testDt = 1e-5
)

// 三组实验：初速度、目标距离（格）、运动区间。
var groups = []struct {
	name   string
	v0     float64
	target float64
	roll   bool // true=纯滚发射（先滚后停），false=锁旋滑块（全程滑移）
}{
	{"G1", 5.6, 4, true},
	{"G2", 8.4, 9, true},
	{"G3", 4.2, 9, false},
}

func close(a, b, tol float64) bool { return math.Abs(a-b) <= tol }

// 测试报告原始发现：无初旋自由球的停止距离对不上单一系数平方律。
// 实测应落在分段公式 (11/9)·v0^2/(2μg) 上，与朴素平方律差 11/9 倍。
func TestMixedNotSingleSquareLaw(t *testing.T) {
	mu := 0.3
	for _, v0 := range []float64{2, 4, 8} {
		p := Params{MuK: mu, MuR: mu, G: testG, R: testR}
		got := Simulate(v0, 0, p, testDt)
		if !got.Rolled {
			t.Fatalf("v0=%v: 自由球应进入纯滚", v0)
		}
		want := StopDistanceMixed(v0, mu, mu, testG)
		if !close(got.Distance, want, 1e-2) {
			t.Fatalf("v0=%v: 实测 %v, 分段公式 %v", v0, got.Distance, want)
		}
		naive := StopDistanceSlip(v0, mu, testG)
		if ratio := want / naive; !close(ratio, 11.0/9.0, 1e-9) {
			t.Fatalf("v0=%v: 分段/朴素 = %v, 应为 11/9", v0, ratio)
		}
	}
}

// 逆问题两个解的存在性：每个分支的距离函数关于 μ 连续严格递减，
// 值域 (0,+∞)，故任一目标 D>0 在每支上恰有一解；且 μ_R = 1.5 μ_S ≠ μ_S。
func TestTwoInverseSolutions(t *testing.T) {
	for _, g := range groups {
		muS := SolveMuSlip(g.v0, g.target, testG)
		muR := SolveMuRoll(g.v0, g.target, testG)
		if muS <= 0 || muR <= 0 {
			t.Fatalf("%s: 解应为正, μ_S=%v μ_R=%v", g.name, muS, muR)
		}
		if !close(muR, 1.5*muS, 1e-12) {
			t.Fatalf("%s: μ_R 应为 1.5 μ_S, 得 %v vs %v", g.name, muR, muS)
		}
		if d := StopDistanceSlip(g.v0, muS, testG); !close(d, g.target, 1e-9) {
			t.Fatalf("%s: 滑移支回代得 %v, 目标 %v", g.name, d, g.target)
		}
		if d := StopDistanceRoll(g.v0, muR, testG); !close(d, g.target, 1e-9) {
			t.Fatalf("%s: 滚动支回代得 %v, 目标 %v", g.name, d, g.target)
		}
	}
}

// 三组核验：反解系数代回仿真量实测距离。
// G1 选对分支（纯滚发射用 μ_R）；G2、G3 故意选错分支，核对偏差因子。
func TestBranchVerification(t *testing.T) {
	// G1: 纯滚发射，选滚动支 μ_R = 0.6，应命中 4 格。
	g1 := groups[0]
	muR := SolveMuRoll(g1.v0, g1.target, testG)
	p := Params{MuK: muR, MuR: muR, G: testG, R: testR}
	got := Simulate(g1.v0, g1.v0/testR, p, testDt)
	if !close(got.Distance, g1.target, 1e-2) {
		t.Fatalf("G1 选对分支: 实测 %v, 目标 %v", got.Distance, g1.target)
	}

	// G2: 纯滚发射，错选滑移支 μ_S = 0.4 当滚动阻力，实测应为 1.5 倍目标。
	g2 := groups[1]
	muS := SolveMuSlip(g2.v0, g2.target, testG)
	p = Params{MuK: muS, MuR: muS, G: testG, R: testR}
	got = Simulate(g2.v0, g2.v0/testR, p, testDt)
	if want := 1.5 * g2.target; !close(got.Distance, want, 1e-2) {
		t.Fatalf("G2 选错分支: 实测 %v, 预期偏差后 %v", got.Distance, want)
	}

	// G3: 锁旋滑块全程滑移，错选滚动支 μ_R = 0.15 当动摩擦，实测应为 2/3 倍目标。
	g3 := groups[2]
	muR3 := SolveMuRoll(g3.v0, g3.target, testG)
	p = Params{MuK: muR3, G: testG, R: testR, LockSpin: true}
	got = Simulate(g3.v0, 0, p, testDt)
	if want := (2.0 / 3.0) * g3.target; !close(got.Distance, want, 1e-2) {
		t.Fatalf("G3 选错分支: 实测 %v, 预期偏差后 %v", got.Distance, want)
	}
}
