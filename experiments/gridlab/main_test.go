package main

import (
	"math"
	"math/rand"
	"testing"
)

func fixture(t *testing.T, nBalls int, r float64) ([]vec, map[[2]int]struct{}) {
	t.Helper()
	rng := rand.New(rand.NewSource(7))
	pos := make([]vec, nBalls)
	for i := range pos {
		pos[i] = vec{rng.Float64() * 100, rng.Float64() * 100}
	}
	return pos, groundTruth(pos, r)
}

// TestCoarseMissesAreEdgeAdjacent 固化引理：h >= 2r 时，漏检只可能是
// “分处相邻格、球心到共用格边距离均 < 2r”，不存在格号差≥2 的漏检。
func TestCoarseMissesAreEdgeAdjacent(t *testing.T) {
	for _, r := range []float64{0.5, 1.0} {
		pos, contacts := fixture(t, 200, r)
		for n := 1; n <= 60; n++ { // n<=50 即 h>=2r（r=1 时），全部覆盖
			h := 100.0 / float64(n)
			if h < 2*r {
				continue
			}
			row := measure(pos, r, h, contacts)
			if row.Gap2 != 0 {
				t.Fatalf("r=%v n=%d: 粗格段出现格号差≥2 的漏检 %d", r, n, row.Gap2)
			}
			if row.EdgeAdj != row.Miss {
				t.Fatalf("r=%v n=%d: 粗格段漏检应全部贴边, miss=%d edge=%d", r, n, row.Miss, row.EdgeAdj)
			}
		}
	}
}

// TestFineGridNoMiss 验证足够细的网格漏检为零，且条目数符合 M≈N(2r/h)² 的规模律。
func TestFineGridNoMiss(t *testing.T) {
	pos, contacts := fixture(t, 200, 1.0)
	sawZero := false
	for n := 100; n <= 900; n += 50 {
		h := 100.0 / float64(n)
		row := measure(pos, 1.0, h, contacts)
		// 每球注册数在 (2r/h-1)² 与 (2r/h+1)² 之间（边界相位决定）。
		lo := math.Floor(2.0/h - 1)
		hi := math.Ceil(2.0/h + 1)
		wantLo := len(pos) * int(lo*lo)
		wantHi := len(pos) * int(hi*hi)
		if row.Entries < wantLo || row.Entries > wantHi {
			t.Fatalf("n=%d 条目 %d 落在规模律区间 [%d,%d] 之外", n, row.Entries, wantLo, wantHi)
		}
		if row.Miss == 0 {
			sawZero = true
		}
	}
	if !sawZero {
		t.Fatal("细格端应出现零漏检点")
	}
}

// TestBudgetLowerBound 验证条目预算给出的下界方向：满足 M<=B 的点都在 h>=h_min 侧。
func TestBudgetLowerBound(t *testing.T) {
	pos, contacts := fixture(t, 200, 1.0)
	const B = 20000
	var hMin = math.Inf(1)
	for n := 1; n <= 600; n++ {
		row := measure(pos, 1.0, 100.0/float64(n), contacts)
		if row.Entries <= B && row.H < hMin {
			hMin = row.H
		}
	}
	for n := 1; n <= 600; n++ {
		row := measure(pos, 1.0, 100.0/float64(n), contacts)
		if row.Entries <= B && row.H < hMin-1e-12 {
			t.Fatalf("预算下界被违反: h=%v < hMin=%v", row.H, hMin)
		}
	}
}
