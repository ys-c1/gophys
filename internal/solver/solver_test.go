package solver

import (
	"math"
	"testing"

	"gophys/internal/model"
)

// 五球牛顿摆，球数固定为五，单位：格、格/秒。
const cradleBalls = 5

// wedge 位置给出沿接触链单调递减的深度 0.20/0.10/0.05/0.03，
// 深度优先次序与链次序 [01 12 23 34] 完全一致且无并列、无浮点歧义。
func cradleWorld(pos []float64, v0 float64) *model.World {
	w := &model.World{}
	for i := 0; i < cradleBalls; i++ {
		v := 0.0
		if i == 0 {
			v = v0
		}
		w.Bodies = append(w.Bodies, model.Body{
			Pos:     model.Vec2{X: pos[i]},
			Vel:     model.Vec2{X: v},
			Mass:    1,
			InvMass: 1,
			Radius:  1,
		})
	}
	return w
}

var wedgePos = []float64{0, 1.8, 3.7, 5.65, 7.62}

func vx(w *model.World) []float64 {
	out := make([]float64, cradleBalls)
	for i, b := range w.Bodies {
		out[i] = b.Vel.X
	}
	return out
}

// 等质量等球，沿 x 一维，摩擦无切向贡献，置 0。
const noFriction = 0.0

// TestCradleElasticMiddleBallsStrictlyZero：恢复系数 1 时，单次扫掠后
// 只有最右球带着初速度离开，中间三球（编号 1,2,3）速度必须严格为零，逐球核对。
func TestCradleElasticMiddleBallsStrictlyZero(t *testing.T) {
	for _, v0 := range []float64{1, 2, 3} {
		w := cradleWorld(wedgePos, v0)
		Step(w, 1.0/60, 1, 1.0, noFriction) // iters=1, e=1
		v := vx(w)
		for i := 1; i <= 3; i++ {
			if v[i] != 0 {
				t.Fatalf("v0=%.0f 球 %d 虚假速度=%v，要求严格为零；全速度=%v", v0, i, v[i], v)
			}
		}
		if math.Abs(v[0]) > 1e-12 {
			t.Fatalf("v0=%.0f 撞击球应停下，实际 v0'=%v", v0, v[0])
		}
		if math.Abs(v[4]-v0) > 1e-12 {
			t.Fatalf("v0=%.0f 最右球应以 %.3f 离开，实际 %v", v0, v0, v[4])
		}
	}
}

// TestCradleDepthOrderIsChain：排序后接触必须按深度降序，即链次序。
func TestCradleDepthOrderIsChain(t *testing.T) {
	w := cradleWorld(wedgePos, 2)
	// 直接复刻 Step 的接触生成与排序，验证次序。
	got := orderedContacts(w)
	wantA := []int{0, 1, 2, 3}
	if len(got) != 4 {
		t.Fatalf("接触数=%d，期望 4", len(got))
	}
	for k, c := range got {
		if c.A != wantA[k] || c.B != wantA[k]+1 {
			t.Fatalf("第 %d 个结算接触=%d-%d，期望 %d-%d", k, c.A, c.B, wantA[k], wantA[k]+1)
		}
	}
}

// TestCradleInelasticConvergesToCommonVelocity：e=0 多轮迭代后五球共速 v0/5，
// 中间三球相对共速的残差应收敛到机器精度量级。
func TestCradleInelasticConvergesToCommonVelocity(t *testing.T) {
	for _, v0 := range []float64{1, 2, 3} {
		w := cradleWorld(wedgePos, v0)
		for it := 0; it < 64; it++ {
			Step(w, 1.0/60, 1, 0.0, noFriction)
		}
		want := v0 / cradleBalls
		res := 0.0
		for i := 1; i <= 3; i++ {
			if r := math.Abs(w.Bodies[i].Vel.X - want); r > res {
				res = r
			}
		}
		if res > 1e-9 {
			t.Fatalf("v0=%.0f 中间三球共速残差=%.2e，全速度=%v", v0, res, vx(w))
		}
	}
}

// TestCradleSingleSweepSpuriousFormula：e=0 单次扫掠的虚假速度解析公式
// v_k = v0/2^(k+1)（k=0..3），v4 = v0/16，三种初速度核对。
func TestCradleSingleSweepSpuriousFormula(t *testing.T) {
	for _, v0 := range []float64{1, 2, 3} {
		w := cradleWorld(wedgePos, v0)
		Step(w, 1.0/60, 1, 0.0, noFriction)
		v := vx(w)
		want := []float64{v0 / 2, v0 / 4, v0 / 8, v0 / 16, v0 / 16}
		for i := range want {
			if math.Abs(v[i]-want[i]) > 1e-12 {
				t.Fatalf("v0=%.0f 球 %d 速度=%v，解析期望 %v，全速度=%v", v0, i, v[i], want[i], v)
			}
		}
	}
}

// reversePos 让穿透深度沿链 01->34 递增（0.03/0.05/0.10/0.20），
// 撞击端接触 34 最深。球 4 从高编号端向左撞，验证写死编号顺序会失效、
// 而深度优先能让冲量从撞击端向外传播。
var reversePos = []float64{0, 1.97, 3.92, 5.82, 7.62}

// TestCradleReverseImpactDepthFirst：弹性右撞时，深度优先必须让最左球
// 以 -v0 离开，中间三球（1,2,3）严格为零；这是旧编号顺序会做错的几何。
func TestCradleReverseImpactDepthFirst(t *testing.T) {
	for _, v0 := range []float64{1, 2, 3} {
		w := &model.World{}
		for i := 0; i < cradleBalls; i++ {
			v := 0.0
			if i == cradleBalls-1 {
				v = -v0
			}
			w.Bodies = append(w.Bodies, model.Body{
				Pos: model.Vec2{X: reversePos[i]}, Vel: model.Vec2{X: v},
				Mass: 1, InvMass: 1, Radius: 1,
			})
		}
		Step(w, 1.0/60, 1, 1.0, noFriction)
		v := vx(w)
		for i := 1; i <= 3; i++ {
			if math.Abs(v[i]) > 1e-12 {
				t.Fatalf("v0=%.0f 右撞：中间球 %d 虚假速度=%v，全速度=%v", v0, i, v[i], v)
			}
		}
		if math.Abs(v[0]+v0) > 1e-12 {
			t.Fatalf("v0=%.0f 右撞：最左球应以 %.3f 离开，实际 %v", v0, -v0, v[0])
		}
		if math.Abs(v[4]) > 1e-12 {
			t.Fatalf("v0=%.0f 右撞：撞击球应停下，实际 v4=%v", v0, v[4])
		}
	}
}
