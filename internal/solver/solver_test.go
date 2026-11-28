package solver

import (
	"math"
	"testing"

	"gophys/internal/model"
)

// setupBelt 构造压在静态传送带上的质量块：大圆盘圆心在块正下方 r+R 处，
// 块初始下沉 eps 形成微小重叠，保证首帧就能检测到接触（相切 depth=0 会被排除）。
func setupBelt(r, R, mass, grav, vb float64) *model.World {
	const eps = 1e-4
	w := &model.World{Gravity: model.Vec2{Y: -grav}}
	w.Bodies = append(w.Bodies,
		model.Body{Pos: model.Vec2{X: 0, Y: r - eps}, Mass: mass, InvMass: 1 / mass, Radius: r},
		model.Body{Pos: model.Vec2{X: 0, Y: r - (r + R)}, Vel: model.Vec2{X: vb}, Static: true, Radius: R},
	)
	return w
}

// TestStaticFrictionActs 在法向无闭合速度的静接触上，摩擦仍必须施加：
// 传送带拖动静止块，块应被加速，而不是原地不动（回归早期 vn>0 提前返回的 bug）。
func TestStaticFrictionActs(t *testing.T) {
	w := setupBelt(0.5, 2000, 1, 2, 0.1)
	Step(w, 1.0/60, 8, 0, 0.3)
	if w.Bodies[0].Vel.X <= 0 {
		t.Fatalf("静摩擦未拖动质量块: vx=%v", w.Bodies[0].Vel.X)
	}
}

// TestTangentialMotionSurvives 块沿切向运动后，位置积分必须保留切向位移，
// 不能被帧末位置修正抵消（回归位置修正重复施加/陈旧法线吞位移的 bug）。
func TestTangentialMotionSurvives(t *testing.T) {
	w := setupBelt(0.5, 2000, 1, 2, 0)
	w.Bodies[0].Vel.X = 0.1
	for n := 0; n < 30; n++ {
		Step(w, 1.0/60, 8, 0, 0.0) // 零摩擦，切向只受位置积分影响
	}
	if math.Abs(w.Bodies[0].Pos.X) < 0.04 {
		t.Fatalf("切向位移被位置修正吞掉: x=%v", w.Bodies[0].Pos.X)
	}
}

// TestCurveFrictionNegativeSlope 摩擦系数按切向速度取负斜率曲线时，
// 求解器应逐接触调用曲线，而不是退回常数摩擦。
func TestCurveFrictionNegativeSlope(t *testing.T) {
	w := setupBelt(0.5, 2000, 1, 2, 0.1)
	called := false
	mu := func(vt float64) float64 {
		called = true
		return math.Max(0.1, 0.3-0.5*math.Abs(vt))
	}
	StepCurve(w, 1.0/60, 8, 0, 0.3, mu)
	if !called {
		t.Fatal("速度相关摩擦曲线未被调用")
	}
	// 初始块静止、带速 0.1：曲线在 |u|=0.1 处应给出 0.25，区别于常数 0.3。
	// 这里只验证调用通路与数值有限性。
	if math.IsNaN(w.Bodies[0].Vel.X) {
		t.Fatal("曲线摩擦产生 NaN")
	}
}
