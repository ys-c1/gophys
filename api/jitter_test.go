package api

// 复盘用：接触法线摆动与速度抖动的可复现测量。
// 构型：两球，半径 R=1，动态球在上、横向偏移 b，静态球在原点。
// 三组初始重叠深度 D = 0.01 / 0.05 / 0.10。

import (
	"math"
	"testing"
)

const (
	jR    = 1.0
	jTwoR = 2 * jR
	jG    = 9.8
	jB    = 0.20 // 横向偏移 b
)

// jTheta：中心距 L=2R-D、横向偏移 b 时，法线与竖直方向的夹角。
func jTheta(D, b float64) float64 {
	L := jTwoR - D
	return math.Atan2(b, math.Sqrt(L*L-b*b))
}

// jWorld：动态球在上方（偏移 b）、静态球在原点，初始重叠 D。
// 注意：重力在 NewWorld 时写入 World，Step 的 Options 不参与重力，须在此设定。
func jWorld(t *testing.T, D, b, grav float64) *World {
	t.Helper()
	opt := DefaultOptions()
	opt.GravityY = grav
	w, err := NewWorld(opt)
	if err != nil {
		t.Fatal(err)
	}
	L := jTwoR - D
	w.AddBody(Vec2{X: b, Y: math.Sqrt(L*L - b*b)}, jR, 1)
	w.AddBody(Vec2{X: 0, Y: 0}, jR, -1)
	return w
}

// 引理一：法线方向误差与重叠深度成正比，比例常数 b/L^2。
//   theta(D) - theta(0) = (b/L^2) * D + O(D^2)
func TestNormalErrorProportionalToDepth(t *testing.T) {
	k := jB / (jTwoR * jTwoR) // b/L^2
	t.Logf("常数 k = b/L^2 = %.6f rad/格", k)
	for _, D := range []float64{0.001, 0.01, 0.05, 0.10} {
		dTh := jTheta(D, jB) - jTheta(0, jB)
		ratio := (dTh / D) / k
		t.Logf("D=%.3f  dTheta=%.7f rad  dTheta/D=%.6f  /k=%.4f", D, dTh, dTh/D, ratio)
		if math.Abs(ratio-1) > 0.10 {
			t.Fatalf("D=%.3f: dTheta/D 偏离 b/L^2 超过 10%%（%.3f）", D, ratio)
		}
	}
}

// 引理二：法线方向误差直接转成速度方向抖动。
// 零恢复系数、无摩擦单次撞击后，残余速度 v*sin(theta) 沿切线，
// 其横向分量 v*sin*cos；相对零重叠基线的增量：
//   d vPerp = v * cos(2*theta0) * dTheta = C * D,
//   C = v * cos(2*theta0) * b/L^2   （格/秒 per 格）。
func TestLateralKickConstant(t *testing.T) {
	const v = 0.5
	th0 := jTheta(0, jB)
	C := v * math.Cos(2*th0) * jB / (jTwoR * jTwoR)
	t.Logf("常数 C = v*cos(2theta0)*b/L^2 = %.6f 格/秒 per 格", C)
	for _, D := range []float64{0.01, 0.05, 0.10} {
		w := jWorld(t, D, jB, 0)
		w.Bodies[0].Vel = Vec2{Y: -v}
		opt := DefaultOptions()
		opt.GravityY = 0
		opt.Friction = 0
		Step(w, opt, 1.0/60)
		base := v * math.Sin(th0) * math.Cos(th0)
		dv := w.Bodies[0].Vel.X - base
		ratio := (dv / D) / C
		t.Logf("D=%.3f  dvPerp=%.7f  dvPerp/D=%.6f  /C=%.4f", D, dv, dv/D, ratio)
		if math.Abs(ratio-1) > 0.10 {
			t.Fatalf("D=%.3f: 横向抖动/深度偏离 C 超过 10%%（%.3f）", D, ratio)
		}
	}
}

// 根因：位置修正在迭代循环内、用同一份陈旧 Depth。
// 两个等质量球，一步后残余间隙 = (iters/2 - 1) * D。
func TestPositionCorrectionOvershoot(t *testing.T) {
	for _, iters := range []int{2, 4, 8, 16} {
		want := float64(iters)/2 - 1
		for _, D := range []float64{0.01, 0.05, 0.10} {
			w := jWorld(t, D, jB, 0)
			opt := DefaultOptions()
			opt.GravityY = 0
			opt.Iterations = iters
			Step(w, opt, 1.0/60)
			gap := w.Bodies[0].Pos.Sub(w.Bodies[1].Pos).Len() - jTwoR
			t.Logf("iters=%2d D=%.2f  残余间隙/D=%+.3f", iters, D, gap/D)
			if math.Abs(gap/D-want) > 1e-9 {
				t.Fatalf("iters=%d D=%.2f: 残余间隙/D=%.6f，期望 %.6f", iters, D, gap/D, want)
			}
		}
	}
}

// 十帧均方根速度抖动（格/秒）。对比几何常数 C 与实测值。
func TestJitterAcrossDepths(t *testing.T) {
	const v = 0.5
	th0 := jTheta(0, jB)
	C := v * math.Cos(2*th0) * jB / (jTwoR * jTwoR)
	t.Logf("几何常数 C=%.6f 格/秒 per 格", C)

	opt := DefaultOptions()
	opt.GravityY = -jG
	opt.Friction = 0.3
	t.Logf("实测：重力 -9.8、摩擦 0.3、iters=8，十帧均方根速度抖动")
	t.Logf("%6s %12s %12s %14s", "D", "J(格/秒)", "J/D", "(J/D)/C")
	for _, D := range []float64{0.01, 0.05, 0.10} {
		w := jWorld(t, D, jB, -jG)
		var sp []float64
		for i := 0; i < 10; i++ {
			Step(w, opt, 1.0/60)
			sp = append(sp, w.Bodies[0].Vel.Len())
		}
		var m float64
		for _, x := range sp {
			m += x
		}
		m /= 10
		var q float64
		for _, x := range sp {
			q += (x - m) * (x - m)
		}
		J := math.Sqrt(q / 10)
		t.Logf("%6.3f %12.5f %12.4f %14.1f", D, J, J/D, (J/D)/C)
	}
	t.Log("实测 J/D 远大于 C 且随 D 减小而增大：主因是位置修正过冲（见 TestPositionCorrectionOvershoot）。")
}
