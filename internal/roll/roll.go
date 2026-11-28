// Package roll 研究水平面上球的滑移-滚动停止距离。
//
// 模型：圆柱（二维圆盘的厚度极限），I = (1/2) m R^2，放在水平面上。
// 滑移时按动摩擦减速，减速度 a_k = μ_k g，不随速度变；
// 纯滚时按滚动阻力矩 τ = μ_r m g R 减速，由能量耗散可得等效减速度
// a_r = μ_r g / (1 + I/(m R^2)) = (2/3) μ_r g，同样不随速度变。
// 两种减速度都是常数，停止距离因此按运动所处区间分段。
package roll

import "math"

// inertiaRatio 是 I/(m R^2)，圆柱取 1/2。
const inertiaRatio = 0.5

// Params 是一次停止实验的参数。
type Params struct {
	MuK      float64 // 动摩擦系数（滑移阶段）
	MuR      float64 // 滚动阻力系数（纯滚阶段）
	G        float64 // 重力加速度，取正
	R        float64 // 球半径（格）
	LockSpin bool    // 锁定角速度为零：全程滑移，对应无转动自由度的引擎
}

// Result 是一次停止实验的结果。
type Result struct {
	Distance float64 // 停止距离（格）
	Time     float64 // 停止用时（秒）
	Rolled   bool    // 是否进入过纯滚阶段
}

// SlipDecel 返回滑移阶段的减速度。
func SlipDecel(muK, g float64) float64 { return muK * g }

// RollDecel 返回纯滚阶段的等效减速度 μ_r g / (1 + I/(mR^2))。
func RollDecel(muR, g float64) float64 { return muR * g / (1 + inertiaRatio) }

// StopDistanceSlip 是全程滑移假设下的停止距离 v0^2/(2 μ_k g)。
func StopDistanceSlip(v0, muK, g float64) float64 {
	return v0 * v0 / (2 * SlipDecel(muK, g))
}

// StopDistanceRoll 是先滚后停假设下的停止距离 v0^2/(2 a_r)。
func StopDistanceRoll(v0, muR, g float64) float64 {
	return v0 * v0 / (2 * RollDecel(muR, g))
}

// StopDistanceMixed 是无初旋自由球（先滑后滚）的停止距离：
// 偶合点 v1 = v0/(1+I/(mR^2)) = (2/3) v0，
// D = (v0^2-v1^2)/(2 μ_k g) + v1^2/(2 a_r)。
func StopDistanceMixed(v0, muK, muR, g float64) float64 {
	v1 := v0 / (1 + inertiaRatio)
	return (v0*v0-v1*v1)/(2*SlipDecel(muK, g)) + v1*v1/(2*RollDecel(muR, g))
}

// SolveMuSlip 反解全程滑移分支：D = v0^2/(2 μ g) 的唯一解。
func SolveMuSlip(v0, dist, g float64) float64 {
	return v0 * v0 / (2 * g * dist)
}

// SolveMuRoll 反解先滚后停分支：D = v0^2/(2 a_r) 的唯一解，
// 即 μ = (1+I/(mR^2)) v0^2/(2 g D)，圆柱为 3 v0^2/(4 g D)。
func SolveMuRoll(v0, dist, g float64) float64 {
	return (1 + inertiaRatio) * v0 * v0 / (2 * g * dist)
}

// Simulate 用半隐式欧拉积分滑移-滚动过程，返回停止距离。
// v0 为初速度（格/秒），omega0 为初角速度（弧度/秒），dt 为时间步。
func Simulate(v0, omega0 float64, p Params, dt float64) Result {
	if p.LockSpin {
		omega0 = 0
	}
	var x, t float64
	v, w := v0, omega0
	rolled := false
	const slipEps = 1e-9
	for v > 0 && t < 1e6 {
		slip := v - w*p.R
		if p.LockSpin || math.Abs(slip) > slipEps {
			// 滑移：动摩擦减速平动，同时把角速度推向纯滚。
			sgn := 1.0
			if slip < 0 {
				sgn = -1
			}
			v -= sgn * SlipDecel(p.MuK, p.G) * dt
			if !p.LockSpin {
				alpha := p.MuK * p.G / (inertiaRatio * p.R) // τ/I = μ m g R / I
				w += sgn * alpha * dt
				if (v-w*p.R)*slip <= 0 { // 滑移量过零，进入纯滚
					w = v / p.R
				}
			}
		} else {
			// 纯滚：滚动阻力等效减速，保持 v = ωR。
			rolled = true
			a := RollDecel(p.MuR, p.G)
			v -= a * dt
			w = v / p.R
		}
		if v < 0 {
			v = 0
		}
		x += v * dt
		t += dt
	}
	return Result{Distance: x, Time: t, Rolled: rolled}
}
