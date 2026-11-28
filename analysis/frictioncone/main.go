// 摩擦锥多边形近似的数值实验。
//
// 仓库自带引擎是二维的（internal/solver 只有一个切向轴，库仑限幅
// |jt|<=mu*jn 与圆摩擦锥严格一致，方向误差恒为零）。会上讨论的“方形摩擦锥”
// 是它推广到三维接触（两个切向分量）后的情形：把切平面上的摩擦许可圆
// ||pt||<=mu*N 用外接正 n 边形代替，n=4 即方形近似。本程序在切平面上复现
// 该近似并测量方向偏差、等效摩擦系数与滑移过程。
package main

import (
	"encoding/json"
	"math"
	"os"
	"strconv"
)

const deg = 180.0 / math.Pi

// wrapToVertex 返回方位角 θ 到最近多边形顶点的角距，取值 [0, π/n]。
// 顶点方位取 k·2π/n，边中点在 (2k+1)·π/n：方形顶点落在坐标轴上，
// 边中点在 45° 对角线，顶点与边中点角色互换不影响“角上取极值”的结论。
func wrapToVertex(theta, n float64) float64 {
	a := 2 * math.Pi / n
	r := math.Mod(theta, a)
	if r < 0 {
		r += a
	}
	if r <= a/2 {
		return r
	}
	return a - r
}

// polyRadius 给出方位 θ 处外接多边形的边界半径（许可摩擦冲量上限）。
func polyRadius(theta, muN, n float64) float64 {
	return muN / math.Cos(wrapToVertex(theta, n))
}

// clampCone 把切向冲量 p 投影回圆形摩擦锥（精确库仑）。
func clampCone(px, py, muN float64) (qx, qy float64) {
	r := math.Hypot(px, py)
	if r <= muN || r == 0 {
		return px, py
	}
	return px * muN / r, py * muN / r
}

// clampPoly 把切向冲量 p 沿径向投影回外接正 n 边形摩擦锥。
// 径向投影保持方位角不变，只裁大小——顺序冲量求解器的标准做法。
func clampPoly(px, py, muN, n float64) (qx, qy float64) {
	r := math.Hypot(px, py)
	if r == 0 {
		return 0, 0
	}
	bound := polyRadius(math.Atan2(py, px), muN, n)
	if r <= bound {
		return px, py
	}
	k := bound / r
	return px * k, py * k
}

// angleBetween3D 测量两个三维向量的夹角（度），用于实测合力方向偏差。
func angleBetween3D(ax, ay, az, bx, by, bz float64) float64 {
	cx := ay*bz - az*by
	cy := az*bx - ax*bz
	cz := ax*by - ay*bx
	cross := math.Hypot(math.Hypot(cx, cy), cz)
	dot := ax*bx + ay*by + bz*bz
	return math.Atan2(cross, dot) * deg
}

type azimuthPoint struct {
	ThetaDeg   float64 `json:"theta_deg"`
	MuEffRatio float64 `json:"mueff_ratio"` // μeff(θ)/μ = 1/cos δ
	TiltDeg    float64 `json:"tilt_deg"`    // 该方位上的合力倾角偏差
}

type groupResult struct {
	N              int            `json:"n"`
	AlphaDeg       float64        `json:"alpha_deg"`        // 半中心角 π/n
	CornerThetaDeg float64        `json:"corner_theta_deg"` // 最近顶点的方位（4 边形时为 45°）
	MuEffCorner    float64        `json:"mueff_corner"`     // 角上的等效摩擦系数
	RelBiasPct     float64        `json:"rel_bias_pct"`     // (μeff-μ)/μ，百分比
	TiltDeg        float64        `json:"tilt_deg"`         // 实测合力方向偏差角（一个数）
	ArcMaxThetaDeg float64        `json:"scan_argmax_deg"`  // 扫描得到的极值方位
	AzimuthSweep   []azimuthPoint `json:"azimuth_sweep"`
	SlipAzimuthDeg []float64      `json:"slip_azimuth_deg"` // 滑移过程中实测方位
	StopDistance   float64        `json:"stop_distance"`    // 实测停止距离
}

type boundResult struct {
	N              int       `json:"n"`
	ToleranceDeg   float64   `json:"tolerance_deg"`
	PeakDeg        float64   `json:"peak_deg"`  // ε(μ) 的理论峰值
	Roots          []float64 `json:"roots"`     // ε=Δ 的全部正根
	LowRoot        float64   `json:"low_root"`  // 低摩擦侧上界 μ1
	HighRoot       float64   `json:"high_root"` // 高摩擦侧根 μ2（若有）
	Binds          bool      `json:"binds"`     // 该容差是否对 μ 构成约束
	UsableInterval string    `json:"usable_interval"`
}

type report struct {
	Mu             float64       `json:"mu"`
	Groups         []groupResult `json:"groups"`
	CircleTiltDeg  float64       `json:"circle_tilt_deg"`
	CircleStopDist float64       `json:"circle_stop_distance"`
	Bounds         []boundResult `json:"bounds"`
}

// extremumScan 在一个扇形 [0, 2π/n) 内细扫，返回极值方位与曲线。
func extremumScan(n int, mu float64) (float64, []azimuthPoint) {
	nn := float64(n)
	muN := mu // 取法向载荷 N=1
	pts := make([]azimuthPoint, 0, 91)
	maxR, maxTheta := 0.0, 0.0
	steps := 200
	for k := 0; k <= steps; k++ {
		theta := float64(k) / float64(steps) * 2 * math.Pi / nn
		r := polyRadius(theta, muN, nn)
		ratio := r / muN
		if ratio > maxR {
			maxR, maxTheta = ratio, theta
		}
		// 合力 (pt, N) 相对真实锥母线的倾角，逐方位实测
		tilt := math.Atan(r) - math.Atan(muN) // N=1
		pts = append(pts, azimuthPoint{theta * deg, ratio, tilt * deg})
	}
	return maxTheta * deg, pts
}

// slideSim 用顺序冲量风格的小步积分模拟方块沿 corner 方位滑动至停止。
// 法向载荷 N 恒定，m=1，径向投影保持方位，观察停止距离与滑移方位。
// 每步施加该方位多边形允许的摩擦上限 muN/cos δ（饱和滑动），
// 这正是外接多边形锥相对库仑圆“多给摩擦”的体现。
func slideSim(n int, mu float64) (azimuths []float64, stopDist float64) {
	nn := float64(n)
	muN := mu
	theta := math.Pi / nn // 顶点方位（方形即 45°）
	vx, vy := math.Cos(theta), math.Sin(theta)
	const dt = 1e-4
	dist := 0.0
	for step := 0; step < 200000; step++ {
		speed := math.Hypot(vx, vy)
		if speed < 1e-12 {
			break
		}
		// 该方位多边形边界给出的最大摩擦冲量
		cap := polyRadius(theta, muN, nn)
		imp := math.Min(cap*dt, speed) // 末步只抵消剩余速度，避免反向
		vx -= imp * vx / speed
		vy -= imp * vy / speed
		dist += speed * dt // 用步初速度积分位移
		if step%400 == 0 {
			azimuths = append(azimuths, math.Atan2(vy, vx)*deg)
		}
	}
	return azimuths, dist
}

// measureGroup 在顶点方位构造饱和接触，实测多边形合力与圆锥合力的夹角。
func measureGroup(n int, mu float64) groupResult {
	nn := float64(n)
	alpha := math.Pi / nn
	muN := mu
	theta := alpha // 顶点方位
	ex, ey := math.Cos(theta), math.Sin(theta)

	// 需求冲量取边界外 1.5 倍，保证两边都饱和
	need := 1.5 * polyRadius(theta, muN, nn)
	px, py := need*ex, need*ey

	pcx, pcy := clampCone(px, py, muN)
	ppx, ppy := clampPoly(px, py, muN, nn)

	// 三维接触合力 f=(切向两分量, 法向 N)，N=1
	tilt := angleBetween3D(ppx, ppy, 1, pcx, pcy, 1)

	argmax, sweep := extremumScan(n, mu)
	az, stop := slideSim(n, mu)

	muEff := polyRadius(theta, muN, nn) // N=1
	return groupResult{
		N:              n,
		AlphaDeg:       alpha * deg,
		CornerThetaDeg: theta * deg,
		MuEffCorner:    muEff,
		RelBiasPct:     (muEff/mu - 1) * 100,
		TiltDeg:        tilt,
		ArcMaxThetaDeg: argmax,
		AzimuthSweep:   sweep,
		SlipAzimuthDeg: az,
		StopDistance:   stop,
	}
}

// epsilonMax 闭合式：角上的合力倾角偏差 ε_max(n,μ)，度。
func epsilonMax(n int, mu float64) float64 {
	c := math.Cos(math.Pi / float64(n))
	return math.Atan(mu/c) - math.Atan(mu)
}

// invertBound 数值反解 ε_max(n,μ)=Δ，返回全部正根。
func invertBound(n int, tolDeg float64) boundResult {
	nn := float64(n)
	c := math.Cos(math.Pi / nn)
	peak := math.Atan(1/math.Sqrt(c)) - math.Atan(math.Sqrt(c)) // μ=√c 处峰值，弧度
	res := boundResult{N: n, ToleranceDeg: tolDeg, PeakDeg: peak * deg}
	tol := tolDeg / deg

	roots := []float64{}
	const hi = 20.0
	const step = 1e-4
	prev := epsilonMax(n, 0.0) - tol
	for k := 1; float64(k)*step <= hi; k++ {
		mu := float64(k) * step
		cur := epsilonMax(n, mu) - tol
		if prev == 0 {
			roots = append(roots, mu-step)
		} else if (prev < 0 && cur > 0) || (prev > 0 && cur < 0) {
			// 线性插值求根
			m0 := mu - step
			roots = append(roots, m0-step*prev/(cur-prev))
		}
		prev = cur
	}
	res.Roots = roots
	res.Binds = len(roots) > 0
	if len(roots) >= 1 {
		res.LowRoot = roots[0]
		res.UsableInterval = "0 ≤ μ ≤ " + fnum(roots[0])
	}
	if len(roots) >= 2 {
		res.HighRoot = roots[1]
		res.UsableInterval += "（另有高摩擦根 " + fnum(roots[1]) + "，其间为越界带）"
	}
	if !res.Binds {
		res.UsableInterval = "μ ≥ 0 全部满足，无上界（峰值 " + fnum(peak*deg) + "° < " + fnum(tolDeg) + "°）"
	}
	return res
}

func fnum(x float64) string {
	return strconv.FormatFloat(x, 'f', 4, 64)
}

func main() {
	const mu = 0.3 // 引擎默认摩擦系数（api.DefaultOptions）
	rep := report{Mu: mu}

	for _, n := range []int{4, 8, 16} {
		rep.Groups = append(rep.Groups, measureGroup(n, mu))
	}

	// 精确圆锥对照组：n→∞
	rep.CircleTiltDeg = 0.0
	_, rep.CircleStopDist = slideSimCircle(mu)

	for _, n := range []int{4, 8, 16} {
		for _, tol := range []float64{2, 5} {
			rep.Bounds = append(rep.Bounds, invertBound(n, tol))
		}
	}

	enc := json.NewEncoder(os.Stdout)
	enc.SetIndent("", "  ")
	if err := enc.Encode(rep); err != nil {
		panic(err)
	}
}

// slideSimCircle 精确圆锥下的滑移停止距离，作为对照基准。
func slideSimCircle(mu float64) (azimuths []float64, stopDist float64) {
	muN := mu
	theta := math.Pi / 4
	vx, vy := math.Cos(theta), math.Sin(theta)
	const dt = 1e-4
	dist := 0.0
	for step := 0; step < 200000; step++ {
		speed := math.Hypot(vx, vy)
		if speed < 1e-12 {
			break
		}
		imp := math.Min(muN*dt, speed) // 库仑圆满限
		vx -= imp * vx / speed
		vy -= imp * vy / speed
		dist += speed * dt
		if step%400 == 0 {
			azimuths = append(azimuths, math.Atan2(vy, vx)*deg)
		}
	}
	return azimuths, dist
}
