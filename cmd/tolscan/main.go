// tolscan 扫描求解容差，量画面差（灰度级），拟合残差公比，
// 找出画面差低于一档灰度的容差档。
package main

import (
	"encoding/json"
	"fmt"
	"math"
	"os"

	"gophys/internal/model"
	"gophys/internal/solver"
)

const (
	dt    = 1.0 / 60
	steps = 240
	// 扫描允许的最大迭代轮数。引擎 api 默认上限 64 会截断 1e-6 档
	// （G2 达标需约 81 轮），这里放宽，让每档真正达到自己的容差。
	maxIters = 512
	refTol   = 1e-12 // 参考解的容差，视为收敛
	refIters = 512   // 参考解的迭代上限，保证真正收敛

	camX0, camX1 = -8.0, 8.0
	camY0, camY1 = -3.0, 13.0
	frameN       = 256 // 帧边长（像素）
	ss           = 4   // 超采样倍数

	shadeBG      = 0.0
	shadeStatic  = 80.0
	shadeDynamic = 200.0
)

// 容差档：千分之一到百万分之一。
var tols = []float64{1e-3, 1e-4, 1e-5, 1e-6}

type bodySpec struct {
	x, y   float64
	radius float64
	mass   float64 // 负值表示静态
}

type scene struct {
	name        string
	restitution float64
	friction    float64
	gravity     float64
	bodies      []bodySpec
}

func scenes() []scene {
	ground := bodySpec{0, -40, 40, -1} // 大静态圆当平地，顶面 y=0
	return []scene{
		{
			name: "G1 单球静息", restitution: 0, friction: 0.3, gravity: -9.8,
			bodies: []bodySpec{{0, 2.5, 1, 1}, ground},
		},
		{
			name: "G2 四球直叠", restitution: 0, friction: 0.3, gravity: -9.8,
			bodies: []bodySpec{
				{0, 1.0, 1, 1}, {0, 3.02, 1, 1}, {0, 5.04, 1, 1}, {0, 7.06, 1, 1}, ground,
			},
		},
		{
			name: "G3 弹性叠球", restitution: 0.5, friction: 0.3, gravity: -9.8,
			bodies: []bodySpec{
				{0, 1.0, 1, 1}, {0, 3.02, 1, 1}, {0, 5.04, 1, 1}, {0, 7.06, 1, 1}, ground,
			},
		},
		{
			name: "G4 摩擦斜堆", restitution: 0, friction: 0.8, gravity: -9.8,
			bodies: []bodySpec{
				{-2.05, 1.0, 1, 1}, {0, 1.0, 1, 1}, {2.05, 1.0, 1, 1},
				{-1.03, 2.85, 1, 1}, {1.03, 2.85, 1, 1},
				{0, 4.7, 1, 1},
				ground,
			},
		},
	}
}

func build(s scene) *model.World {
	w := &model.World{Gravity: model.Vec2{Y: s.gravity}}
	for _, b := range s.bodies {
		body := model.Body{Pos: model.Vec2{X: b.x, Y: b.y}, Radius: b.radius, Mass: b.mass}
		if b.mass <= 0 {
			body.Static = true
		} else {
			body.InvMass = 1 / b.mass
		}
		w.Bodies = append(w.Bodies, body)
	}
	return w
}

// render 把世界光栅化成灰度帧，超采样抗锯齿，灰度 0..255。
func render(w *model.World) []float64 {
	px := make([]float64, frameN*frameN)
	inv := 1.0 / float64(ss*ss)
	for j := 0; j < frameN; j++ {
		for i := 0; i < frameN; i++ {
			acc := 0.0
			for sj := 0; sj < ss; sj++ {
				for si := 0; si < ss; si++ {
					fx := (float64(i) + (float64(si)+0.5)/ss) / frameN
					fy := (float64(j) + (float64(sj)+0.5)/ss) / frameN
					x := camX0 + fx*(camX1-camX0)
					y := camY1 - fy*(camY1-camY0)
					shade := shadeBG
					for k := range w.Bodies {
						b := &w.Bodies[k]
						dx, dy := x-b.Pos.X, y-b.Pos.Y
						if dx*dx+dy*dy <= b.Radius*b.Radius {
							if b.Static {
								shade = shadeStatic
							} else {
								shade = shadeDynamic
							}
						}
					}
					acc += shade
				}
			}
			px[j*frameN+i] = acc * inv
		}
	}
	return px
}

// grayDiff 返回两帧的平均与最大绝对灰度差，单位是灰度级（0..255）。
func grayDiff(a, b []float64) (mean, max float64) {
	sum := 0.0
	for i := range a {
		d := math.Abs(a[i] - b[i])
		sum += d
		if d > max {
			max = d
		}
	}
	return sum / float64(len(a)), max
}

// fitRatio 对残差序列的正数前缀做 log 线性拟合，返回公比 r 与首项 R0。
func fitRatio(res []float64) (r, r0 float64, npts int) {
	var xs, ys []float64
	for n, v := range res {
		if v <= 1e-12 {
			break
		}
		xs = append(xs, float64(n+1))
		ys = append(ys, math.Log(v))
	}
	npts = len(xs)
	if npts < 2 {
		return 0, 0, npts
	}
	var sx, sy, sxx, sxy float64
	for i := range xs {
		sx += xs[i]
		sy += ys[i]
		sxx += xs[i] * xs[i]
		sxy += xs[i] * ys[i]
	}
	n := float64(npts)
	slope := (n*sxy - sx*sy) / (n*sxx - sx*sx)
	intercept := (sy - slope*sx) / n
	return math.Exp(slope), math.Exp(intercept), npts
}

type tolRow struct {
	Tol      float64 `json:"tol"`
	ItersAvg float64 `json:"iters_avg"`
	MeanGray float64 `json:"mean_gray"`
	MaxGray  float64 `json:"max_gray"`
}

type groupReport struct {
	Name         string   `json:"name"`
	Ratio        float64  `json:"ratio"`         // 残差公比 r
	R0           float64  `json:"r0"`            // 残差首项
	TracePts     int      `json:"trace_pts"`     // 拟合用的残差点数
	ItersPerDec  float64  `json:"iters_per_dec"` // ln10/ln(1/r)，每收紧十倍要多花的迭代
	RefItersAvg  float64  `json:"ref_iters_avg"` // 参考解（tol=1e-9）的平均迭代
	Rows         []tolRow `json:"rows"`
	Kappa        float64  `json:"kappa"`          // 由 1e-3 档估的画面差灵敏度 D/ε
	LogSlope     float64  `json:"log_slope"`      // log D 对 log ε 的拟合斜率
	PredTier     float64  `json:"pred_tier"`      // 模型预测的画面差<1灰度级的最松容差档，0 表示扫描范围内达不到
	MeasTier     float64  `json:"meas_tier"`      // 实测的最松容差档，0 表示达不到
	PredTierGray float64  `json:"pred_tier_gray"` // 预测档下的实测灰度差
}

// positive 数残差序列里大于 1e-12 的项数。
func positive(res []float64) int {
	n := 0
	for _, v := range res {
		if v > 1e-12 {
			n++
		}
	}
	return n
}

func runScene(s scene) groupReport {
	// 参考运行：容差 1e-9 视为收敛，同时全程采集残差序列，
	// 保留正数项最多的一条用于拟合公比。
	ref := build(s)
	var bestTrace []float64
	refUsed := 0
	for i := 0; i < steps; i++ {
		_, used, trace := solver.StepTrace(ref, dt, refIters, s.restitution, s.friction, refTol)
		refUsed += used
		if positive(trace) > positive(bestTrace) {
			bestTrace = trace
		}
	}
	refFrame := render(ref)
	r, r0, npts := fitRatio(bestTrace)

	rep := groupReport{
		Name:        s.name,
		Ratio:       r,
		R0:          r0,
		TracePts:    npts,
		RefItersAvg: float64(refUsed) / steps,
	}
	if r > 0 && r < 1 {
		rep.ItersPerDec = math.Log(10) / math.Log(1/r)
	}

	for _, tol := range tols {
		w := build(s)
		used := 0
		for i := 0; i < steps; i++ {
			_, u := solver.StepTol(w, dt, maxIters, s.restitution, s.friction, tol)
			used += u
		}
		mean, mx := grayDiff(render(w), refFrame)
		rep.Rows = append(rep.Rows, tolRow{
			Tol:      tol,
			ItersAvg: float64(used) / steps,
			MeanGray: mean,
			MaxGray:  mx,
		})
	}

	// 灵敏度 κ：用最松档实测画面差估出，D(ε) ≈ κ·ε。
	// 画面差取全帧最大像素灰度差（任何像素不差过一档才算看不出），
	// 平均灰度差只作参考。
	d0 := rep.Rows[0].MaxGray
	if d0 > 0 {
		rep.Kappa = d0 / tols[0]
	}
	// log D ~ log ε 的斜率，验证对数下降。
	{
		var xs, ys []float64
		for _, row := range rep.Rows {
			if row.MaxGray > 0 {
				xs = append(xs, math.Log(row.Tol))
				ys = append(ys, math.Log(row.MaxGray))
			}
		}
		if len(xs) >= 2 {
			var sx, sy, sxx, sxy float64
			for i := range xs {
				sx += xs[i]
				sy += ys[i]
				sxx += xs[i] * xs[i]
				sxy += xs[i] * ys[i]
			}
			n := float64(len(xs))
			rep.LogSlope = (n*sxy - sx*sy) / (n*sxx - sx*sx)
		}
	}
	// 阈值档：画面差首次低于一档灰度的最松容差；预测用 κ·ε，实测用扫描值。
	tierOf := func(dOf func(tolRow) float64, usePred bool) float64 {
		for i, tol := range tols {
			d := rep.Kappa * tol
			if !usePred {
				d = dOf(rep.Rows[i])
			}
			if d < 1 {
				return tol
			}
		}
		return 0
	}
	rep.PredTier = tierOf(nil, true)
	rep.MeasTier = tierOf(func(r tolRow) float64 { return r.MaxGray }, false)
	if rep.PredTier > 0 {
		for _, row := range rep.Rows {
			if row.Tol == rep.PredTier {
				rep.PredTierGray = row.MeanGray
			}
		}
	}
	return rep
}

func main() {
	var reports []groupReport
	for _, s := range scenes() {
		rep := runScene(s)
		reports = append(reports, rep)
		fmt.Printf("== %s ==  公比 r=%.4f  R0=%.4g  拟合点=%d  每十倍迭代+%.2f  参考解平均迭代=%.2f\n",
			rep.Name, rep.Ratio, rep.R0, rep.TracePts, rep.ItersPerDec, rep.RefItersAvg)
		fmt.Println("  容差        平均迭代    平均灰度差    最大灰度差")
		for _, row := range rep.Rows {
			fmt.Printf("  %.0e      %6.2f      %10.4g      %10.4g\n",
				row.Tol, row.ItersAvg, row.MeanGray, row.MaxGray)
		}
		fmt.Printf("  κ=%.4g  log斜率=%.3f  预测阈值档=%.0e  实测阈值档=%.0e  预测档实测灰度差=%.4g\n\n",
			rep.Kappa, rep.LogSlope, rep.PredTier, rep.MeasTier, rep.PredTierGray)
	}
	data, err := json.MarshalIndent(reports, "", "  ")
	if err != nil {
		fmt.Fprintln(os.Stderr, "json failed:", err)
		os.Exit(1)
	}
	if err := os.WriteFile("artifacts/tolscan.json", data, 0o644); err != nil {
		fmt.Fprintln(os.Stderr, "write failed:", err)
		os.Exit(1)
	}
	fmt.Println("已写 artifacts/tolscan.json")
}
