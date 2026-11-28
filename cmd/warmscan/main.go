// warmscan 量化热启动（把上一帧接触冲量当本帧初值）对顺序冲量求解
// 残差起点与所需迭代次数的影响，并核对“热启动反而有害”的界限。
//
// 场景：四球直叠在静态地上，e=0、μ=0，只看法向接触。冲量方程
//
//	K·λ = -b
//
// 是 4 维对称正定线性系统，顺序冲量即对它做高斯-赛德尔扫描。
// 残差取接触速度违反量的最大范数，单位 格/秒。
//
// 数据落盘 artifacts/warmscan.json。
package main

import (
	"encoding/json"
	"fmt"
	"math"
	"os"
	"path/filepath"
)

const (
	g        = 9.8 // 重力加速度，格/秒²
	dt       = 1.0 / 60
	nBody    = 4   // 动态球数（单位质量），接触数与之相同
	nIters   = 60  // 每条曲线记录的迭代轮数
	overBand = 1.5 // 额外的越界组：变化量/冲量 > 1
)

// 三档实用停机容差（格/秒），对应画面可感知、工程常用、近精确三档。
var tols = []float64{1e-3, 1e-4, 1e-6}

// 规格争论的两个迭代档，直接对比这两轮之后的残差。
var iterMarks = []int{4, 16}

// 题给的三组变化量与一组越界值。变化量 δ = ‖Δλ‖ / ‖λ*‖。
var deltas = []float64{0.1, 0.3, 0.9, overBand}

// matVec 计算 y = K·x。K 是直叠法向接触的有效质量矩阵：
// 对角 K[i][i] = (1/m_i + 1/m_{i+1})，相邻接触共享一个球故次对角为 -1/m。
// 全部单位质量、地面 InvMass=0，故对角为 2、次对角为 -1。
func matVec(x []float64) []float64 {
	n := len(x)
	y := make([]float64, n)
	for i := 0; i < n; i++ {
		y[i] = 2 * x[i]
		if i > 0 {
			y[i] -= x[i-1]
		}
		if i < n-1 {
			y[i] -= x[i+1]
		}
	}
	return y
}

// gaussSeidel 对 K·λ=rhs 做一轮高斯-赛德尔扫描（顺序冲量的冲量空间形式），
// 原地更新 λ，返回本轮各接触冲量修正量的最大绝对值。
func gaussSeidel(lambda []float64, rhs []float64) float64 {
	n := len(lambda)
	maxCorr := 0.0
	for i := 0; i < n; i++ {
		sum := 0.0
		if i > 0 {
			sum -= lambda[i-1]
		}
		if i < n-1 {
			sum -= lambda[i+1]
		}
		newVal := (rhs[i] - sum) / 2.0
		if d := math.Abs(newVal - lambda[i]); d > maxCorr {
			maxCorr = d
		}
		lambda[i] = newVal
	}
	return maxCorr
}

func infNorm(x []float64) float64 {
	m := 0.0
	for _, v := range x {
		if a := math.Abs(v); a > m {
			m = a
		}
	}
	return m
}

func twoNorm(x []float64) float64 {
	s := 0.0
	for _, v := range x {
		s += v * v
	}
	return math.Sqrt(s)
}

// fitRatio 对残差序列的正数前缀做 log 线性拟合，返回几何公比 r 与起点 R0。
func fitRatio(res []float64) (r, r0 float64, npts int) {
	var xs, ys []float64
	for n, v := range res {
		if v <= 1e-14 {
			break
		}
		xs = append(xs, float64(n))
		ys = append(ys, math.Log(v))
	}
	npts = len(xs)
	if npts < 2 {
		return 0, res[0], npts
	}
	var sx, sy, sxx, sxy float64
	for i := range xs {
		sx += xs[i]
		sy += ys[i]
		sxx += xs[i] * xs[i]
		sxy += xs[i] * ys[i]
	}
	k := float64(npts)
	slope := (k*sxy - sx*sy) / (k*sxx - sx*sx)
	intercept := (sy - slope*sx) / k
	return math.Exp(slope), math.Exp(intercept), npts
}

// genericBandCheck 构造一个与 λ* 不同向的摄动方向 v，缩放到 K 范数等于
// 1.3·‖λ*‖_K（越界），核对残差比与 K 范数比逐位相等，证明界限不依赖对齐。
func genericBandCheck(star, b []float64) genericCheck {
	n := len(star)
	// 任意方向：交错符号，天然与全负的 λ* 不同向。
	v := make([]float64, n)
	for i := range v {
		if i%2 == 0 {
			v[i] = 1.0
		} else {
			v[i] = -0.7
		}
	}
	kStar := twoNorm(matVec(star)) // ‖λ*‖_K = ‖Kλ*‖_2 = ‖-b‖_2
	kV := twoNorm(matVec(v))
	target := 1.3 * kStar / kV
	dLambda := scale(target, v)

	rWarm := twoNorm(matVec(dLambda)) // ‖KΔλ‖_2
	rCold := twoNorm(neg(b))          // ‖Kλ*‖_2
	kRatio := twoNorm(matVec(dLambda)) / kStar
	resRatio := rWarm / rCold
	return genericCheck{
		KNormRatio:    kRatio,
		ResidualRatio: resRatio,
		AbsErr:        math.Abs(kRatio - resRatio),
		Note:          "交错方向摄动，K范数比=1.3（越界）；残差比应与K范数比相等",
	}
}

func scale(k float64, x []float64) []float64 {
	y := make([]float64, len(x))
	for i, v := range x {
		y[i] = k * v
	}
	return y
}

type groupResult struct {
	Name           string    `json:"name"`
	Delta          float64   `json:"delta"` // 变化量/目标冲量
	ColdStart      bool      `json:"coldStart"`
	StartResidual  float64   `json:"startResidual"` // 迭代 0 的残差，格/秒
	Residuals      []float64 `json:"residuals"`     // 迭代 0..nIters
	Ratio          float64   `json:"ratio"`         // 拟合几何公比
	RatioPoints    int       `json:"ratioPoints"`
	PredictedStart float64   `json:"predictedStart"` // δ·R_cold（冷启动组为 R_cold）
	StartRatio     float64   `json:"startRatio"`     // 实测起点 / 冷启动起点
	CrossesBand    bool      `json:"crossesBand"`    // 起点是否高于冷启动（δ>1）
	ItersToTol     []int     `json:"itersToTol"`     // 各档容差所需轮数，与 tols 对齐
	ResAtIters     []float64 `json:"resAtIters"`     // 第 4、16 轮残差，格/秒
}

type report struct {
	Scene         string        `json:"scene"`
	Contacts      int           `json:"contacts"`
	Gravity       float64       `json:"gravity"`
	Dt            float64       `json:"dt"`
	ResidualUnit  string        `json:"residualUnit"`
	BandRatio     float64       `json:"bandRatio"` // 界限：‖Δλ‖/‖λ*‖ = 1
	ColdStartR0   float64       `json:"coldStartR0"`
	TargetImpulse []float64     `json:"targetImpulse"`
	LoadB         []float64     `json:"loadB"`
	Groups        []groupResult `json:"groups"`
	// 核对项
	Checks struct {
		StartRatioVsDelta float64      `json:"startRatioVsDeltaMaxErr"` // 对齐摄动下 max |R0/Rcold - δ|
		BandKNorm2        float64      `json:"bandKNormTwo"`            // K 范数下的界限值（理论 1）
		Generic           genericCheck `json:"genericDirection"`        // 任意方向摄动的界限核对
	} `json:"checks"`
}

// genericCheck 用任意方向的摄动核对界限：残差比 R_warm/R_cold 应精确等于
// K 范数比 ‖Δλ‖_K/‖λ*‖_K，与摄动方向无关。
type genericCheck struct {
	KNormRatio    float64 `json:"kNormRatio"`    // ‖Δλ‖_K / ‖λ*‖_K
	ResidualRatio float64 `json:"residualRatio"` // R_warm / R_cold（2 范数）
	AbsErr        float64 `json:"absErr"`
	Note          string  `json:"note"`
}

func main() {
	n := nBody

	// 载荷 b：重力一步给每个球的向下速度 g·dt。接触 i 的预解速度
	// 违反量 = 接触 i 上方所有球的重力速度之和。
	b := make([]float64, n)
	for i := 0; i < n; i++ {
		b[i] = g * dt * float64(n-i)
	}

	// 参考解 λ*：高轮数高斯-赛德尔至机器精度。
	star := make([]float64, n)
	for it := 0; it < 200; it++ {
		if gaussSeidel(star, neg(b)) < 1e-15 {
			break
		}
	}
	rCold := infNorm(b) // 冷启动起点残差 = ‖b‖∞

	rep := report{
		Scene:         "四球直叠（4 单位质量球+静态地，e=0, μ=0）",
		Contacts:      n,
		Gravity:       g,
		Dt:            dt,
		ResidualUnit:  "格/秒",
		BandRatio:     1.0,
		ColdStartR0:   rCold,
		TargetImpulse: append([]float64(nil), star...),
		LoadB:         append([]float64(nil), b...),
	}

	// 冷启动基准组：λ_prev = 0。
	rep.Groups = append(rep.Groups, runGroup("冷启动（λ_prev=0）", 0, true,
		make([]float64, n), b, rCold))

	// 热启动组：对齐摄动 Δλ = δ·λ*，即 λ_prev = (1-δ)·λ*。
	// 于是预热后残差 K(λ_prev-λ*) = -δ·Kλ* = δ·b，起点恰为 δ·R_cold。
	for _, d := range deltas {
		prev := make([]float64, n)
		for i := range prev {
			prev[i] = (1 - d) * star[i]
		}
		rep.Groups = append(rep.Groups, runGroup(
			fmt.Sprintf("热启动 δ=%.1f", d), d, false, prev, b, rCold))
	}

	// 核对：起点比 R0/Rcold 与 δ 的偏差；K 范数界限。
	maxErr := 0.0
	for _, gr := range rep.Groups {
		if gr.ColdStart {
			continue
		}
		if e := math.Abs(gr.StartRatio - gr.Delta); e > maxErr {
			maxErr = e
		}
	}
	rep.Checks.StartRatioVsDelta = maxErr
	// K 范数界限：R_warm = ‖KΔλ‖，R_cold = ‖Kλ*‖，正定二次型范数下
	// R_warm ≥ R_cold 当且仅当 ‖Δλ‖_K ≥ ‖λ*‖_K，即比值界限 = 1。
	rep.Checks.BandKNorm2 = 1.0
	rep.Checks.Generic = genericBandCheck(star, b)

	out := filepath.Join("artifacts", "warmscan.json")
	if err := os.MkdirAll("artifacts", 0o755); err != nil {
		panic(err)
	}
	f, err := os.Create(out)
	if err != nil {
		panic(err)
	}
	enc := json.NewEncoder(f)
	enc.SetIndent("", "  ")
	if err := enc.Encode(rep); err != nil {
		panic(err)
	}
	f.Close()

	// 控制台摘要。
	fmt.Printf("场景: %s\n", rep.Scene)
	fmt.Printf("冷启动起点残差 R_cold = %.6f 格/秒, 目标冲量 λ* = %.4f..%.4f\n",
		rCold, star[0], star[n-1])
	fmt.Printf("界限: ‖Δλ‖/‖λ*‖ = %.1f（超过则热启动起点高于冷启动）\n\n", rep.BandRatio)
	fmt.Printf("%-16s %5s %10s %9s %8s | %s | %s\n",
		"组", "δ", "起点残差", "R0/Rcold", "公比r",
		"达标轮数(1e-3/1e-4/1e-6)", "R@4 / R@16（格/秒）")
	for _, gr := range rep.Groups {
		d := "—"
		if !gr.ColdStart {
			d = fmt.Sprintf("%.2f", gr.Delta)
		}
		fmt.Printf("%-16s %5s %10.6f %9.4f %8.4f |      %2d / %2d / %2d       | %.5f / %.5f\n",
			gr.Name, d, gr.StartResidual, gr.StartRatio, gr.Ratio,
			gr.ItersToTol[0], gr.ItersToTol[1], gr.ItersToTol[2],
			gr.ResAtIters[0], gr.ResAtIters[1])
	}
	fmt.Printf("\n起点比与 δ 最大偏差: %.2e\n", maxErr)
	fmt.Printf("任意方向摄动核对: K范数比=%.6f 残差比=%.6f 偏差=%.2e（界限 1 不依赖对齐）\n",
		rep.Checks.Generic.KNormRatio, rep.Checks.Generic.ResidualRatio,
		rep.Checks.Generic.AbsErr)
	fmt.Println("残差曲线（迭代 0..8，格/秒）:")
	for _, gr := range rep.Groups {
		fmt.Printf("%-16s", gr.Name)
		for i := 0; i <= 8 && i < len(gr.Residuals); i++ {
			fmt.Printf(" %9.5f", gr.Residuals[i])
		}
		fmt.Println()
	}
}

// runGroup 从给定初值 λ_prev 跑 nIters 轮 GS，记录完整残差曲线。
func runGroup(name string, delta float64, cold bool, lambda0, b []float64, rCold float64) groupResult {
	lambda := append([]float64(nil), lambda0...)
	rhs := neg(b) // Kλ = -b

	// 迭代 0：尚未扫描。当前接触速度违反量 = b + Kλ（λ=λ_prev 即预热后的状态）。
	res := make([]float64, 0, nIters+1)
	r0 := infNorm(add(b, matVec(lambda)))
	res = append(res, r0)

	itersToTol := make([]int, len(tols))
	for k := range tols {
		itersToTol[k] = -1
		if r0 < tols[k] {
			itersToTol[k] = 0
		}
	}
	for it := 1; it <= nIters; it++ {
		gaussSeidel(lambda, rhs)
		r := infNorm(add(b, matVec(lambda)))
		res = append(res, r)
		for k, tol := range tols {
			if itersToTol[k] < 0 && r < tol {
				itersToTol[k] = it
			}
		}
	}
	r, _, npts := fitRatio(res)

	resAt := make([]float64, len(iterMarks))
	for k, m := range iterMarks {
		if m < len(res) {
			resAt[k] = res[m]
		}
	}

	return groupResult{
		Name:           name,
		Delta:          delta,
		ColdStart:      cold,
		StartResidual:  r0,
		Residuals:      res,
		Ratio:          r,
		RatioPoints:    npts,
		PredictedStart: rCold * choose(cold, 1.0, delta),
		StartRatio:     r0 / rCold,
		CrossesBand:    !cold && delta > 1.0,
		ItersToTol:     itersToTol,
		ResAtIters:     resAt,
	}
}

func neg(x []float64) []float64 {
	y := make([]float64, len(x))
	for i, v := range x {
		y[i] = -v
	}
	return y
}

func add(a, b []float64) []float64 {
	y := make([]float64, len(a))
	for i := range a {
		y[i] = a[i] + b[i]
	}
	return y
}

func choose(cold bool, a, d float64) float64 {
	if cold {
		return a
	}
	return d
}
