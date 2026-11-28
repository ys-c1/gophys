// flipenergy 分析重力方向翻转时的总能量跳变、势能基准修正与残差递推。
//
// 单位约定：质量 m、格 cell、步 step；g 的单位为 cell/step^2，
// 能量以 m·cell^2/step^2 计（即“格平方乘质量”，取 dt=1 时数值同量纲）。
// 引擎为辛欧拉：v += g·dt，p += v·dt。
//
// 两套修正账本（朴素账本均为 E_naive = ½m v² - m g(t)·p）：
//
//	离散边界账本 C_d：在引擎实际施拍位置 p(n_k) 修正 mΔg_k·p(n_k)。
//	  → 修正后每步增量恒为 -½m g²dt²，翻转本身零残差（代数恒等，作对照）。
//	事件时刻账本 C_τ：在真实翻转时刻位置 p*(τ_k) 修正 mΔg_k·p*(τ_k)，
//	  与引擎基准突变位置 p(n_k) 不一致，残差 r_k = mΔg_k·[p*(τ_k)-p(n_k)]，
//	  位置误差 δp_k 携带此前全部翻转的历史，残差按翻转次序递推。
package main

import (
	"flag"
	"fmt"
	"math"
	"os"
	"sort"

	"gophys/api"
)

type vec = api.Vec2

type event struct {
	t   float64
	rot float64 // 90 或 180（度）
	dir int     // 90 度时 +1 逆时针 / -1 顺时针
}

func rotate(g vec, deg float64, dir int) vec {
	switch deg {
	case 180:
		return vec{X: -g.X, Y: -g.Y}
	case 90:
		if dir >= 0 {
			return vec{X: -g.Y, Y: g.X}
		}
		return vec{X: g.Y, Y: -g.X}
	default:
		panic(fmt.Sprintf("不支持的翻转角: %v", deg))
	}
}

// exactWalker 分段恒定重力的精确解析轨迹，记录每次事件时刻的精确位置。
type exactWalker struct {
	p, v, g vec
	t       float64
	cmdP    []vec // 各事件时刻的 p*(τ_k)
	cmdV    []vec
	cmdGm   []vec
	cmdGp   []vec
}

func (e *exactWalker) advance(target float64, evs []event, idx *int) {
	for *idx < len(evs) && evs[*idx].t <= target+1e-12 {
		ev := evs[*idx]
		h := ev.t - e.t
		v0 := e.v
		e.v = e.v.Add(e.g.Scale(h))
		e.p = e.p.Add(v0.Scale(h)).Add(e.g.Scale(0.5 * h * h))
		e.t = ev.t
		gm := e.g
		gp := rotate(gm, ev.rot, ev.dir)
		e.cmdP = append(e.cmdP, e.p)
		e.cmdV = append(e.cmdV, e.v)
		e.cmdGm = append(e.cmdGm, gm)
		e.cmdGp = append(e.cmdGp, gp)
		e.g = gp
		*idx++
	}
	h := target - e.t
	if h > 1e-15 {
		v0 := e.v
		e.v = e.v.Add(e.g.Scale(h))
		e.p = e.p.Add(v0.Scale(h)).Add(e.g.Scale(0.5 * h * h))
		e.t = target
	}
}

func kinetic(v vec, m float64) float64 { return 0.5 * m * v.Dot(v) }

func angleDeg(a, b vec) float64 {
	c := a.Dot(b) / (a.Len() * b.Len())
	c = math.Max(-1, math.Min(1, c))
	return math.Acos(c) * 180 / math.Pi
}

type flipRow struct {
	k          int
	rot        float64
	cmdT       float64
	applyStep  int
	delaySteps float64
	vCmd       vec
	pCmd       vec // p*(τ_k)
	pEng       vec // p(n_k)
	dP         vec // p*(τ_k) - p(n_k)
	gMinus     vec
	gPlus      vec
	dG         vec
	angleV     float64 // 翻转时刻速度与 (g+ - g-) 的夹角
	jumpNaive  float64 // 引擎实测翻转瞬间朴素跳变（边界账本，边界处）
	jumpTheory float64 // -m Δg·p(n_k)
	rDisc      float64 // 离散账本翻转步残差（应为 0 之外的常规漂移，孤立项=0）
	rEvent     float64 // 事件账本孤立残差 mΔg·δp
	rFirst     float64 // 一阶预测 m d Δg·v(n_k) dt
	rcum       float64 // 事件残差按翻转次序递推
}

type runResult struct {
	name       string
	angle      float64
	dt         float64
	flips      []flipRow
	sumAbsR    float64
	maxAbsR    float64
	rcumFinal  float64
	exactConst float64
}

func simulate(name string, g0, p0, v0 vec, m, dt float64, steps int, evs []event) runResult {
	sort.Slice(evs, func(i, j int) bool { return evs[i].t < evs[j].t })
	opt := api.DefaultOptions()
	w, _ := api.NewWorld(opt)
	w.AddBody(p0, 0, m)
	w.Gravity = g0

	ex := exactWalker{p: p0, v: v0, g: g0}
	exIdx := 0

	res := runResult{name: name, dt: dt}
	if len(evs) > 0 {
		res.angle = evs[0].rot
	}
	cDisc, cEvent := 0.0, 0.0
	prevRDisc, prevREvent := 0.0, 0.0
	rcum := 0.0

	for n := 0; n <= steps; n++ {
		ex.advance(float64(n)*dt, evs, &exIdx)

		// 本拍生效的翻转：在引擎边界位置建离散修正，在指令位置建事件修正
		for k, gp := range ex.cmdGp {
			applyStep := int(math.Round(evs[k].t / dt))
			if applyStep != n {
				continue
			}
			if k >= len(res.flips) {
				gm := ex.cmdGm[k]
				pEng := w.Bodies[0].Pos
				pCmd := ex.cmdP[k]
				dG := gp.Sub(gm)
				row := flipRow{
					k: k + 1, rot: evs[k].rot, cmdT: evs[k].t, applyStep: applyStep,
					delaySteps: (float64(applyStep)*dt - evs[k].t) / dt,
					vCmd:       ex.cmdV[k], pCmd: pCmd, pEng: pEng,
					dP: pCmd.Sub(pEng), gMinus: gm, gPlus: gp, dG: dG,
					angleV: angleDeg(ex.cmdV[k], dG),
				}
				row.jumpTheory = -m * dG.Dot(pEng)
				res.flips = append(res.flips, row)
				cDisc += m * dG.Dot(pEng)
				cEvent += m * dG.Dot(pCmd)
				w.Gravity = gp
			}
		}

		be := w.Bodies[0]
		eDisc := kinetic(be.Vel, m) - m*w.Gravity.Dot(be.Pos) + cDisc
		eEvent := kinetic(be.Vel, m) - m*w.Gravity.Dot(be.Pos) + cEvent
		// 精确侧：事件账本对精确轨迹恒守恒
		eExact := kinetic(ex.v, m) - m*ex.g.Dot(ex.p) + cEvent
		if dev := math.Abs(eExact - (kinetic(v0, m) - m*g0.Dot(p0))); dev > res.exactConst {
			res.exactConst = dev
		}
		rDiscNow := eDisc - eExact
		rEventNow := eEvent - eExact

		if n > 0 {
			dDisc := rDiscNow - prevRDisc
			dEvent := rEventNow - prevREvent
			for fi := range res.flips {
				f := &res.flips[fi]
				if f.applyStep != n {
					continue
				}
				f.rDisc = dDisc + 0.5*m*f.gPlus.Dot(f.gPlus)*dt*dt // 扣常规漂移后的孤立项
				f.rEvent = dEvent + 0.5*m*f.gPlus.Dot(f.gPlus)*dt*dt
				// 一阶预测：指令时刻速度 v(τ)，施拍延迟 d 步
				f.rFirst = -m * f.delaySteps * f.dG.Dot(f.vCmd) * dt
				rcum += f.rEvent
				f.rcum = rcum
				res.sumAbsR += math.Abs(f.rEvent)
				if a := math.Abs(f.rEvent); a > res.maxAbsR {
					res.maxAbsR = a
				}
			}
		}
		prevRDisc, prevREvent = rDiscNow, rEventNow

		if n < steps {
			api.Step(w, opt, dt)
		}
	}
	res.rcumFinal = rcum

	// 朴素跳变实测重放：在边界瞬间，先算 g- 侧能量，换 g+ 后立刻再算，二者之差即瞬间跳变
	{
		w2, _ := api.NewWorld(opt)
		w2.AddBody(p0, 0, m)
		w2.Gravity = g0
		byStep := map[int]int{}
		for fi, f := range res.flips {
			byStep[f.applyStep] = fi
		}
		for n := 0; n <= steps; n++ {
			if fi, ok := byStep[n]; ok {
				b := w2.Bodies[0]
				gm := w2.Gravity // 重放世界此刻的真实重力（即翻转前 g-）
				gp := res.flips[fi].gPlus
				before := kinetic(b.Vel, m) - m*gm.Dot(b.Pos)
				w2.Gravity = gp
				after := kinetic(b.Vel, m) - m*gp.Dot(b.Pos)
				res.flips[fi].jumpNaive = after - before
			}
			if n < steps {
				api.Step(w2, opt, dt)
			}
		}
	}
	return res
}

func vf(v vec) string { return fmt.Sprintf("(%+.2f,%+.2f)", v.X, v.Y) }

func printRun(r runResult, cal float64) {
	fmt.Printf("==== %s | %.0f° | dt=%.3f | N=%d | 精确账本波动=%.0e\n", r.name, r.angle, r.dt, len(r.flips), r.exactConst)
	fmt.Println("  #  指令τ   d   |v(τ)|  ∠(v,Δg)  朴素跳变实测  基准项理论   r离散(应0)  r事件=mΔg·δp   r一阶      递推R_k")
	for _, f := range r.flips {
		fmt.Printf(" %2d %6.2f %5.2f %6.3f %7.2f°  %+9.4f  %+9.4f  %+9.2e  %+9.5f  %+9.5f  %+9.5f\n",
			f.k, f.cmdT, f.delaySteps, f.vCmd.Len(), f.angleV,
			f.jumpNaive, f.jumpTheory, f.rDisc, f.rEvent, f.rFirst, f.rcum)
	}
	N := len(r.flips)
	fmt.Printf(" 摘要: Σ|r_k|=%.6f  δ=max|r_k|=%.6f  严谨界 Nδ=%.6f  |R_N|=|Σr_k|=%.6f",
		r.sumAbsR, r.maxAbsR, float64(N)*r.maxAbsR, math.Abs(r.rcumFinal))
	if cal > 0 && N > 1 {
		b0 := float64(N) * cal
		cmp := "≤"
		if r.sumAbsR > b0+1e-9 {
			cmp = ">"
		}
		fmt.Printf(" | 标定界 Nδcal=%.6f：Σ|r| %s 界", b0, cmp)
	}
	fmt.Println()
	if cal > 0 && N > 1 {
		for k, f := range r.flips {
			if math.Abs(f.rEvent) > cal+1e-9 {
				fmt.Printf("   ⚠ 递推第 %d 项（翻转#%d，施拍 n=%d，τ=%.2f）放大：|r_k|=%.5f > δcal=%.5f；"+
					"δp=%s，Δg=%s，|v(τ)|=%.3f（历史轨迹误差经 mΔg·δp 计入本项）\n",
					k+1, k+1, f.applyStep, f.cmdT, math.Abs(f.rEvent), cal, vf(f.dP), vf(f.dG), f.vCmd.Len())
			}
		}
	}
	fmt.Println()
}

func main() {
	mode := flag.String("mode", "batch", "batch|single|converge")
	dt := flag.Float64("dt", 1.0, "时间步")
	steps := flag.Int("steps", 40, "总步数")
	angle := flag.Float64("angle", 180, "翻转角 90/180")
	off := flag.Float64("off", 0.5, "指令在步内的偏移（步），0 表示整数边界 d=0")
	flag.Parse()

	m := 1.0
	g0 := vec{X: 0, Y: -1}
	p0 := vec{X: 0, Y: 0}
	v0 := vec{X: 0, Y: 0}

	switch *mode {
	case "single":
		// off 为指令在步内的偏移（步），off=0 → 整数边界 d=0；off=0.5 → 步中点
		evs := []event{{t: (2 + (*off)) * (*dt), rot: *angle, dir: -1}}
		r := simulate("单次翻转", g0, p0, v0, m, *dt, *steps, evs)
		printRun(r, 0)
	case "converge":
		fmt.Printf("%-9s %-14s %-14s %-12s %-14s\n", "dt", "r事件", "r一阶(O(dt))", "余项(O(dt²))", "余项/dt²")
		for _, h := range []float64{1, 0.5, 0.25, 0.125, 0.0625} {
			evs := []event{{t: 2.5 * h, rot: *angle, dir: -1}}
			r := simulate(fmt.Sprintf("dt=%g", h), g0, p0, v0, m, h, int(6/h+0.5), evs)
			f := r.flips[0]
			rem := f.rEvent - f.rFirst
			fmt.Printf("%-9.5f %+-14.10f %+-14.10f %+-12.3e %+-14.10f\n", h, f.rEvent, f.rFirst, rem, rem/(h*h))
		}
	case "batch":
		runBatch(g0, p0, v0, m)
	default:
		os.Exit(2)
	}
}

func runBatch(g0, p0, v0 vec, m float64) {
	fmt.Println("################ 1. 单次翻转标定（τ=2.5，d=0.5，|v(τ)|=2.5）################")
	cal := map[float64]float64{}
	for _, ang := range []float64{180, 90} {
		evs := []event{{t: 2.5, rot: ang, dir: -1}}
		r := simulate(fmt.Sprintf("标定 %.0f°", ang), g0, p0, v0, m, 1.0, 6, evs)
		printRun(r, 0)
		cal[ang] = math.Abs(r.flips[0].rEvent)
	}
	fmt.Printf("→ δcal(180°)=%.6f，δcal(90°)=%.6f，比值=%.4f（理论 sin²90/sin²45=2）\n\n",
		cal[180], cal[90], cal[180]/cal[90])

	fmt.Println("################ 2. 边界对齐 d=0：事件残差应≈0（一阶项消失）################")
	for _, ang := range []float64{180, 90} {
		evs := []event{{t: 3.0, rot: ang, dir: -1}}
		r := simulate(fmt.Sprintf("边界 %.0f°", ang), g0, p0, v0, m, 1.0, 6, evs)
		f := r.flips[0]
		fmt.Printf("%.0f°: d=%.2f rEvent=%+.3e rFirst=%+.3f rDisc=%.2e\n\n",
			ang, f.delaySteps, f.rEvent, f.rFirst, f.rDisc)
	}

	fmt.Println("################ 3a. 周期调度 180°（间隔 2 步，速度有界）################")
	for _, N := range []int{4, 8, 16} {
		evs := make([]event, N)
		for j := range evs {
			evs[j] = event{t: 2.5 + 2*float64(j), rot: 180, dir: -1}
		}
		printRun(simulate(fmt.Sprintf("周期 N=%d", N), g0, p0, v0, m, 1.0, int(2.5+2*float64(N))+3, evs), cal[180])
	}

	fmt.Println("################ 3b. 增长间隔 180°（间隔 2,3,4,...，速度递增以暴露超界项）################")
	for _, N := range []int{4, 8, 16} {
		evs := make([]event, N)
		t := 2.5
		for j := 0; j < N; j++ {
			evs[j] = event{t: t, rot: 180, dir: -1}
			if j+1 < N {
				t += float64(2 + j)
			}
		}
		printRun(simulate(fmt.Sprintf("增长 N=%d", N), g0, p0, v0, m, 1.0, int(t)+4, evs), cal[180])
	}

	fmt.Println("################ 3c. 周期调度 90°（间隔 2 步）################")
	for _, N := range []int{4, 8, 16} {
		evs := make([]event, N)
		for j := range evs {
			evs[j] = event{t: 2.5 + 2*float64(j), rot: 90, dir: -1}
		}
		printRun(simulate(fmt.Sprintf("周期90 N=%d", N), g0, p0, v0, m, 1.0, int(2.5+2*float64(N))+3, evs), cal[90])
	}

	fmt.Println("################ 4. 间隔无关性（N=8，180°，d 均 0.5）################")
	for _, sch := range []struct {
		name string
		gap  float64
	}{{"紧凑 gap=1", 1}, {"中等 gap=2", 2}, {"铺开 gap=4", 4}} {
		evs := make([]event, 8)
		for j := range evs {
			evs[j] = event{t: 2.5 + sch.gap*float64(j), rot: 180, dir: -1}
		}
		printRun(simulate(sch.name, g0, p0, v0, m, 1.0, int(2.5+sch.gap*7)+3, evs), cal[180])
	}
}
