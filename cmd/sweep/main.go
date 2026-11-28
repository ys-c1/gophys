// sweep 对层数 N=1..max 批量审计，输出每层的每步注入与累计注入，
// 用于标度拟合与 0.001 J 上限判定。
package main

import (
	"flag"
	"fmt"
	"math"

	"gophys/internal/model"
	"gophys/internal/solver"
)

type key struct{ a, b int }

func kinetic(w *model.World) float64 {
	sum := 0.0
	for _, b := range w.Bodies {
		if !b.Static {
			sum += 0.5 * b.Mass * b.Vel.Dot(b.Vel)
		}
	}
	return sum
}

func build(n int, g float64) *model.World {
	w := &model.World{Gravity: model.Vec2{Y: -g}}
	w.Bodies = append(w.Bodies, model.Body{Pos: model.Vec2{Y: -100}, Radius: 100, Static: true})
	for i := 1; i <= n; i++ {
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{Y: float64(2*i - 1)}, Mass: 1, InvMass: 1, Radius: 1,
		})
	}
	return w
}

func main() {
	maxN := flag.Int("max", 10, "最大层数")
	steps := flag.Int("steps", 600, "仿真步数")
	grav := flag.Float64("gravity", 9.8, "重力")
	dt := flag.Float64("dt", 1.0/60, "时间步")
	iters := flag.Int("iters", 8, "迭代次数")
	flag.Parse()

	const limit = 1e-3
	fmt.Printf("# N 扫描: steps=%d dt=%.6f g=%.2f iters=%d 上限=%.0e J\n", *steps, *dt, *grav, *iters, limit)
	fmt.Printf("%3s %14s %14s %14s %14s %14s %12s %12s\n",
		"N", "cumW_load(J)", "meanW/step(J)", "steadyW/step(J)", "maxW/step(J)", "finalKE(J)", "activeCnt%", "ratio2x")

	type row struct {
		cum, mean, steady, maxW, ke float64
		active                      float64
	}
	rows := make([]row, *maxN+1)

	for n := 1; n <= *maxN; n++ {
		w := build(n, *grav)
		load := func(k key) float64 {
			return float64(n-k.b+1) * *grav
		}
		var cum, steadySum, maxStep float64
		activeTotal := 0
		contactTotal := 0
		for s := 0; s < *steps; s++ {
			_, events := solver.StepAudited(w, *dt, *iters, 0, 0.3)
			disp := map[key]float64{}
			for _, e := range events {
				disp[key{e.A, e.B}] += e.RelSep
			}
			stepW := 0.0
			for k, d := range disp {
				stepW += load(k) * d
			}
			cum += stepW
			if stepW > maxStep {
				maxStep = stepW
			}
			if s >= *steps/2 {
				steadySum += stepW
			}
			activeTotal += len(disp)
			contactTotal += n
		}
		steadySteps := *steps - *steps/2
		r := row{
			cum:    cum,
			mean:   cum / float64(*steps),
			steady: steadySum / float64(steadySteps),
			maxW:   maxStep,
			ke:     kinetic(w),
			active: 100 * float64(activeTotal) / float64(contactTotal),
		}
		rows[n] = r
		ratio := ""
		if n%2 == 0 {
			ratio = fmt.Sprintf("%.2f", r.mean/rows[n/2].mean)
		}
		fmt.Printf("%3d %14.6e %14.6e %14.6e %14.6e %14.6e %11.1f%% %12s\n",
			n, r.cum, r.mean, r.steady, r.maxW, r.ke, r.active, ratio)
	}

	// log-log 标度拟合：log(steady) = a + p*log(N)，对稳态数据
	fmt.Println("\n# 稳态步均注入 W(N) 的幂律拟合 log W = a + p log N")
	var sx, sy, sxx, sxy float64
	k := 0
	for n := 1; n <= *maxN; n++ {
		if rows[n].steady > 0 {
			x := math.Log(float64(n))
			y := math.Log(rows[n].steady)
			sx += x
			sy += y
			sxx += x * x
			sxy += x * y
			k++
		}
	}
	p := (float64(k)*sxy - sx*sy) / (float64(k)*sxx - sx*sx)
	a := (sy - p*sx) / float64(k)
	fmt.Printf("# 全局拟合: W(N) = %.4e * N^%.3f\n", math.Exp(a), p)

	fmt.Println("\n# 上限判定（稳态步均注入 vs 1e-3 J）")
	nmx := 0
	for n := 1; n <= *maxN; n++ {
		verdict := "OK"
		if rows[n].steady >= limit {
			verdict = "越界"
		} else if n == nmx+1 {
			nmx = n
		}
		fmt.Printf("  N=%2d  steady=%.6e J/step  %s\n", n, rows[n].steady, verdict)
	}
	fmt.Printf("# 满足稳态步均注入 < %.0e J 的层数上限 N* = %d\n", limit, nmx)
}
