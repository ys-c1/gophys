package main

import (
	"fmt"
	"math"
)

func mode(xs []int) int {
	h := map[int]int{}
	best, bn := 0, -1
	for _, x := range xs {
		h[x]++
		if h[x] > bn {
			best, bn = x, h[x]
		}
	}
	return best
}

// grid: interval statistics over dmu x iters, and against the hypothesis
// prediction T = dmu / tan(theta).
func grid() {
	tan := 0.5
	fmt.Println("\n[S10] 间隔 vs Δμ 与 iters（θ=26.565°, tanθ=0.5；预测 T=Δμ/tanθ 帧）")
	fmt.Printf("%-5s %-6s %-8s %-8s %-6s %-8s %-9s %-9s\n",
		"iters", "dmu", "mean", "median", "mode", "n", "T_pred", "dev(mean)")
	for _, it := range []int{4, 8, 16} {
		for _, d := range []float64{0.02, 0.05, 0.10} {
			cfg := base()
			cfg.Mode = TwoLoop
			cfg.Iters = it
			cfg.MuS = tan + d/2
			cfg.MuK = tan - d/2
			st, _ := run(cfg, false)
			iv := intervals(st.HopFrames, 10)
			mean, med, _, _ := stat(iv)
			tp := d / tan
			fmt.Printf("%-5d %-6.2f %-8.3f %-8.0f %-6d %-8d %-9.3f %+.3f\n",
				it, d, mean, med, mode(iv), len(iv), tp, mean-tp)
		}
	}
}

// fixes: exact residual numbers (max single-frame normal displacement) after warmup,
// for both fixes, three deltas, and the two regimes.
func fixes() {
	fmt.Println("\n[S11] 修复后的残余跳变量（max|dy|，跳过前 10 帧，单位 m/帧）")
	fmt.Printf("%-12s %-6s %-14s %-14s\n", "fix", "dmu", "stick(muS=.55)", "slide(muS=.40)")
	for _, m := range []struct {
		name string
		m    Mode
	}{{"once+slop", TwoOnce}, {"baumgarte", TwoBaum}} {
		for _, d := range []float64{0.02, 0.05, 0.10} {
			stickS := runFix(m.m, 0.55, 0.55-d, 600)
			slideS := runFix(m.m, 0.40, 0.40-d, 600)
			fmt.Printf("%-12s %-6.2f %-14.9f %-14.9f\n", m.name, d, stickS, slideS)
		}
	}
	// reference: repo & two-loop
	fmt.Println("  对照（未修复）：")
	for _, m := range []struct {
		name string
		m    Mode
	}{{"repo", Repo}, {"two-loop", TwoLoop}} {
		for _, d := range []float64{0.02, 0.05, 0.10} {
			stickS := runFix(m.m, 0.55, 0.55-d, 600)
			slideS := runFix(m.m, 0.40, 0.40-d, 600)
			fmt.Printf("%-12s %-6.2f %-14.9f %-14.9f\n", m.name, d, stickS, slideS)
		}
	}
}

func runFix(m Mode, muS, muK float64, frames int) float64 {
	cfg := base()
	cfg.Mode = m
	cfg.Mu = muS
	cfg.MuS = muS
	cfg.MuK = muK
	cfg.Frames = frames
	_, fs := run(cfg, true)
	mx := 0.0
	for i := 10; i < len(fs); i++ {
		if a := math.Abs(fs[i].Dy); a > mx {
			mx = a
		}
	}
	return mx
}
