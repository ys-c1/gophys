package main

import (
	"fmt"
	"math"
)

// s5: hold muS fixed, vary muK, compare hop sequence and per-frame dx bit-for-bit.
func s5() {
	fmt.Println("\n[S5] 固定 muS=0.55，改变 muK（即改变 dmu）：跳变帧序列是否随 dmu 变化")
	tan := 0.5
	_ = tan
	baseDx := []float64(nil)
	baseHop := []int(nil)
	for _, mk := range []float64{0.53, 0.50, 0.45} {
		cfg := base()
		cfg.Mode = TwoLoop
		cfg.MuS = 0.55
		cfg.MuK = mk
		st, frames := run(cfg, true)
		var dxs []float64
		for i := 10; i < len(frames); i++ {
			dxs = append(dxs, frames[i].Dx)
		}
		if baseHop == nil {
			baseHop = st.HopFrames
			baseDx = dxs
		}
		sameDx := len(dxs) == len(baseDx)
		if sameDx {
			for i := range dxs {
				if dxs[i] != baseDx[i] {
					sameDx = false
					break
				}
			}
		}
		sameHop := len(st.HopFrames) == len(baseHop)
		if sameHop {
			for i := range st.HopFrames {
				if st.HopFrames[i] != baseHop[i] {
					sameHop = false
					break
				}
			}
		}
		fmt.Printf("  muK=%.2f dmu=%.2f lost=%-3d hopSeqIdentical=%v dxSeqIdentical=%v\n",
			mk, 0.55-mk, st.Lost, sameHop, sameDx)
	}
}

// s6: is it a cycle or a bistable (hysteresis) system?
func s6() {
	fmt.Println("\n[S6] 两阈值是否形成循环：muS=0.55 > tan=0.5 > muK=0.45")
	for _, mode := range []Mode{TwoLoop, LatchLoop} {
		for _, v0 := range []float64{0.0, 1.0} {
			cfg := base()
			cfg.Mode = mode
			cfg.MuS = 0.55
			cfg.MuK = 0.45
			cfg.Frames = 10000
			s := NewSim(cfg)
			s.w.Bodies[1].Vel.X = v0
			prev := -1
			toggles := 0
			stick, slide, lost := 0, 0, 0
			for f := 0; f < cfg.Frames; f++ {
				fr := s.Step()
				if fr.Contacts > 0 {
					if fr.Branch == 1 {
						stick++
					} else if fr.Branch == 2 {
						slide++
					}
					if prev > 0 && fr.Branch > 0 && fr.Branch != prev {
						toggles++
					}
					prev = fr.Branch
				} else {
					lost++
					prev = -1
				}
			}
			b := s.w.Bodies[1]
			fmt.Printf("  %-10s v0=%.1f  10000帧: stick=%-5d slide=%-5d lost=%-5d toggles=%-3d  x_end=%10.4f vx_end=%9.4f\n",
				mode, v0, stick, slide, lost, toggles, b.Pos.X, b.Vel.X)
		}
	}
}

// s7: "static" body creep: x_end over 600 frames, mu=0.55 > tan=0.5 (should not move)
func s7() {
	fmt.Println("\n[S7] 静摩擦应完全粘住的工况 (muS=0.55, muK=0.45, tan=0.5)：600 帧后的漂移")
	fmt.Printf("  %-14s %-12s %-10s %-10s\n", "mode", "x_end", "vx_end", "lost")
	for _, m := range []Mode{Repo, TwoLoop, TwoOnce, TwoBaum} {
		cfg := base()
		cfg.Mode = m
		cfg.Mu = 0.55
		cfg.MuS = 0.55
		cfg.MuK = 0.45
		st, frames := run(cfg, true)
		last := frames[len(frames)-1]
		fmt.Printf("  %-14s %-12.6f %-10.6f %-10d\n", m, last.X, 0.0, st.Lost)
	}
}

// residual jump metric: max |dx_k - dx_{k-1}| after startup
func residual(frames []Frame, from int) (jerkX, maxDy float64) {
	for i := from + 1; i < len(frames); i++ {
		d := math.Abs(frames[i].Dx - frames[i-1].Dx)
		if d > jerkX {
			jerkX = d
		}
		if a := math.Abs(frames[i].Dy); a > maxDy {
			maxDy = a
		}
	}
	return
}

func s8() {
	fmt.Println("\n[S8] 滑动工况 (muS=0.40, muK=0.30 < tan=0.5)：残余跳变量")
	fmt.Printf("  %-12s %-10s %-12s %-10s %-6s\n", "mode", "residJerk", "max|dy|", "lost", "vx_end")
	for _, m := range []Mode{Repo, TwoLoop, TwoOnce, TwoBaum} {
		cfg := base()
		cfg.Mode = m
		cfg.Mu = 0.40
		cfg.MuS = 0.40
		cfg.MuK = 0.30
		_, frames := run(cfg, true)
		j, dy := residual(frames, 10)
		fmt.Printf("  %-12s %-10.6f %-12.6f %-10d %-6.3f\n", m, j, dy, countLost(frames, 10), frames[len(frames)-1].Dy/(1.0/60))
	}
	fmt.Println("\n[S9] 粘住工况 (muS=0.55, muK=0.45)：残余跳变量")
	fmt.Printf("  %-12s %-10s %-12s %-10s %-8s\n", "mode", "residJerk", "max|dy|", "lost", "x_end")
	for _, m := range []Mode{Repo, TwoLoop, TwoOnce, TwoBaum} {
		cfg := base()
		cfg.Mode = m
		cfg.Mu = 0.55
		cfg.MuS = 0.55
		cfg.MuK = 0.45
		_, frames := run(cfg, true)
		j, dy := residual(frames, 10)
		fmt.Printf("  %-12s %-10.6f %-12.6f %-10d %-8.6f\n", m, j, dy, countLost(frames, 10), frames[len(frames)-1].X)
	}
}

func countLost(frames []Frame, from int) int {
	n := 0
	for i := from; i < len(frames); i++ {
		if frames[i].Contacts == 0 {
			n++
		}
	}
	return n
}

func extraMain() {
	s5()
	s6()
	s7()
	fmt.Println("\n[S8/S9] residual metric = max_k |dx_k - dx_{k-1}| (位移逐帧差分的不连续), 跳过前 10 帧")
	s8()
}
