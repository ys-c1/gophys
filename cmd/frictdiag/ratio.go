package main

import (
	"fmt"
	"math"

	"gophys/internal/collide"
	"gophys/internal/model"
)

// measureRatio: on the first impulse of each contact frame, record |jreq|/jn.
// With constant gravity on a plane, the equilibrium impulses are
//
//	jn = m g cosθ dt,  jt = m g sinθ dt  =>  ratio = tanθ
//
// so a fixed pair of thresholds can only ever sit on one side of it.
func measureRatio(mode Mode, muS, muK float64, n int) (lo, hi, mean float64) {
	cfg := base()
	cfg.Mode = mode
	cfg.Mu = muS
	cfg.MuS, cfg.MuK = muS, muK
	s := NewSim(cfg)
	lo, hi = math.Inf(1), math.Inf(-1)
	sum, cnt := 0.0, 0
	for f := 0; f < n; f++ {
		// reimplement the first-pass measurement around Step
		cs := contactsOf(&s.w)
		if len(cs) > 0 {
			ct := cs[0]
			a, b := &s.w.Bodies[ct.A], &s.w.Bodies[ct.B]
			rv := b.Vel.Sub(a.Vel)
			vn := rv.Dot(ct.Normal)
			if vn < 0 {
				jn := -vn / (a.InvMass + b.InvMass)
				t := model.Vec2{X: -ct.Normal.Y, Y: ct.Normal.X}
				jreq := -b.Vel.Sub(a.Vel).Dot(t) / (a.InvMass + b.InvMass)
				r := math.Abs(jreq) / jn
				if r < lo {
					lo = r
				}
				if r > hi {
					hi = r
				}
				sum += r
				cnt++
			}
		}
		s.Step()
	}
	if cnt > 0 {
		mean = sum / float64(cnt)
	}
	return
}

func contactsOf(w *model.World) []model.Contact {
	var out []model.Contact
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			ct, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j)
			if ok {
				out = append(out, ct)
			}
		}
	}
	return out
}

func ratioMain() {
	fmt.Println("\n[S12] 接触帧首冲量的切向/法向比 |jreq|/jn 与 tanθ=0.5 比较（μs=0.55, μk=0.45）")
	for _, m := range []Mode{Repo, TwoLoop, TwoOnce} {
		lo, hi, mean := measureRatio(m, 0.55, 0.45, 600)
		fmt.Printf("  %-10s ratio∈[%.6f, %.6f] mean=%.6f  (tanθ=%.6f)\n", m, lo, hi, mean, math.Tan(26.565051177*math.Pi/180))
	}
}
