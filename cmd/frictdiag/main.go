// Command frictdiag 诊断斜面摩擦的粘滑与位置跳变。
//
// 它用 model/collide 的真实接触检测，另带一份可按需替换摩擦分支的
// 求解器副本；Repo 模式与 internal/solver 逐位一致（见 equiv_test.go），
// 因此其余模式只差在摩擦分支与位置修正的放置上。
package main

import (
	"flag"
	"fmt"
	"math"
	"sort"

	"gophys/internal/collide"
	"gophys/internal/model"
)

type Mode int

const (
	Repo      Mode = iota // 单 mu，位置修正在迭代循环内（仓库原样）
	TwoLoop               // mu_s/mu_k 无状态切换，位置修正仍在循环内
	LatchLoop             // mu_s/mu_k 带粘滑锁存，位置修正仍在循环内
	TwoOnce               // mu_s/mu_k，位置修正每帧一次（带 slop）
	TwoBaum               // mu_s/mu_k，不直接改位置，用 Baumgarte 速度偏置
)

func (m Mode) String() string {
	return [...]string{"repo", "two-loop", "latch-loop", "two-once", "two-baum"}[m]
}

type Config struct {
	Mode   Mode
	Mu     float64
	MuS    float64
	MuK    float64
	Theta  float64
	G      float64
	Dt     float64
	Iters  int
	Frames int
	Beta   float64
	Slop   float64
}

type pair struct{ a, b int }

type Sim struct {
	w     model.World
	cfg   Config
	latch map[pair]bool // true = sliding
}

func NewSim(cfg Config) *Sim {
	const R = 1e6
	const r = 0.5
	plane := model.Body{Pos: model.Vec2{X: 0, Y: -R}, Radius: R, Static: true, Mass: -1}
	b := model.Body{Pos: model.Vec2{X: 0, Y: r}, Radius: r, Mass: 1, InvMass: 1}
	return &Sim{
		w: model.World{
			Bodies:  []model.Body{plane, b},
			Gravity: model.Vec2{X: cfg.G * math.Sin(cfg.Theta), Y: -cfg.G * math.Cos(cfg.Theta)},
		},
		cfg:   cfg,
		latch: map[pair]bool{},
	}
}

type Frame struct {
	Contacts  int
	Branch    int // 0 无冲量, 1 静/粘, 2 动/滑, 3 repo
	X, Y      float64
	Dx, Dy    float64
	Depth0    float64 // 探测时的穿透
	PosfixSum float64 // 本帧位置修正位移总和
	PosfixN   int
}

func (s *Sim) Step() Frame {
	c := s.cfg
	for i := range s.w.Bodies {
		if s.w.Bodies[i].Static {
			continue
		}
		s.w.Bodies[i].Vel = s.w.Bodies[i].Vel.Add(s.w.Gravity.Scale(c.Dt))
	}
	var contacts []model.Contact
	for i := 0; i < len(s.w.Bodies); i++ {
		for j := i + 1; j < len(s.w.Bodies); j++ {
			ct, ok := collide.Pair(&s.w.Bodies[i], &s.w.Bodies[j], i, j)
			if ok {
				contacts = append(contacts, ct)
			}
		}
	}
	fr := Frame{Contacts: len(contacts)}
	if len(contacts) > 0 {
		fr.Depth0 = contacts[0].Depth
	}
	first := true
	for it := 0; it < c.Iters; it++ {
		for _, ct := range contacts {
			branch, pf := s.resolve(ct)
			if first && branch != 0 {
				fr.Branch = branch
				first = false
			}
			if pf != 0 {
				fr.PosfixN++
				fr.PosfixSum += math.Abs(pf)
			}
		}
	}
	if c.Mode == TwoOnce || c.Mode == TwoBaum {
		for _, ct := range contacts {
			a := &s.w.Bodies[ct.A]
			b := &s.w.Bodies[ct.B]
			invSum := a.InvMass + b.InvMass
			if invSum <= 0 {
				continue
			}
			d := ct.Depth - c.Slop
			if d <= 0 {
				continue
			}
			corr := ct.Normal.Scale(c.Beta * d / invSum)
			if !a.Static {
				a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
			}
			if !b.Static {
				b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
			}
		}
	}
	prev := s.w.Bodies[1].Pos
	for i := range s.w.Bodies {
		if s.w.Bodies[i].Static {
			continue
		}
		s.w.Bodies[i].Pos = s.w.Bodies[i].Pos.Add(s.w.Bodies[i].Vel.Scale(c.Dt))
	}
	p := s.w.Bodies[1].Pos
	fr.X, fr.Y = p.X, p.Y
	fr.Dx, fr.Dy = p.X-prev.X, p.Y-prev.Y
	return fr
}

func (s *Sim) resolve(ct model.Contact) (int, float64) {
	c := s.cfg
	a := &s.w.Bodies[ct.A]
	b := &s.w.Bodies[ct.B]
	if c.Mode == Repo {
		// 逐字复刻 internal/solver.resolve，含 vn>0 的严格判断与
		// 放在迭代循环内、使用陈旧深度的位置修正。
		rv := b.Vel.Sub(a.Vel)
		vn := rv.Dot(ct.Normal)
		if vn > 0 {
			return 0, 0
		}
		invSum := a.InvMass + b.InvMass
		if invSum <= 0 {
			return 0, 0
		}
		jt := -(1 + 0) * vn / invSum
		imp := ct.Normal.Scale(jt)
		if !a.Static {
			a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
		}
		if !b.Static {
			b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
		}
		tangent := model.Vec2{X: -ct.Normal.Y, Y: ct.Normal.X}
		vt := b.Vel.Sub(a.Vel).Dot(tangent)
		jt2 := -vt / invSum
		maxF := c.Mu * jt
		if jt2 > maxF {
			jt2 = maxF
		}
		if jt2 < -maxF {
			jt2 = -maxF
		}
		imp2 := tangent.Scale(jt2)
		if !a.Static {
			a.Vel = a.Vel.Sub(imp2.Scale(a.InvMass))
		}
		if !b.Static {
			b.Vel = b.Vel.Add(imp2.Scale(b.InvMass))
		}
		corr := ct.Normal.Scale(ct.Depth * 0.5 / invSum)
		if !a.Static {
			a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
		}
		if !b.Static {
			b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
		}
		return 3, ct.Depth * 0.5 / invSum
	}
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return 0, 0
	}
	rv := b.Vel.Sub(a.Vel)
	vn := rv.Dot(ct.Normal)
	desired := 0.0
	if c.Mode == TwoBaum && ct.Depth > c.Slop {
		desired = c.Beta * (ct.Depth - c.Slop) / c.Dt
	}
	if vn >= desired {
		return 0, 0
	}
	jn := (desired - vn) / invSum
	imp := ct.Normal.Scale(jn)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	}
	tangent := model.Vec2{X: -ct.Normal.Y, Y: ct.Normal.X}
	vt := b.Vel.Sub(a.Vel).Dot(tangent)
	jreq := -vt / invSum
	branch := 0
	var jt float64
	switch c.Mode {
	case TwoLoop, TwoOnce, TwoBaum:
		if math.Abs(jreq) <= c.MuS*jn {
			jt = jreq
			branch = 1
		} else {
			jt = clamp(jreq, c.MuK*jn)
			branch = 2
		}
	case LatchLoop:
		key := pair{ct.A, ct.B}
		if math.Abs(jreq) <= c.MuS*jn {
			jt = jreq
			branch = 1
			s.latch[key] = false
		} else {
			jt = clamp(jreq, c.MuK*jn)
			branch = 2
			s.latch[key] = true
		}
	}
	imp2 := tangent.Scale(jt)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp2.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp2.Scale(b.InvMass))
	}
	pf := 0.0
	if c.Mode == TwoLoop || c.Mode == LatchLoop {
		pf = ct.Depth * 0.5 / invSum
		corr := ct.Normal.Scale(ct.Depth * 0.5 / invSum)
		if !a.Static {
			a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
		}
		if !b.Static {
			b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
		}
	}
	return branch, pf
}

func clamp(v, lim float64) float64 { return math.Max(-lim, math.Min(lim, v)) }

type Stats struct {
	Contact, Stick, Slide, Toggles, Lost int
	MaxDx, MaxDy                         float64
	HopFrames                            []int
	DxByFrame                            map[int]float64
}

func run(cfg Config, keepTrace bool) (Stats, []Frame) {
	s := NewSim(cfg)
	var st Stats
	if keepTrace {
		st.DxByFrame = map[int]float64{}
	}
	prev := -1
	var frames []Frame
	for f := 0; f < cfg.Frames; f++ {
		fr := s.Step()
		if keepTrace {
			frames = append(frames, fr)
			st.DxByFrame[f] = fr.Dx
		}
		if fr.Contacts > 0 {
			st.Contact++
			switch fr.Branch {
			case 1:
				st.Stick++
			case 2:
				st.Slide++
			}
			if prev > 0 && fr.Branch > 0 && fr.Branch != prev {
				st.Toggles++
			}
			if fr.Dx < 0 {
			}
			prev = fr.Branch
		} else {
			st.Lost++
			st.HopFrames = append(st.HopFrames, f)
			prev = -1
		}
		if a := math.Abs(fr.Dx); a > st.MaxDx {
			st.MaxDx = a
		}
		if a := math.Abs(fr.Dy); a > st.MaxDy {
			st.MaxDy = a
		}
	}
	return st, frames
}

func intervals(fs []int, from int) []int {
	out := make([]int, 0, len(fs))
	var prev = -1
	for _, f := range fs {
		if f < from {
			continue
		}
		if prev >= 0 {
			out = append(out, f-prev)
		}
		prev = f
	}
	return out
}

func stat(xs []int) (mean, median float64, mn, mx int) {
	if len(xs) == 0 {
		return math.NaN(), math.NaN(), 0, 0
	}
	s := 0
	mn, mx = xs[0], xs[0]
	for _, x := range xs {
		s += x
		if x < mn {
			mn = x
		}
		if x > mx {
			mx = x
		}
	}
	sorted := append([]int(nil), xs...)
	sort.Ints(sorted)
	return float64(s) / float64(len(xs)), float64(sorted[len(sorted)/2]), mn, mx
}

func regimeTable() {
	fmt.Println("\n[S1] 两阈值下的稳态分支（600 帧，θ=26.565°，tanθ=0.5）")
	fmt.Printf("%-6s %-6s %-6s %-8s %-6s %-6s %-9s %s\n",
		"dmu", "muS", "muK", "contact", "stick", "slide", "toggles", "regime")
	tan := 0.5
	for _, d := range []float64{0.02, 0.05, 0.10} {
		for _, rel := range []float64{+0.05, +0.001, 0, -0.001, -0.05} {
			cfg := base()
			cfg.Mode = TwoLoop
			cfg.MuS = tan + rel
			cfg.MuK = cfg.MuS - d
			st, _ := run(cfg, false)
			note := "muS>tan"
			if math.Abs(rel) < 1e-9 {
				note = "muS=tan (边缘)"
			} else if rel < 0 {
				note = "muS<tan"
			}
			fmt.Printf("%-6.2f %-6.3f %-6.3f %-8d %-6d %-6d %-9d %s\n",
				d, cfg.MuS, cfg.MuK, st.Contact, st.Stick, st.Slide, st.Toggles, note)
		}
	}
	fmt.Println("  注：latch-loop 的结果与 two-loop 逐行相同，未单列。")
}

func traceTable() {
	fmt.Println("\n[S2] 逐帧探查：two-loop, dmu=0.05, 帧 0..14")
	fmt.Printf("%-3s %-3s %-4s %-10s %-10s %-10s %-10s %-10s %s\n",
		"f", "C", "br", "depth0", "posfixN", "posfixSum", "dx", "dy", "sep@start")
	cfg := base()
	cfg.Mode = TwoLoop
	cfg.MuS = 0.525
	cfg.MuK = 0.475
	_, frames := run(cfg, true)
	for i, fr := range frames {
		if i > 14 {
			break
		}
		sep := fr.Depth0
		fmt.Printf("%-3d %-3d %-4d %-10.6f %-10d %-10.6f %-10.6f %-10.6f %s\n",
			i, fr.Contacts, fr.Branch, fr.Depth0, fr.PosfixN, fr.PosfixSum, fr.Dx, fr.Dy,
			fmt.Sprintf("%+.6f", sep))
	}
}

func intervalTable() {
	fmt.Println("\n[S3] 跳变间隔（接触丢失帧为一次跳变；跳过前 10 帧启动瞬态）")
	fmt.Printf("%-6s %-8s %-8s %-5s %-5s %-8s %-8s %-9s %s\n",
		"dmu", "mean", "median", "min", "max", "n", "T_pred", "dev", "判定")
	tan := 0.5
	for _, d := range []float64{0.02, 0.05, 0.10} {
		cfg := base()
		cfg.Mode = TwoLoop
		cfg.MuS = tan + d/2
		cfg.MuK = tan - d/2
		st, _ := run(cfg, false)
		iv := intervals(st.HopFrames, 10)
		mean, med, mn, mx := stat(iv)
		// 机理预测：每次接触帧把物体推离的过冲 O=(0.5*iters-1)*d，
		// 随后自由下落 m=ceil(O/(g cosθ dt²)) 帧，T=1+m。
		// 稳态穿透 d≈g cosθ dt²，故 O/d≈iters/2-1。
		tpred := 1 + math.Ceil(float64(cfg.Iters)/2-1)
		dev := mean - tpred
		verdict := "≤1 帧"
		if math.Abs(dev) > 1 {
			verdict = ">1 帧"
		}
		fmt.Printf("%-6.2f %-8.3f %-8.0f %-5d %-5d %-8d %-8.0f %-9.3f %s\n",
			d, mean, med, mn, mx, len(iv), tpred, dev, verdict)
	}
	fmt.Println("\n  迭代次数扫描（dmu=0.05 固定，检验间隔随 iters 而非 dmu 变化）：")
	fmt.Printf("  %-6s %-8s %-8s %-5s %-5s %-8s %-9s %s\n",
		"iters", "mean", "median", "min", "max", "n", "T_pred", "dev")
	for _, it := range []int{2, 3, 4, 8, 16} {
		cfg := base()
		cfg.Mode = TwoLoop
		cfg.Iters = it
		cfg.MuS = 0.525
		cfg.MuK = 0.475
		st, _ := run(cfg, false)
		iv := intervals(st.HopFrames, 10)
		mean, med, mn, mx := stat(iv)
		tpred := 1 + math.Ceil(float64(it)/2-1)
		fmt.Printf("  %-6d %-8.3f %-8.0f %-5d %-5d %-8d %-9.0f %s\n",
			it, mean, med, mn, mx, len(iv), tpred, fmt.Sprintf("%+.3f", mean-tpred))
	}
}

func fixTable() {
	fmt.Println("\n[S4] 两种修复的残余跳变（max 单帧位移，跳过前 10 帧）")
	fmt.Printf("%-12s %-6s %-10s %-10s %-10s %-10s\n",
		"fix", "dmu", "max|dx|", "max|dy|", "lost", "toggles")
	tan := 0.5
	type opt struct {
		name string
		m    Mode
	}
	for _, o := range []opt{{"once+slop", TwoOnce}, {"baumgarte", TwoBaum}, {"repo(对照)", Repo}, {"two-loop(对照)", TwoLoop}} {
		for _, d := range []float64{0.02, 0.05, 0.10} {
			cfg := base()
			cfg.Mode = o.m
			cfg.Mu = tan + d/2
			cfg.MuS = tan + d/2
			cfg.MuK = tan - d/2
			st, frames := run(cfg, true)
			var mxdx, mxdy float64
			for i, fr := range frames {
				if i < 10 {
					continue
				}
				if a := math.Abs(fr.Dx); a > mxdx {
					mxdx = a
				}
				if a := math.Abs(fr.Dy); a > mxdy {
					mxdy = a
				}
			}
			fmt.Printf("%-12s %-6.2f %-10.6f %-10.6f %-10d %-10d\n",
				o.name, d, mxdx, mxdy, st.Lost, st.Toggles)
		}
	}
}

func base() Config {
	th := 26.565051177 * math.Pi / 180
	return Config{
		Theta: th, G: 9.8, Dt: 1.0 / 60, Iters: 8, Frames: 600,
		Beta: 0.2, Slop: 1e-3,
	}
}

func main() {
	section := flag.String("section", "all", "all|s1|s2|s3|s4")
	flag.Parse()
	fmt.Printf("θ=26.565051°, tanθ=%.6f, g=9.8, dt=1/60, iters=8, muS/muK 对称跨在 tanθ 两侧\n", math.Tan(26.565051177*math.Pi/180))
	switch *section {
	case "s1":
		regimeTable()
	case "s2":
		traceTable()
	case "s3":
		intervalTable()
	case "s4":
		fixTable()
	case "s5":
		extraMain()
	case "grid":
		grid()
	case "fix":
		fixes()
	case "ratio":
		ratioMain()
	default:
		regimeTable()
		traceTable()
		intervalTable()
		fixTable()
	}
}
