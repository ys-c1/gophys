// Package main 是确定性/参数平面实验的可复现入口。
//
// 场景（自下而上）：
//
//	body 0：静态地面，圆心 (0,-1)，半径 1，顶面 y=0
//	body 1：B，圆心 (0,1)，半径 1，质量 1
//	body 2：A，圆心 (AX,AY)，半径 1，质量 = 质量比 MU（相对 B）
//
// 参数平面两维：质量比 MU × 摩擦系数 FRIC。
//
// 用法：
//
//	go run ./analysis/determinism verify   // 出厂求解器逐位确定性核查
//	go run ./analysis/determinism grid     // 九宫格扫描
//	go run ./analysis/determinism four     // 四组参数：区域内 3 + 边界 1
//	go run ./analysis/determinism scan     // 沿两维细扫，定位接触数变化边界
//
// 说明：本程序的“顺序变体”（forward/reverse/random 接触遍历）是对
// internal/solver 的逐位复刻（已与 api.Step 做 0 ulp 校验），仅用于把
// “接触求解顺序”当作可控变量；出厂求解器本身固定 i<j 顺序，不暴露该旋钮。
package main

import (
	"flag"
	"fmt"
	"math"
	"math/rand"
	"os"

	"gophys/api"
)

const (
	ax0   = 0.05 // A 的横向偏移（决定是否与 B、地面同时接触）
	ay0   = 2.0  // A 的初始高度
	steps = 240
	dt    = 1.0 / 60
	iters = 8
	g     = -9.8
)

// ---------- 与 internal/model、internal/collide 逐位一致的复刻 ----------

// lenExact 与 model.Vec2.Len 一致：牛顿迭代 32 次，x<=0 返回 0。
func lenExact(a, b float64) float64 {
	dot := a*a + b*b
	if dot <= 0 {
		return 0
	}
	z := dot
	for i := 0; i < 32; i++ {
		z = 0.5 * (z + dot/z)
	}
	return z
}

type contact struct {
	a, b          int
	nx, ny, depth float64
}

// detect 与 solver.Step 内部的接触检测一致（i<j 顺序；法向用倒数乘法）。
func detect(bs []api.Body) []contact {
	var cs []contact
	for i := 0; i < len(bs); i++ {
		for j := i + 1; j < len(bs); j++ {
			p, q := bs[i], bs[j]
			dx, dy := q.Pos.X-p.Pos.X, q.Pos.Y-p.Pos.Y
			d := lenExact(dx, dy)
			sum := p.Radius + q.Radius
			if d >= sum {
				continue
			}
			nx, ny := 1.0, 0.0
			if d > 1e-12 {
				inv := 1 / d
				nx, ny = dx*inv, dy*inv
			}
			cs = append(cs, contact{i, j, nx, ny, sum - d})
		}
	}
	return cs
}

// resolveOne 与 solver.resolve 逐位一致。
func resolveOne(bs []api.Body, c contact, restitution, friction float64) {
	a, b := &bs[c.a], &bs[c.b]
	n := api.Vec2{X: c.nx, Y: c.ny}
	vn := b.Vel.Sub(a.Vel).Dot(n)
	if vn > 0 {
		return
	}
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return
	}
	jt := -(1 + restitution) * vn / invSum
	imp := n.Scale(jt)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	}
	t := api.Vec2{X: -n.Y, Y: n.X}
	jt2 := -b.Vel.Sub(a.Vel).Dot(t) / invSum
	maxF := friction * jt
	if jt2 > maxF {
		jt2 = maxF
	}
	if jt2 < -maxF {
		jt2 = -maxF
	}
	imp2 := t.Scale(jt2)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp2.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp2.Scale(b.InvMass))
	}
	corr := n.Scale(c.depth * 0.5 / invSum)
	if !a.Static {
		a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
	}
	if !b.Static {
		b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
	}
}

// ---------- 场景与运行 ----------

func build(mu, fric float64, ax, ay float64) *api.World {
	opt := api.DefaultOptions()
	opt.Friction = fric
	opt.GravityY = g
	w, err := api.NewWorld(opt)
	if err != nil {
		panic(err)
	}
	w.AddBody(api.Vec2{X: 0, Y: -1}, 1, -1)
	w.AddBody(api.Vec2{X: 0, Y: 1}, 1, 1)
	w.AddBody(api.Vec2{X: ax, Y: ay}, 1, mu)
	return w
}

type run struct {
	pos      []api.Vec2
	contacts int // 全程同时存在的最大接触数
	coupled  int // 某动态体在同一步参与 >=2 接触的步数
	last     int // 末步接触数
}

// shipped 直接调用出厂求解器。
func shipped(mu, fric float64) run {
	w := build(mu, fric, ax0, ay0)
	opt := api.DefaultOptions()
	opt.Friction = fric
	opt.GravityY = g
	r := run{}
	for i := 0; i < steps; i++ {
		n, err := api.Step(w, opt, dt)
		if err != nil {
			panic(err)
		}
		if n > r.contacts {
			r.contacts = n
		}
		r.last = n
	}
	r.pos = snapshot(w)
	return r
}

// orderMode：0=正向（与出厂一致），1=反向，2=随机(seed)
func replica(mu, fric float64, mode int, seed int64) run {
	w := build(mu, fric, ax0, ay0)
	bs := w.Bodies
	r := run{}
	var rng *rand.Rand
	if mode == 2 {
		rng = rand.New(rand.NewSource(seed))
	}
	for i := 0; i < steps; i++ {
		for k := range bs {
			if bs[k].Static {
				continue
			}
			bs[k].Vel = bs[k].Vel.Add(w.Gravity.Scale(dt))
		}
		cs := detect(bs)
		if len(cs) > r.contacts {
			r.contacts = len(cs)
		}
		r.last = len(cs)
		if hasCoupledDynamic(bs, cs) {
			r.coupled++
		}
		for it := 0; it < iters; it++ {
			switch mode {
			case 0:
				for _, c := range cs {
					resolveOne(bs, c, 0, fric)
				}
			case 1:
				for q := len(cs) - 1; q >= 0; q-- {
					resolveOne(bs, cs[q], 0, fric)
				}
			case 2:
				for _, k := range rng.Perm(len(cs)) {
					resolveOne(bs, cs[k], 0, fric)
				}
			}
		}
		for k := range bs {
			if bs[k].Static {
				continue
			}
			bs[k].Pos = bs[k].Pos.Add(bs[k].Vel.Scale(dt))
		}
	}
	r.pos = snapshot(w)
	return r
}

func hasCoupledDynamic(bs []api.Body, cs []contact) bool {
	deg := make([]int, len(bs))
	for _, c := range cs {
		deg[c.a]++
		deg[c.b]++
	}
	for i, d := range deg {
		if d >= 2 && !bs[i].Static {
			return true
		}
	}
	return false
}

func snapshot(w *api.World) []api.Vec2 {
	out := make([]api.Vec2, len(w.Bodies))
	for i, b := range w.Bodies {
		out[i] = b.Pos
	}
	return out
}

// ---------- 指标 ----------

// relPct 是位置差的相对百分比：100*|p2-p1|/|p1|。
func relPct(a, b api.Vec2) float64 {
	return 100 * lenExact(a.X-b.X, a.Y-b.Y) / math.Max(lenExact(b.X, b.Y), 1e-9)
}

// maxRel 返回所有体中的最大相对百分比。
func maxRel(a, b []api.Vec2) float64 {
	m := 0.0
	for i := range a {
		if v := relPct(a[i], b[i]); v > m {
			m = v
		}
	}
	return m
}

func sameBits(a, b []api.Vec2) bool {
	for i := range a {
		if math.Float64bits(a[i].X) != math.Float64bits(b[i].X) ||
			math.Float64bits(a[i].Y) != math.Float64bits(b[i].Y) {
			return false
		}
	}
	return true
}

// orderSpread：以正向为基准，取反向 + 8 个随机顺序中的最大相对差。
func orderSpread(mu, fric float64) (spread float64) {
	base := replica(mu, fric, 0, 0)
	spread = maxRel(replica(mu, fric, 1, 0).pos, base.pos)
	for seed := int64(1); seed <= 8; seed++ {
		if v := maxRel(replica(mu, fric, 2, seed).pos, base.pos); v > spread {
			spread = v
		}
	}
	return spread
}

// ---------- 子命令 ----------

func main() {
	mode := flag.String("mode", "grid", "verify|grid|four|scan")
	flag.Parse()

	mus := []float64{0.5, 1, 2}
	frics := []float64{0.1, 0.5, 0.9}

	switch *mode {
	case "verify":
		verify(mus, frics)
	case "grid":
		grid(mus, frics)
	case "four":
		four()
	case "scan":
		scan()
	default:
		fmt.Fprintln(os.Stderr, "unknown mode:", *mode)
		os.Exit(2)
	}
}

// verify 核查出厂求解器的逐位确定性，并量化 1 ulp 参数扰动的敏感度。
func verify(mus, frics []float64) {
	bad := 0
	for _, mu := range mus {
		for _, fric := range frics {
			ref := shipped(mu, fric)
			for rep := 0; rep < 100; rep++ {
				if !sameBits(shipped(mu, fric).pos, ref.pos) {
					bad++
				}
			}
		}
	}
	fmt.Println("# A. 出厂求解器、同参数、独立重建世界、重复 100 次")
	fmt.Printf("九宫格 × 100 次对照：逐位不一致 = %d / %d\n\n", bad, len(mus)*len(frics)*100)

	fmt.Println("# B. 1 ulp 参数扰动的末态相对差（说明“改一个参数后的微小差别”是参数敏感度，不是非确定性）")
	fmt.Printf("%-6s %-6s %-10s %-10s %-10s %-10s\n", "mu", "fric", "dmu=+1ulp%", "dmu=-1ulp%", "dfric=+1ulp%", "dfric=-1ulp%")
	for _, mu := range mus {
		for _, fric := range frics {
			ref := shipped(mu, fric)
			pMuUp := perturb(mu, fric, 1, 0)
			pMuDn := perturb(mu, fric, -1, 0)
			pFrUp := perturb(mu, fric, 0, 1)
			pFrDn := perturb(mu, fric, 0, -1)
			_ = ref
			fmt.Printf("%-6g %-6g %-10.6f %-10.6f %-10.6f %-10.6f\n",
				mu, fric, pMuUp, pMuDn, pFrUp, pFrDn)
		}
	}
}

// perturb 把指定参数平移 n 个 ulp，返回末态相对参考的最大位置差（%）。
func perturb(mu, fric float64, dmu, dfric int64) float64 {
	m := mu
	f := fric
	if dmu != 0 {
		m = math.Float64frombits(uint64(int64(math.Float64bits(m)) + dmu))
	}
	if dfric != 0 {
		f = math.Float64frombits(uint64(int64(math.Float64bits(f)) + dfric))
	}
	ref := shipped(mu, fric)
	cur := shipped(m, f)
	return maxRel(cur.pos, ref.pos)
}

// grid 扫九宫格：同参数两次 vs 顺序变体。
func grid(mus, frics []float64) {
	fmt.Println("# C. 九宫格：质量比 MU × 摩擦系数 FRIC（AX=0.05, AY=2.0, 240 步, dt=1/60）")
	fmt.Printf("%-5s %-5s %-6s %-9s %-7s %-12s %-14s %-10s\n",
		"MU", "FRIC", "最大接触", "耦合步数", "末步接触", "同参数两次%", "顺序变体最大%", "区域")
	for _, mu := range mus {
		for _, fric := range frics {
			// 统计量取自正向复刻；断言它与出厂求解器逐位一致。
			stat := replica(mu, fric, 0, 0)
			r1 := shipped(mu, fric)
			r2 := shipped(mu, fric)
			if !sameBits(stat.pos, r1.pos) {
				panic("复刻与出厂求解器不一致")
			}
			spread := orderSpread(mu, fric)
			zone := "区域内"
			if r1.contacts >= 2 {
				zone = "边界"
			}
			fmt.Printf("%-5g %-5g %-6d %-9d %-7d %-12.6f %-14.6f %-10s\n",
				mu, fric, r1.contacts, stat.coupled, r1.last, maxRel(r2.pos, r1.pos), spread, zone)
		}
	}
	fmt.Println()
	fmt.Println("说明：'同参数两次'用出厂求解器（顺序固定），恒为 0.000000%（逐位相同）。")
	fmt.Println("'顺序变体最大%'把接触遍历顺序当变量（正向 vs 反向 + 8 个随机种子），取所有体的最大相对百分比。")
	fmt.Println("区域 = 全程最多 1 个接触（任何顺序等价，浮点累加顺序无关）；边界 = 接触数升到 2，共享动态体使顺序与累加开始起作用。")
}

// four 四组：区域内 3 + 边界 1，逐体列出两次运行的位置与相对差。
func four() {
	type p struct {
		name string
		mu   float64
		fric float64
	}
	groups := []p{
		{"P1 区域内", 1, 0.1},
		{"P2 区域内", 1, 0.5},
		{"P3 区域内", 2, 0.9},
		{"P4 边界上", 0.5, 0.5},
	}
	fmt.Println("# D. 四组参数：各跑两次")
	fmt.Println("#    '两次(同序)' = 出厂求解器跑两遍（接触顺序固定，逐位比较）")
	fmt.Println("#    '两次(变序)' = 正向顺序 vs 反向顺序（把任务所述“接触求解顺序”当变量）")
	for _, gp := range groups {
		stat := replica(gp.mu, gp.fric, 0, 0)
		r1 := shipped(gp.mu, gp.fric)
		r2 := shipped(gp.mu, gp.fric)
		if !sameBits(stat.pos, r1.pos) {
			panic("复刻与出厂求解器不一致")
		}
		rr := replica(gp.mu, gp.fric, 1, 0)
		zone := "区域内"
		if r1.contacts >= 2 {
			zone = "边界"
		}
		fmt.Printf("\n%s  MU=%g FRIC=%g  最大接触=%d 耦合步数=%d 末步接触=%d\n",
			gp.name, gp.mu, gp.fric, r1.contacts, stat.coupled, r1.last)
		_ = zone
		fmt.Printf("  %-8s %-26s %-26s %-14s %-14s\n", "体", "运行1 位置", "运行2 位置", "两次(同序)%", "两次(变序)%")
		for i := range r1.pos {
			fmt.Printf("  body%-3d (%9.6f,%9.6f)       (%9.6f,%9.6f)       %-14.9f %-14.9f\n",
				i, r1.pos[i].X, r1.pos[i].Y, r2.pos[i].X, r2.pos[i].Y,
				relPct(r2.pos[i], r1.pos[i]), relPct(rr.pos[i], r1.pos[i]))
		}
		fmt.Printf("  最大相对差  同序=%.9f%%   变序=%.9f%%\n",
			maxRel(r2.pos, r1.pos), maxRel(rr.pos, r1.pos))
	}
}

// scan 沿两维细扫，定位接触数由 1 升到 2 的边界。
func scan() {
	fmt.Println("# E. 细扫：接触数（最大）与末步接触数随参数变化（AX=0.05, AY=2.0）")
	fmt.Printf("%-5s %-5s %-8s %-9s %-9s %-10s\n", "MU", "FRIC", "最大接触", "耦合步数", "末步接触", "顺序变体%")
	for mu := 0.2; mu <= 2.001; mu += 0.1 {
		for _, fric := range []float64{0.1, 0.5, 0.9} {
			r := replica(mu, fric, 0, 0)
			sp := orderSpread(mu, fric)
			fmt.Printf("%-5.2f %-5g %-8d %-9d %-9d %-10.6f\n", mu, fric, r.contacts, r.coupled, r.last, sp)
		}
	}
	fmt.Println()
	fmt.Printf("%-8s %-9s %-9s %-10s\n", "FRIC", "最大接触", "耦合步数", "顺序变体%")
	for fric := 0.0; fric <= 0.9001; fric += 0.1 {
		r := replica(0.5, fric, 0, 0)
		sp := orderSpread(0.5, fric)
		fmt.Printf("%-8.2f %-9d %-9d %-10.6f\n", fric, r.contacts, r.coupled, sp)
	}
}
