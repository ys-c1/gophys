// 五球牛顿摆实验：对比「按编号顺序」与「按接触深度从深到浅」两种求解顺序。
// 复用生产代码的 model/collide，求解器在本文件内重写以便控制接触顺序与观察量。
package main

import (
	"fmt"
	"sort"

	"gophys/internal/collide"
	"gophys/internal/model"
)

const balls = 5

// buildWorld 建一排半径 r、质量 m 的球，中心间距 spacing，球 0 带初速度 v0。
func buildWorld(spacing, r, m, v0 float64) *model.World {
	pos := make([]float64, balls)
	for i := range pos {
		pos[i] = float64(i) * spacing
	}
	return buildWorldAt(pos, r, m, v0)
}

// buildWorldAt 用给定中心位置建球。
func buildWorldAt(pos []float64, r, m, v0 float64) *model.World {
	w := &model.World{}
	for i := 0; i < balls; i++ {
		v := 0.0
		if i == 0 {
			v = v0
		}
		w.Bodies = append(w.Bodies, model.Body{
			Pos:     model.Vec2{X: pos[i]},
			Vel:     model.Vec2{X: v},
			Mass:    m,
			InvMass: 1 / m,
			Radius:  r,
		})
	}
	return w
}

func detect(w *model.World) []model.Contact {
	var cs []model.Contact
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			if c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j); ok {
				cs = append(cs, c)
			}
		}
	}
	return cs
}

// orderMode: "index" 按编号（生产顺序），"depth" 按深度从深到浅（等深用编号兜底，确定性）。
func order(cs []model.Contact, mode string) []model.Contact {
	out := append([]model.Contact(nil), cs...)
	if mode == "depth" {
		sort.SliceStable(out, func(i, j int) bool {
			if out[i].Depth != out[j].Depth {
				return out[i].Depth > out[j].Depth
			}
			if out[i].A != out[j].A {
				return out[i].A < out[j].A
			}
			return out[i].B < out[j].B
		})
	}
	return out
}

// resolveNormal 只做法向冲量（一维场景摩擦无贡献），返回本接触冲量与是否跳过。
func resolveNormal(w *model.World, c model.Contact, e float64) (jt float64, skipped bool) {
	a, b := &w.Bodies[c.A], &w.Bodies[c.B]
	vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
	if vn > 0 {
		return 0, true
	}
	invSum := a.InvMass + b.InvMass
	jt = -(1 + e) * vn / invSum
	imp := c.Normal.Scale(jt)
	a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	return jt, false
}

// positionalCorrection 与生产代码一致：每个接触各自推一半穿透。
func positionalCorrection(w *model.World, c model.Contact) {
	a, b := &w.Bodies[c.A], &w.Bodies[c.B]
	invSum := a.InvMass + b.InvMass
	corr := c.Normal.Scale(c.Depth * 0.5 / invSum)
	a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
	b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
}

// step 推一帧：iters 轮扫掠，每轮按 mode 排序，可选位置修正，返回接触与冲量轨迹。
func step(w *model.World, dt, e float64, iters int, mode string, correct bool) ([]model.Contact, [][]string) {
	cs := detect(w)
	var log [][]string
	for it := 0; it < iters; it++ {
		var row []string
		for _, c := range order(cs, mode) {
			jt, skipped := resolveNormal(w, c, e)
			tag := fmt.Sprintf("%d%d:j=%.4f", c.A, c.B, jt)
			if skipped {
				tag = fmt.Sprintf("%d%d:skip", c.A, c.B)
			}
			row = append(row, tag)
		}
		log = append(log, row)
	}
	if correct {
		for _, c := range order(cs, mode) {
			positionalCorrection(w, c)
		}
	}
	for i := range w.Bodies {
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
	return cs, log
}

func vels(w *model.World) []float64 {
	v := make([]float64, balls)
	for i, b := range w.Bodies {
		v[i] = b.Vel.X
	}
	return v
}

func depths(cs []model.Contact) []float64 {
	d := make([]float64, balls-1)
	for _, c := range cs {
		d[c.A] = c.Depth
	}
	return d
}

func fmtVec(v []float64) string {
	s := "["
	for i, x := range v {
		if i > 0 {
			s += " "
		}
		s += fmt.Sprintf("%+.6f", x)
	}
	return s + "]"
}

// spurious 统计中间三球（编号 1,2,3）速度绝对值之和，即虚假速度的一个数。
func spurious(v []float64) float64 {
	s := 0.0
	for i := 1; i <= 3; i++ {
		s += abs(v[i])
	}
	return s
}

func abs(x float64) float64 {
	if x < 0 {
		return -x
	}
	return x
}

// runOne 单场景逐帧打印。
func runOne(name string, spacing, v0, dt, e float64, iters int, mode string, frames int, correct bool) {
	fmt.Printf("=== %s | spacing=%.3f v0=%.2f e=%.2f iters=%d order=%s correction=%v ===\n",
		name, spacing, v0, e, iters, mode, correct)
	w := buildWorld(spacing, 1, 1, v0)
	for f := 0; f < frames; f++ {
		cs, _ := step(w, dt, e, iters, mode, correct)
		fmt.Printf("frame %d: contacts=%d depths=%s v=%s spurious(mid3)=%.2e\n",
			f+1, len(cs), fmtVec(depths(cs)), fmtVec(vels(w)), spurious(vels(w)))
	}
	fmt.Println()
}

// runSweepTrace 单帧单次扫掠，打印每个接触的冲量与逐步速度，用于理论核对。
func runSweepTrace(name string, spacing, v0, e float64, mode string) {
	fmt.Printf("--- trace %s: spacing=%.3f v0=%.2f e=%.2f order=%s (1 sweep, no correction) ---\n",
		name, spacing, v0, e, mode)
	var w *model.World
	if name == "nonuniform" {
		// 间距 1.8/1.9/1.8/1.9 → 深度 0.2/0.1/0.2/0.1
		w = buildWorldAt([]float64{0, 1.8, 3.7, 5.5, 7.4}, 1, 1, v0)
	} else {
		w = buildWorld(spacing, 1, 1, v0)
	}
	cs, log := step(w, 1.0/60, e, 1, mode, false)
	fmt.Print("contact order:")
	for _, c := range order(cs, mode) {
		fmt.Printf(" %d%d(d=%.4f)", c.A, c.B, c.Depth)
	}
	fmt.Println()
	for it, row := range log {
		fmt.Printf("  sweep %d: %v\n", it, row)
	}
	fmt.Printf("  final v=%s spurious(mid3)=%.6f\n\n", fmtVec(vels(w)), spurious(vels(w)))
}

func main() {
	// A. 均匀重叠，单次扫掠：纯速度层面看求解顺序。
	for _, e := range []float64{0, 1} {
		for _, mode := range []string{"index", "depth"} {
			runSweepTrace("uniform-overlap", 1.9, 2.0, e, mode)
		}
	}

	// B. 非均匀深度，单次扫掠：index 与 depth 顺序真正不同。
	for _, e := range []float64{0, 1} {
		for _, mode := range []string{"index", "depth"} {
			runSweepTrace("nonuniform", 0, 2.0, e, mode)
		}
	}

	// C. 恰好相切（spacing=2r），逐帧建立接触，生产风格多帧。
	for _, e := range []float64{0, 1} {
		for _, mode := range []string{"index", "depth"} {
			runOne(fmt.Sprintf("touching e=%v", e), 2.0, 2.0, 1.0/60, e, 8, mode, 4, true)
		}
	}

	// D. 均匀重叠，生产参数多帧，定位虚假速度落在哪帧哪球。
	for _, mode := range []string{"index", "depth"} {
		runOne("overlap production-like", 1.9, 2.0, 1.0/60, 0, 8, mode, 5, true)
	}
}
