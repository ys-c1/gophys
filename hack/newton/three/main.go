// 三种次序的直接对比：
//
//	index      生产旧次序（编号 i<j）
//	naiveDepth 纯深度降序，无等深兜底（浮点等深会被打乱）
//	robustDepth 深度降序 + 容差等深按编号兜底（本次修复）
//
// 弹性单次扫掠 + 非弹性逐帧，定位虚假速度帧/球。
package main

import (
	"fmt"
	"math"
	"sort"

	"gophys/internal/collide"
	"gophys/internal/model"
)

const balls = 5

func makeWorld(v0 float64) *model.World {
	w := &model.World{}
	for i := 0; i < balls; i++ {
		v := 0.0
		if i == 0 {
			v = v0
		}
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: float64(i) * 1.9}, Vel: model.Vec2{X: v},
			Mass: 1, InvMass: 1, Radius: 1,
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

func naiveDepth(cs []model.Contact) []model.Contact {
	out := append([]model.Contact(nil), cs...)
	sort.SliceStable(out, func(i, j int) bool { return out[i].Depth > out[j].Depth })
	return out
}

func robustDepth(cs []model.Contact) []model.Contact {
	out := append([]model.Contact(nil), cs...)
	sort.SliceStable(out, func(i, j int) bool {
		di, dj := out[i].Depth, out[j].Depth
		scale := math.Max(1.0, math.Max(math.Abs(di), math.Abs(dj)))
		if math.Abs(di-dj) > 1e-9*scale {
			return di > dj
		}
		if out[i].A != out[j].A {
			return out[i].A < out[j].A
		}
		return out[i].B < out[j].B
	})
	return out
}

func indexOrder(cs []model.Contact) []model.Contact { return append([]model.Contact(nil), cs...) }

func resolve(w *model.World, c model.Contact, e float64, doCorr bool) {
	a, b := &w.Bodies[c.A], &w.Bodies[c.B]
	vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
	if vn > 0 {
		return
	}
	invSum := a.InvMass + b.InvMass
	jt := -(1 + e) * vn / invSum
	imp := c.Normal.Scale(jt)
	a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	if doCorr {
		corr := c.Normal.Scale(c.Depth * 0.5 / invSum)
		a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
		b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
	}
}

func step(w *model.World, dt, e float64, iters int, ord []model.Contact, doCorr bool) {
	for it := 0; it < iters; it++ {
		for _, c := range ord {
			resolve(w, c, e, doCorr)
		}
	}
	for i := range w.Bodies {
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
}

func vx(w *model.World) []float64 {
	v := make([]float64, balls)
	for i, b := range w.Bodies {
		v[i] = b.Vel.X
	}
	return v
}

func midRes(v []float64) float64 {
	m := 0.0
	for i := 1; i <= 3; i++ {
		if a := math.Abs(v[i]); a > m {
			m = a
		}
	}
	return m
}

func seq(cs []model.Contact) string {
	s := ""
	for _, c := range cs {
		s += fmt.Sprintf("%d%d ", c.A, c.B)
	}
	return s
}

func fs(v []float64) string {
	s := "["
	for i, x := range v {
		if i > 0 {
			s += " "
		}
		s += fmt.Sprintf("%+.3f", x)
	}
	return s + "]"
}

func main() {
	orders := []struct {
		name string
		fn   func([]model.Contact) []model.Contact
	}{
		{"index(旧)", indexOrder}, {"naiveDepth", naiveDepth}, {"robustDepth(修复)", robustDepth},
	}

	fmt.Println("############ 弹性 e=1 单次扫掠，均匀重叠，三种初速度 ############")
	for _, v0 := range []float64{1, 2, 3} {
		for _, o := range orders {
			w := makeWorld(v0)
			cs := o.fn(detect(w))
			step(w, 1.0/60, 1, 1, cs, false)
			fmt.Printf("v0=%.0f %-16s 次序[%s] v=%s 中间残差=%.2e\n",
				v0, o.name, seq(cs), fs(vx(w)), midRes(vx(w)))
		}
		fmt.Println()
	}

	fmt.Println("############ 非弹性 e=0 逐帧（8 迭代+位置修正），v0=2，定位帧/球 ############")
	for _, o := range orders {
		w := makeWorld(2)
		fmt.Printf("--- %s ---\n", o.name)
		for f := 1; f <= 5; f++ {
			cs := o.fn(detect(w))
			step(w, 1.0/60, 0, 8, cs, true)
			v := vx(w)
			var bad []int
			for i := 1; i <= 3; i++ {
				if math.Abs(v[i]-0.4) > 1e-3 { // 共速目标 0.4
					bad = append(bad, i)
				}
			}
			note := "中间三球已达共速 0.4"
			if len(bad) > 0 {
				note = fmt.Sprintf("偏离共速的球=%v", bad)
			}
			fmt.Printf("  帧%d v=%s %s\n", f, fs(v), note)
		}
		fmt.Println()
	}
}
