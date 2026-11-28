// 反向撞击：球 4（高编号端）向左撞静止的 0..3，弹性 e=1 单次扫掠。
// 原始写死的编号顺序 (01,12,23,34) 此时从「远离撞击端」开始结算；
// 深度排序则把撞击点（穿透最深的 34）排在最前。
package main

import (
	"fmt"
	"math"
	"sort"

	"gophys/internal/collide"
	"gophys/internal/model"
)

const balls = 5

// 球 4 在右、带 -v0 向左运动；间距沿 +x 缩小，使撞击端接触 34 穿透最深，
// 深度沿链 01->34 递增（0.03/0.05/0.10/0.20），深度排序会把 34 排最前。
func makeWorld(v0 float64) *model.World {
	pos := []float64{0, 1.97, 3.92, 5.82, 7.62} // 间距 1.97/1.95/1.90/1.80
	w := &model.World{}
	for i := 0; i < balls; i++ {
		v := 0.0
		if i == balls-1 {
			v = -v0
		}
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: pos[i]}, Vel: model.Vec2{X: v},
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

func robust(cs []model.Contact) []model.Contact {
	out := append([]model.Contact(nil), cs...)
	sort.SliceStable(out, func(i, j int) bool {
		di, dj := out[i].Depth, out[j].Depth
		sc := math.Max(1, math.Max(math.Abs(di), math.Abs(dj)))
		if math.Abs(di-dj) > 1e-9*sc {
			return di > dj
		}
		if out[i].A != out[j].A {
			return out[i].A < out[j].A
		}
		return out[i].B < out[j].B
	})
	return out
}

func sweep(w *model.World, cs []model.Contact, e float64) {
	for _, c := range cs {
		a, b := &w.Bodies[c.A], &w.Bodies[c.B]
		vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
		if vn > 0 {
			continue
		}
		J := -(1 + e) * vn / 2
		a.Vel.X -= J
		b.Vel.X += J
	}
}

func fs(w *model.World) string {
	s := "["
	for i, b := range w.Bodies {
		if i > 0 {
			s += " "
		}
		s += fmt.Sprintf("%+.3f", b.Vel.X)
	}
	return s + "]"
}

func midMax(w *model.World) float64 {
	m := 0.0
	for i := 1; i <= 3; i++ {
		if a := math.Abs(w.Bodies[i].Vel.X); a > m {
			m = a
		}
	}
	return m
}

func main() {
	for _, v0 := range []float64{1, 2, 3} {
		old := makeWorld(v0)
		cOld := detect(old) // 编号顺序
		sweep(old, cOld, 1)

		fix := makeWorld(v0)
		cFix := robust(detect(fix))
		sweep(fix, cFix, 1)

		fmt.Printf("v0=%.0f 右撞\n", v0)
		fmt.Printf("  旧(编号) 次序")
		for _, c := range cOld {
			fmt.Printf(" %d%d", c.A, c.B)
		}
		fmt.Printf(" v=%s 中间残差=%.2e\n", fs(old), midMax(old))
		fmt.Printf("  新(深度) 次序")
		for _, c := range cFix {
			fmt.Printf(" %d%d", c.A, c.B)
		}
		fmt.Printf(" v=%s 中间残差=%.2e\n", fs(fix), midMax(fix))
	}
}
