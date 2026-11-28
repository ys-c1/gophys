// 最终核对：单调深度（wedge）下，编号顺序 vs 深度优先（无并列、无浮点歧义），
// 弹性与非弹性，三种初速度，输出虚假速度与修正后残差（一个数）。
package main

import (
	"fmt"
	"math"

	"gophys/internal/collide"
	"gophys/internal/model"
)

const balls = 5

// wedge：深度沿 +x 单调递减 0.20/0.10/0.05/0.03，深度优先与链顺序完全一致且无并列。
var wedge = []float64{0, 1.8, 3.7, 5.65, 7.62}

func buildAt(pos []float64, v0 float64) *model.World {
	w := &model.World{}
	for i := 0; i < balls; i++ {
		v := 0.0
		if i == 0 {
			v = v0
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

// indexOrder：生产代码顺序（i<j 双层循环）。
func indexOrder(cs []model.Contact) []model.Contact { return append([]model.Contact(nil), cs...) }

// depthFirst：深度从深到浅。wedge 下与 indexOrder 同序；这里显式排序以模拟生产修复。
func depthFirst(cs []model.Contact) []model.Contact {
	out := append([]model.Contact(nil), cs...)
	for i := 0; i < len(out); i++ {
		for j := i + 1; j < len(out); j++ {
			if out[j].Depth > out[i].Depth {
				out[i], out[j] = out[j], out[i]
			}
		}
	}
	return out
}

// 构造一个被深度排序打乱的反例顺序，用于复现「最后接触先结算」的病态。
// 这里用与深度相反的链尾优先顺序，模拟编号顺序在别的几何下的错误。
func reversed(cs []model.Contact) []model.Contact {
	out := indexOrder(cs)
	for i, j := 0, len(out)-1; i < j; i, j = i+1, j-1 {
		out[i], out[j] = out[j], out[i]
	}
	return out
}

func sweep(w *model.World, cs []model.Contact, e float64) {
	for _, c := range cs {
		a, b := &w.Bodies[c.A], &w.Bodies[c.B]
		vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
		if vn > 0 {
			continue
		}
		invSum := a.InvMass + b.InvMass
		jt := -(1 + e) * vn / invSum
		imp := c.Normal.Scale(jt)
		a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
		b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	}
}

func vx(w *model.World) []float64 {
	v := make([]float64, balls)
	for i, b := range w.Bodies {
		v[i] = b.Vel.X
	}
	return v
}

// residual：中间三球相对「应静止」的偏离，一个数（最大绝对速度，格/秒）。
func residual(v []float64) float64 {
	m := 0.0
	for i := 1; i <= 3; i++ {
		if a := math.Abs(v[i]); a > m {
			m = a
		}
	}
	return m
}

func spuriousSum(v []float64) float64 {
	s := 0.0
	for i := 1; i <= 3; i++ {
		s += math.Abs(v[i])
	}
	return s
}

func main() {
	fmt.Println("深度轮廓（格）: d01=0.20 d12=0.10 d23=0.05 d34=0.03，沿链单调递减")
	fmt.Println("深度优先顺序 = 链顺序 [01 12 23 34]；反例顺序 = [34 23 12 01]（最后接触先结算）")
	fmt.Println()

	for _, e := range []float64{1, 0} {
		fmt.Printf("================ e=%v ================\n", e)
		fmt.Printf("%-4s | %-28s | %-12s %-12s | %-28s | %-12s\n",
			"v0", "病态顺序 v[1..3]", "虚假速度和", "残差(max)", "深度优先 v[1..3]", "修正残差")
		for _, v0 := range []float64{1, 2, 3} {
			wb := buildAt(wedge, v0)
			sweep(wb, reversed(detect(wb)), e)
			vb := vx(wb)

			wd := buildAt(wedge, v0)
			sweep(wd, depthFirst(detect(wd)), e)
			vd := vx(wd)

			fmt.Printf("%-4.0f | %+8.4f %+8.4f %+8.4f | %12.6f %12.2e | %+8.4f %+8.4f %+8.4f | %12.2e\n",
				v0, vb[1], vb[2], vb[3], spuriousSum(vb), residual(vb),
				vd[1], vd[2], vd[3], residual(vd))
			fmt.Printf("     病态全速度=[%+.4f %+.4f %+.4f %+.4f %+.4f]  深度优先全速度=[%+.4f %+.4f %+.4f %+.4f %+.4f]\n",
				vb[0], vb[1], vb[2], vb[3], vb[4], vd[0], vd[1], vd[2], vd[3], vd[4])
		}
		fmt.Println()
	}

	// 解析公式核对：等质量 e=0、链顺序单次扫掠，v_k = v0 / 2^(k+1)。
	fmt.Println("解析核对 e=0 链顺序: v0=2 -> 期望 [1.0 0.5 0.25 0.125 0.125]")
	w := buildAt(wedge, 2)
	sweep(w, depthFirst(detect(w)), 0)
	fmt.Printf("实测 = [%.4f %.4f %.4f %.4f %.4f]\n", vx(w)[0], vx(w)[1], vx(w)[2], vx(w)[3], vx(w)[4])
}
