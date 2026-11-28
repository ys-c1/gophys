// Package solver 做顺序冲量求解，只处理法向与切向摩擦。
package solver

import (
	"math"

	"gophys/internal/collide"
	"gophys/internal/model"
)

// Step 推进一步，返回本步产生的接触数。
func Step(w *model.World, dt float64, iters int, restitution, friction float64) int {
	n, _ := step(w, dt, iters, restitution, friction, 0, nil)
	return n
}

// StepTol 与 Step 相同，但当一轮扫描中最大速度修正量低于 tol 时提前退出，
// 返回接触数与实际执行的迭代轮数。tol 不大于零时退化为固定迭代。
func StepTol(w *model.World, dt float64, iters int, restitution, friction, tol float64) (int, int) {
	return step(w, dt, iters, restitution, friction, tol, nil)
}

// StepTrace 与 StepTol 相同，但记录每轮扫描的残差（最大速度修正量），
// 供收敛公比拟合用。
func StepTrace(w *model.World, dt float64, iters int, restitution, friction, tol float64) (int, int, []float64) {
	var trace []float64
	n, used := step(w, dt, iters, restitution, friction, tol, &trace)
	return n, used, trace
}

func step(w *model.World, dt float64, iters int, restitution, friction, tol float64, trace *[]float64) (int, int) {
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Vel = w.Bodies[i].Vel.Add(w.Gravity.Scale(dt))
	}
	contacts := make([]model.Contact, 0, 16)
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j)
			if !ok {
				continue
			}
			contacts = append(contacts, c)
		}
	}
	used := 0
	for it := 0; it < iters; it++ {
		maxDv := 0.0
		for _, c := range contacts {
			if dv := resolve(w, c, restitution, friction); dv > maxDv {
				maxDv = dv
			}
		}
		used++
		if trace != nil {
			*trace = append(*trace, maxDv)
		}
		if tol > 0 && maxDv < tol {
			break
		}
	}
	// 位置修正每步一次，只处理一半穿透，避免抖动；
	// 不能放在迭代循环里，否则修正总量随迭代轮数翻倍。
	for _, c := range contacts {
		a := &w.Bodies[c.A]
		b := &w.Bodies[c.B]
		invSum := a.InvMass + b.InvMass
		if invSum <= 0 {
			continue
		}
		corr := c.Normal.Scale(c.Depth * 0.5 / invSum)
		if !a.Static {
			a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
		}
		if !b.Static {
			b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
		}
	}
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
	return len(contacts), used
}

// resolve 解一次接触的速度冲量，返回本轮施加的最大速度修正量（速度单位）。
func resolve(w *model.World, c model.Contact, restitution, friction float64) float64 {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	rv := b.Vel.Sub(a.Vel)
	vn := rv.Dot(c.Normal)
	if vn > 0 {
		return 0
	}
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return 0
	}
	jt := -(1 + restitution) * vn / invSum
	imp := c.Normal.Scale(jt)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	}
	tangent := model.Vec2{X: -c.Normal.Y, Y: c.Normal.X}
	vt := b.Vel.Sub(a.Vel).Dot(tangent)
	jt2 := -vt / invSum
	maxF := friction * jt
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
	maxInv := a.InvMass
	if b.InvMass > maxInv {
		maxInv = b.InvMass
	}
	return (math.Abs(jt) + math.Abs(jt2)) * maxInv
}
