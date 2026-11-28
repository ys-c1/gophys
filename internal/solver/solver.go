// Package solver 做顺序冲量求解，只处理法向与切向摩擦。
package solver

import (
	"gophys/internal/collide"
	"gophys/internal/model"
)

// Step 推进一步，返回本步产生的接触数。
//
// 积分采用速度 Verlet（kick-drift-kick），对位置相关力（含恒重力）为二阶，
// 自由飞行/谐振子位置误差 O(h²)；接触冲量在漂移后的位置上施加：
//
//	v += 0.5·a(x)·h        半步（旧位置加速度）
//	x += v·h               漂移
//	（检测接触 → 迭代冲量修正 v → 一次位置修正）
//	v += 0.5·a(x')·h       半步（新位置加速度）
func Step(w *model.World, dt float64, iters int, restitution, friction float64) int {
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		a := w.AccelAt(i, w.Bodies[i].Pos)
		w.Bodies[i].Vel = w.Bodies[i].Vel.Add(a.Scale(0.5 * dt))
	}
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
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
	// 迭代只做速度冲量；顺序冲量的约束残差随迭代次数指数衰减。
	for it := 0; it < iters; it++ {
		for _, c := range contacts {
			resolveVelocity(w, c, restitution, friction)
		}
	}
	// 位置修正每步只做一次（Baumgarte 式 50% 限位），不随迭代重复施加，
	// 否则多接触链会在高迭代下过修正发散。
	for _, c := range contacts {
		resolvePosition(w, c)
	}
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		a := w.AccelAt(i, w.Bodies[i].Pos)
		w.Bodies[i].Vel = w.Bodies[i].Vel.Add(a.Scale(0.5 * dt))
	}
	return len(contacts)
}

func resolveVelocity(w *model.World, c model.Contact, restitution, friction float64) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	rv := b.Vel.Sub(a.Vel)
	vn := rv.Dot(c.Normal)
	if vn > 0 {
		return
	}
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return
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
}

// resolvePosition 做一次 50% 限位的位置修正，把穿透推开。
func resolvePosition(w *model.World, c model.Contact) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 || c.Depth <= 0 {
		return
	}
	corr := c.Normal.Scale(c.Depth * 0.5 / invSum)
	if !a.Static {
		a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
	}
	if !b.Static {
		b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
	}
}
