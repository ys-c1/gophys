// Package solver 做顺序冲量求解，只处理法向与切向摩擦。
package solver

import (
	"gophys/internal/collide"
	"gophys/internal/model"
)

// MuFunc 按切向相对速度返回摩擦系数，nil 表示退化为常数摩擦。
type MuFunc func(vt float64) float64

// Step 推进一步，返回本步产生的接触数，使用常数摩擦系数。
func Step(w *model.World, dt float64, iters int, restitution, friction float64) int {
	return StepCurve(w, dt, iters, restitution, friction, nil)
}

// StepCurve 推进一步，返回本步产生的接触数。
// mu 非 nil 时摩擦系数按当前切向相对速度逐接触取值，否则用 baseFriction。
func StepCurve(w *model.World, dt float64, iters int, restitution, baseFriction float64, mu MuFunc) int {
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Vel = w.Bodies[i].Vel.Add(w.Gravity.Scale(dt))
	}
	contacts := detect(w)
	// 顺序冲量迭代只改速度，不碰位置，避免陈旧接触法线把切向位移推回去。
	for it := 0; it < iters; it++ {
		for _, c := range contacts {
			resolveImpulse(w, c, dt, restitution, baseFriction, mu)
		}
	}
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
	// 位置修正（Baumgarte）在帧末按当前几何重新检测，每个接触只修正一次，
	// 总共处理一半穿透以避免过冲导致接触断续。
	corrected := detect(w)
	for _, c := range corrected {
		resolvePosition(w, c, 0.5)
	}
	return len(contacts)
}

func detect(w *model.World) []model.Contact {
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
	return contacts
}

func resolveImpulse(w *model.World, c model.Contact, dt, restitution, baseFriction float64, mu MuFunc) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return
	}
	rv := b.Vel.Sub(a.Vel)
	vn := rv.Dot(c.Normal)
	// 法向冲量只在闭合时施加（jt>=0）；静接触 vn≈0 时 jt 为零但接触仍存续。
	jt := 0.0
	if vn < 0 {
		jt = -(1 + restitution) * vn / invSum
		imp := c.Normal.Scale(jt)
		if !a.Static {
			a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
		}
		if !b.Static {
			b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
		}
	}
	// 切向摩擦在接触存续期间始终施加。动接触用本帧法向冲量钳位；
	// 静接触（jt=0）改用法向载荷冲量 N*dt 估计，否则静摩擦会完全失效。
	tangent := model.Vec2{X: -c.Normal.Y, Y: c.Normal.X}
	vt := b.Vel.Sub(a.Vel).Dot(tangent)
	friction := baseFriction
	if mu != nil {
		friction = mu(vt)
	}
	loadImpulse := jt
	if loadImpulse == 0 {
		loadImpulse = normalLoadImpulse(w, a, b, c.Normal, dt)
	}
	jt2 := -vt / invSum
	maxF := friction * loadImpulse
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

func resolvePosition(w *model.World, c model.Contact, factor float64) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return
	}
	corr := c.Normal.Scale(c.Depth * factor / invSum)
	if !a.Static {
		a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
	}
	if !b.Static {
		b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
	}
}

// normalLoadImpulse 估计静接触的法向载荷冲量 N*dt：取各体重力在法向上的分量。
// 传送带等静态体不贡献，只按动态体一侧的质量投影计算，符号取压力方向。
func normalLoadImpulse(w *model.World, a, b *model.Body, n model.Vec2, dt float64) float64 {
	load := 0.0
	if !a.Static {
		if f := -a.Mass * w.Gravity.Dot(n); f > 0 {
			load += f
		}
	}
	if !b.Static {
		if f := b.Mass * w.Gravity.Dot(n); f > 0 {
			load += f
		}
	}
	return load * dt
}
