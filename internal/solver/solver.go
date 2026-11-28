// Package solver 做顺序冲量求解，处理法向、切向摩擦与旋转。
package solver

import (
	"gophys/internal/collide"
	"gophys/internal/model"
)

// Step 推进一步，返回本步产生的接触数。
func Step(w *model.World, dt float64, iters int, restitution, friction float64) int {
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
	for it := 0; it < iters; it++ {
		for _, c := range contacts {
			resolve(w, c, restitution, friction)
		}
	}
	// 位置修正每步一次，只处理一半穿透，避免抖动；
	// 保留 1e-8 的残余穿透（slop），防止静态接触被修正到恰好分离而丢失。
	for _, c := range contacts {
		a := &w.Bodies[c.A]
		b := &w.Bodies[c.B]
		invSum := a.InvMass + b.InvMass
		if invSum <= 0 {
			continue
		}
		depth := c.Depth - 1e-8
		if depth <= 0 {
			continue
		}
		corr := c.Normal.Scale(depth * 0.5 / invSum)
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
		w.Bodies[i].Angle += w.Bodies[i].AngVel * dt
	}
	return len(contacts)
}

// cross 二维叉积，结果是垂直平面的标量。
func cross(a, b model.Vec2) float64 { return a.X*b.Y - a.Y*b.X }

// velAt 是接触点速度：质心速度加角速度叉乘半径矢量。
func velAt(b *model.Body, r model.Vec2) model.Vec2 {
	return model.Vec2{X: b.Vel.X - b.AngVel*r.Y, Y: b.Vel.Y + b.AngVel*r.X}
}

// applyImpulse 在接触点施加冲量，同时改线速度与角速度。
func applyImpulse(b *model.Body, imp, r model.Vec2) {
	if b.Static {
		return
	}
	b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	b.AngVel += b.InvInertia * cross(r, imp)
}

func resolve(w *model.World, c model.Contact, restitution, friction float64) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return
	}
	// 接触点取两圆心连线上 a 的表面点。
	p := a.Pos.Add(c.Normal.Scale(a.Radius))
	ra := p.Sub(a.Pos)
	rb := p.Sub(b.Pos)
	rv := velAt(b, rb).Sub(velAt(a, ra))
	vn := rv.Dot(c.Normal)
	if vn > 0 {
		return
	}
	rnA := cross(ra, c.Normal)
	rnB := cross(rb, c.Normal)
	kn := invSum + a.InvInertia*rnA*rnA + b.InvInertia*rnB*rnB
	jn := -(1 + restitution) * vn / kn
	imp := c.Normal.Scale(jn)
	applyImpulse(a, imp.Scale(-1), ra)
	applyImpulse(b, imp, rb)

	tangent := model.Vec2{X: -c.Normal.Y, Y: c.Normal.X}
	rtA := cross(ra, tangent)
	rtB := cross(rb, tangent)
	kt := invSum + a.InvInertia*rtA*rtA + b.InvInertia*rtB*rtB
	rv = velAt(b, rb).Sub(velAt(a, ra))
	vt := rv.Dot(tangent)
	jt := -vt / kt
	maxF := friction * jn
	if jt > maxF {
		jt = maxF
	}
	if jt < -maxF {
		jt = -maxF
	}
	imp2 := tangent.Scale(jt)
	applyImpulse(a, imp2.Scale(-1), ra)
	applyImpulse(b, imp2, rb)
}
