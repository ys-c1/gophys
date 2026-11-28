// Package solver 做顺序冲量求解，只处理法向与切向摩擦。
package solver

import (
	"gophys/internal/collide"
	"gophys/internal/model"
)

// Step 推进一步，返回本步产生的接触数。
func Step(w *model.World, dt float64, iters int, restitution, friction float64) int {
	return step(w, dt, iters, restitution, friction, nil)
}

// WorkEvent 记录一次位置修正的施加情况（每次迭代、每个接触一条）。
type WorkEvent struct {
	A, B     int
	Iter     int
	Depth    float64    // 本接触的穿透深度（迭代内为陈旧值）
	Normal   model.Vec2 // 由 A 指向 B 的法向
	CorrA    model.Vec2 // 本体内 A 被施加的位移
	CorrB    model.Vec2 // 本体内 B 被施加的位移
	RelSep   float64    // 沿法向的相对分离位移（修正位移）
	ImpulseN float64    // 本次法向冲量 jn
}

// StepAudited 与 Step 数值行为完全一致，额外返回每步的位置修正事件。
func StepAudited(w *model.World, dt float64, iters int, restitution, friction float64) (int, []WorkEvent) {
	var sink []WorkEvent
	n := step(w, dt, iters, restitution, friction, &sink)
	return n, sink
}

func step(w *model.World, dt float64, iters int, restitution, friction float64, sink *[]WorkEvent) int {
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
			resolve(w, c, restitution, friction, it, sink)
		}
	}
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
	return len(contacts)
}

func resolve(w *model.World, c model.Contact, restitution, friction float64, iter int, sink *[]WorkEvent) {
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
	// 位置修正，只处理一半穿透，避免抖动
	corr := c.Normal.Scale(c.Depth * 0.5 / invSum)
	var moveA, moveB model.Vec2
	if !a.Static {
		moveA = corr.Scale(a.InvMass) // A 实际位移为 -moveA
		a.Pos = a.Pos.Sub(moveA)
	}
	if !b.Static {
		moveB = corr.Scale(b.InvMass) // B 实际位移为 +moveB
		b.Pos = b.Pos.Add(moveB)
	}
	if sink != nil {
		// 沿法向的相对分离位移 Δ：B 沿 +n 的位移加上 A 沿 -n 的位移
		relSep := moveB.Dot(c.Normal) + moveA.Dot(c.Normal)
		*sink = append(*sink, WorkEvent{
			A: c.A, B: c.B, Iter: iter, Depth: c.Depth, Normal: c.Normal,
			CorrA: moveA, CorrB: moveB, RelSep: relSep, ImpulseN: jt,
		})
	}
}
