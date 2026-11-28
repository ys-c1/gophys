// Package solver 做顺序冲量求解，只处理法向与切向摩擦。
package solver

import (
	"math"
	"sort"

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
	contacts = orderByDepth(contacts)
	for it := 0; it < iters; it++ {
		for _, c := range contacts {
			resolve(w, c, restitution, friction)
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

// orderByDepth 把接触按穿透深度从深到浅排序，让冲量沿接触链从被撞端向外
// 传播。深度在相对容差内视为等深，等深用 (A,B) 编号兜底，保证确定性——
// 浮点「等深不等」不会把同一链上的接触次序打乱。
func orderByDepth(contacts []model.Contact) []model.Contact {
	sort.SliceStable(contacts, func(i, j int) bool {
		di, dj := contacts[i].Depth, contacts[j].Depth
		scale := math.Max(1.0, math.Max(math.Abs(di), math.Abs(dj)))
		if math.Abs(di-dj) > 1e-9*scale {
			return di > dj
		}
		if contacts[i].A != contacts[j].A {
			return contacts[i].A < contacts[j].A
		}
		return contacts[i].B < contacts[j].B
	})
	return contacts
}

// orderedContacts 检测世界里的全部接触并按结算次序返回，供测试核对次序。
func orderedContacts(w *model.World) []model.Contact {
	contacts := make([]model.Contact, 0, 16)
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			if c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j); ok {
				contacts = append(contacts, c)
			}
		}
	}
	return orderByDepth(contacts)
}

func resolve(w *model.World, c model.Contact, restitution, friction float64) {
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
	if !a.Static {
		a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
	}
	if !b.Static {
		b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
	}
}
