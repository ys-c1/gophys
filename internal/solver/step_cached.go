package solver

import (
	"gophys/internal/collide"
	"gophys/internal/model"
)

// StepCached 与 Step 行为一致，但用一个接触对缓存做暖启动。
//
// 与 Step 的差别仅在速度求解：Step 从零冲量开始扫掠，StepCached 先查缓存，
// 命中就把缓存冲量作为累积初值并施加到速度上，再扫掠 iters 遍，最后写回。
// 位置修正与积分顺序与 Step 保持一致。
func StepCached(w *model.World, dt float64, iters int, friction float64, cache *Cache) int {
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
	if cache != nil {
		cache.NextFrame()
	}
	fs := NewFrameSolver(w, contacts, friction, cache)
	fs.WarmStart()
	for it := 0; it < iters; it++ {
		fs.Sweep()
		// 位置修正与 Step 一致：每次迭代内做一次，只处理一半穿透。
		positionCorrect(w, contacts)
	}
	fs.Commit()
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
	return len(contacts)
}

func positionCorrect(w *model.World, contacts []model.Contact) {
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
}
