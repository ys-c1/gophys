// Package solver 做顺序冲量求解，只处理法向与切向摩擦。
package solver

import (
	"gophys/internal/collide"
	"gophys/internal/model"
)

// Step 推进一步，返回本步产生的接触数。
func Step(w *model.World, dt float64, iters int, restitution, friction float64) int {
	return StepCorr(w, dt, iters, restitution, friction, 0.5).Contacts
}

// Stats 是一步的统计量，供漂移分析。
type Stats struct {
	Contacts int        // 接触数
	Fires    int        // 位置修正实际触发次数（vn>0 时跳过）
	CorrCM   model.Vec2 // 位置修正的质量加权位移和（= 总质量×质心修正位移）
	CorrRaw  float64    // 各次触发的修正量 beta*depth 之和（未做质心对消）
	DepthSum float64    // 接触深度之和
}

// StepCorr 与 Step 相同，但位置修正系数 beta 可调（Step 固定用 0.5），
// 并返回本步统计。
func StepCorr(w *model.World, dt float64, iters int, restitution, friction, beta float64) Stats {
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Vel = w.Bodies[i].Vel.Add(w.Gravity.Scale(dt))
	}
	contacts := make([]model.Contact, 0, 16)
	var st Stats
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j)
			if !ok {
				continue
			}
			contacts = append(contacts, c)
			st.DepthSum += c.Depth
		}
	}
	st.Contacts = len(contacts)
	for it := 0; it < iters; it++ {
		for _, c := range contacts {
			mw, fired := resolve(w, c, restitution, friction, beta)
			if fired {
				st.Fires++
				st.CorrRaw += c.Depth * beta
				st.CorrCM = st.CorrCM.Add(mw)
			}
		}
	}
	for i := range w.Bodies {
		if w.Bodies[i].Static {
			continue
		}
		w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
	}
	return st
}

// resolve 解一个接触。fired 为 false 表示本接触被跳过（未施加冲量与修正）。
// 返回的质量加权和 mw 满足：动态体位移×质量 = ±corr，静态体不计。
func resolve(w *model.World, c model.Contact, restitution, friction, beta float64) (mw model.Vec2, fired bool) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	rv := b.Vel.Sub(a.Vel)
	vn := rv.Dot(c.Normal)
	if vn > 0 {
		return model.Vec2{}, false
	}
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return model.Vec2{}, false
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
	// 位置修正，只处理 beta 倍穿透，避免抖动。
	// 质量加权：动态体位移 ×质量后恰为 ±corr，静态体不计。
	corr := c.Normal.Scale(c.Depth * beta / invSum)
	if !a.Static {
		a.Pos = a.Pos.Sub(corr.Scale(a.InvMass))
		mw = mw.Sub(corr)
	}
	if !b.Static {
		b.Pos = b.Pos.Add(corr.Scale(b.InvMass))
		mw = mw.Add(corr)
	}
	return mw, true
}
