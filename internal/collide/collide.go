// Package collide 做圆与圆的接触检测。
package collide

import "gophys/internal/model"

// Circles 返回两圆的接触，无接触返回 false。
func Circles(a, b *model.Body, ia, ib int) (model.Contact, bool) {
	d := b.Pos.Sub(a.Pos)
	dist := d.Len()
	sum := a.Radius + b.Radius
	if dist >= sum {
		return model.Contact{}, false
	}
	n := model.Vec2{X: 1}
	if dist > 1e-12 {
		n = d.Scale(1 / dist)
	}
	return model.Contact{A: ia, B: ib, Normal: n, Depth: sum - dist}, true
}

// PlaneCircle 返回圆与半平面的接触，无接触返回 false。
// 半平面过 p.Pos，外侧法向 n 为 p.Normal（需为单位向量），内部满足 (x-p.Pos)·n < 0。
// 返回的法向由 A 指向 B（与 Circles 一致），即由平面指向圆心方向。
func PlaneCircle(p, c *model.Body, ip, ic int) (model.Contact, bool) {
	dist := c.Pos.Sub(p.Pos).Dot(p.Normal) // 圆心到平面的有符号距离（沿外法向）
	if dist >= c.Radius {
		return model.Contact{}, false
	}
	return model.Contact{A: ip, B: ic, Normal: p.Normal, Depth: c.Radius - dist}, true
}
