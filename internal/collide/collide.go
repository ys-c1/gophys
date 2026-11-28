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
