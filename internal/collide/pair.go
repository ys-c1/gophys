package collide

import "gophys/internal/model"

// Pair 是内部转发，避免 solver 直接依赖具体形状。
func Pair(a, b *model.Body, ia, ib int) (model.Contact, bool) {
	// 半平面永远放在“静态”一侧，与圆配对。
	if a.Shape == model.ShapePlane && b.Shape == model.ShapeCircle {
		return PlaneCircle(a, b, ia, ib)
	}
	if b.Shape == model.ShapePlane && a.Shape == model.ShapeCircle {
		return PlaneCircle(b, a, ib, ia)
	}
	return Circles(a, b, ia, ib)
}
