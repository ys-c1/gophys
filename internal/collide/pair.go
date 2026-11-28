package collide

import "gophys/internal/model"

// Pair 是内部转发，避免 solver 直接依赖具体形状。
func Pair(a, b *model.Body, ia, ib int) (model.Contact, bool) {
	return Circles(a, b, ia, ib)
}
