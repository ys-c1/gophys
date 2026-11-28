// Package model 定义刚体与接触，供各层共用。
package model

import "errors"

var (
	ErrBadOption = errors.New("参数非法")
	ErrBadBody   = errors.New("刚体编号越界")
)

// Vec2 是二维向量。
type Vec2 struct{ X, Y float64 }

// Add 向量加。
func (a Vec2) Add(b Vec2) Vec2 { return Vec2{a.X + b.X, a.Y + b.Y} }

// Sub 向量减。
func (a Vec2) Sub(b Vec2) Vec2 { return Vec2{a.X - b.X, a.Y - b.Y} }

// Scale 数乘。
func (a Vec2) Scale(k float64) Vec2 { return Vec2{a.X * k, a.Y * k} }

// Dot 点积。
func (a Vec2) Dot(b Vec2) float64 { return a.X*b.X + a.Y*b.Y }

// Len 长度。
func (a Vec2) Len() float64 { return mathSqrt(a.Dot(a)) }

func mathSqrt(x float64) float64 {
	if x <= 0 {
		return 0
	}
	z := x
	for i := 0; i < 32; i++ {
		z = 0.5 * (z + x/z)
	}
	return z
}

// 形状种类。ShapeCircle 是默认值，零值即圆，旧代码不受影响。
const (
	ShapeCircle = iota
	ShapePlane
)

// Body 是刚体，形状取圆，半径为零表示点。
// Shape 为 ShapePlane 时形状是以 Pos 为一点、Normal 为外侧法向的半平面（静态）。
type Body struct {
	Pos     Vec2
	Vel     Vec2
	Mass    float64
	InvMass float64
	Radius  float64
	Static  bool
	Shape   int
	Normal  Vec2 // 仅 ShapePlane 使用，单位外法向
}

// Contact 是一次接触。
type Contact struct {
	A, B   int
	Normal Vec2
	Depth  float64
}

// World 是世界。
type World struct {
	Bodies  []Body
	Gravity Vec2
}
