// Package api 是 gophys 的对外入口。
package api

import (
	"fmt"

	"gophys/internal/collide"
	"gophys/internal/model"
	"gophys/internal/solver"
)

// 类型别名。
type (
	Vec2    = model.Vec2
	Body    = model.Body
	Contact = model.Contact
)

// World 包一层，便于挂方法。
type World struct {
	model.World
}

var (
	ErrBadOption = model.ErrBadOption
	ErrBadBody   = model.ErrBadBody
)

// Options 是所有可调参数的唯一入口。
type Options struct {
	Iterations  int     // 求解迭代次数，默认 8
	Restitution float64 // 恢复系数，默认 0
	Friction    float64 // 摩擦系数，默认 0.3
	GravityY    float64 // 重力加速度，默认 0
}

// DefaultOptions 返回默认参数。
func DefaultOptions() Options {
	return Options{Iterations: 8, Restitution: 0, Friction: 0.3, GravityY: 0}
}

func (o Options) validate() error {
	if o.Iterations <= 0 || o.Iterations > 64 {
		return fmt.Errorf("%w: Iterations=%d", ErrBadOption, o.Iterations)
	}
	if o.Restitution < 0 || o.Restitution > 1 {
		return fmt.Errorf("%w: Restitution=%v", ErrBadOption, o.Restitution)
	}
	if o.Friction < 0 || o.Friction > 1 {
		return fmt.Errorf("%w: Friction=%v", ErrBadOption, o.Friction)
	}
	return nil
}

// NewWorld 按参数建世界。
func NewWorld(opt Options) (*World, error) {
	if err := opt.validate(); err != nil {
		return nil, err
	}
	return &World{World: model.World{Gravity: Vec2{Y: opt.GravityY}}}, nil
}

// AddBody 加入一个圆，静态体质量为负时按静态处理。
func (w *World) AddBody(pos Vec2, radius, mass float64) int {
	b := Body{Pos: pos, Radius: radius, Mass: mass}
	if mass <= 0 {
		b.Static = true
	} else {
		b.InvMass = 1 / mass
	}
	w.Bodies = append(w.Bodies, b)
	return len(w.Bodies) - 1
}

// AddPlane 加入一个静态半平面，过 pos，外法向 n（内部为 (x-pos)·n < 0）。
// n 会被归一化。返回其编号。
func (w *World) AddPlane(pos Vec2, n Vec2) int {
	l := n.Len()
	if l > 0 {
		n = n.Scale(1 / l)
	} else {
		n = Vec2{Y: 1}
	}
	b := Body{Pos: pos, Static: true, Shape: model.ShapePlane, Normal: n}
	w.Bodies = append(w.Bodies, b)
	return len(w.Bodies) - 1
}

// Step 推进一帧，返回接触数。
func Step(w *World, opt Options, dt float64) (int, error) {
	if err := opt.validate(); err != nil {
		return 0, err
	}
	return solver.Step(&w.World, dt, opt.Iterations, opt.Restitution, opt.Friction), nil
}

// Kinetic 返回总动能。
func Kinetic(w *World) float64 {
	sum := 0.0
	for _, b := range w.Bodies {
		if b.Static {
			continue
		}
		sum += 0.5 * b.Mass * b.Vel.Dot(b.Vel)
	}
	return sum
}

// Contacts 返回当前接触列表，供调试。
func Contacts(w *World) []Contact {
	out := make([]Contact, 0, 8)
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			if c, ok := collide.Pair(&w.World.Bodies[i], &w.World.Bodies[j], i, j); ok {
				out = append(out, c)
			}
		}
	}
	return out
}
