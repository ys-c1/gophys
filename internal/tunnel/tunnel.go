// Package tunnel 复现薄墙穿越（tunneling），给出细分步数的下界并做实测核对。
//
// 约定：墙是沿 Y 方向无限延伸、沿 X 方向厚 t 的平板，占据 [Near, Near+t]；
// 球按 model.Body 的点语义处理（internal/model/model.go:40 规定半径为零表示点），
// 每个子步后只用圆心判断是否落在墙内，半径不参与判定。因此穿越条件里不出现
// 球半径，表中把半径从 0 改到 1 格也不会改变任何一次结果。
package tunnel

import (
	"fmt"
	"math"

	"gophys/internal/model"
)

// Cell 是一格的世界尺寸。墙厚按格给出：半格 0.5，一整格 1。
const Cell = 1.0

// Wall 是沿 Y 方向无限延伸的薄板。
type Wall struct {
	Near      float64 // 近面 X 坐标
	Thickness float64 // 墙厚，必须为正
}

// Contains 报告圆心 x 是否落在墙内（闭区间）。
//
// 只比较圆心，不把球半径膨胀进墙体，所以半径不出现在判定中。
func (w Wall) Contains(x float64) bool {
	return x >= w.Near && x <= w.Near+w.Thickness
}

// Outcome 是一次扫掠的结果。
type Outcome int

const (
	Miss   Outcome = iota // 没有到达墙
	Hit                   // 命中墙体
	Tunnel                // 从一个采样点直接跨过整面墙
)

func (o Outcome) String() string {
	switch o {
	case Hit:
		return "命中"
	case Tunnel:
		return "穿越"
	default:
		return "未到"
	}
}

func checkPositive(name string, v float64) error {
	if math.IsNaN(v) || math.IsInf(v, 0) || v <= 0 {
		return fmt.Errorf("%w: %s=%v，必须为正", model.ErrBadOption, name, v)
	}
	return nil
}

// MinSubsteps 返回使每个子步位移不超过墙厚的最小细分步数：
// n_min = ceil(v*dt/t)。位移恰等于墙厚时采样点仍会落在闭区间内，算安全。
func MinSubsteps(speed, dt, thickness float64) (int, error) {
	if math.IsNaN(speed) || math.IsInf(speed, 0) || speed < 0 {
		return 0, fmt.Errorf("%w: speed=%v", model.ErrBadOption, speed)
	}
	if err := checkPositive("dt", dt); err != nil {
		return 0, err
	}
	if err := checkPositive("thickness", thickness); err != nil {
		return 0, err
	}
	distance := speed * dt
	if distance == 0 {
		return 1, nil
	}
	ratio := distance / thickness
	if ratio > 1e9 {
		return 0, fmt.Errorf("%w: 需要 %g 个细分步，超出上限", model.ErrBadOption, ratio)
	}
	n := int(math.Ceil(ratio))
	if n < 1 {
		n = 1
	}
	// 用乘积形式回退/前进，消除 ceil 在整数边界上的浮点误差。
	for n > 1 && float64(n-1)*thickness >= distance {
		n--
	}
	for float64(n)*thickness < distance {
		n++
	}
	return n, nil
}

// WindowMS 返回单个子步允许的最大时长（毫秒）：t/v*1000。
// 速度为零时没有穿越风险，返回 +Inf。
func WindowMS(speed, thickness float64) (float64, error) {
	if err := checkPositive("thickness", thickness); err != nil {
		return 0, err
	}
	if math.IsNaN(speed) || math.IsInf(speed, 0) || speed < 0 {
		return 0, fmt.Errorf("%w: speed=%v", model.ErrBadOption, speed)
	}
	if speed == 0 {
		return math.Inf(1), nil
	}
	return 1000 * thickness / speed, nil
}

// Sweep 从 x0 出发以 speed 沿 +X 推进，每帧 dt 分成 substeps 个子步；
// 每个子步移动后检查圆心是否落入墙体。maxFrames 是保护上限。
func Sweep(w Wall, x0, speed, dt float64, substeps, maxFrames int) (Outcome, error) {
	if err := checkPositive("thickness", w.Thickness); err != nil {
		return Miss, err
	}
	if math.IsNaN(speed) || math.IsInf(speed, 0) || speed < 0 {
		return Miss, fmt.Errorf("%w: speed=%v", model.ErrBadOption, speed)
	}
	if err := checkPositive("dt", dt); err != nil {
		return Miss, err
	}
	if substeps < 1 {
		return Miss, fmt.Errorf("%w: substeps=%d，必须为正", model.ErrBadOption, substeps)
	}
	if maxFrames < 1 {
		return Miss, fmt.Errorf("%w: maxFrames=%d，必须为正", model.ErrBadOption, maxFrames)
	}
	h := dt / float64(substeps)
	x := x0
	far := w.Near + w.Thickness
	for f := 0; f < maxFrames; f++ {
		for k := 0; k < substeps; k++ {
			x += speed * h
			if w.Contains(x) {
				return Hit, nil
			}
			if x > far {
				return Tunnel, nil
			}
		}
	}
	return Miss, nil
}

// Spec 是一个待测组合。
type Spec struct {
	Speed     float64 // 世界单位/秒
	Thickness float64 // 世界单位
	Substeps  int     // 每帧细分步数
	Dt        float64 // 每帧时长，秒
	Trials    int     // 发射相位个数
	Radius    float64 // 仅记录；判定不使用，故不影响结果
}

// Result 是一个组合的实测与解析结果。
type Result struct {
	Spec        Spec
	FrameDisp   float64 // 每帧位移 v*dt
	SubDisp     float64 // 每个子步位移 v*dt/n
	MinSubsteps int     // 解析下界 ceil(v*dt/t)
	WindowMS    float64 // 每个子步的最大安全时长 t/v
	Crossings   int     // 实测穿越次数
	Predicted   int     // 按几何条件算出的穿越次数
}

// Measure 对一个组合做 Trials 次发射。每次发射把起点放在近面前方、
// 一个子步间距内均匀分布的相位上；这样能覆盖“采样点刚好跨过墙体”的全部相位。
func Measure(s Spec) (Result, error) {
	if s.Trials <= 0 {
		return Result{}, fmt.Errorf("%w: Trials=%d，必须为正", model.ErrBadOption, s.Trials)
	}
	if s.Substeps < 1 {
		return Result{}, fmt.Errorf("%w: Substeps=%d，必须为正", model.ErrBadOption, s.Substeps)
	}
	nMin, err := MinSubsteps(s.Speed, s.Dt, s.Thickness)
	if err != nil {
		return Result{}, err
	}
	window, err := WindowMS(s.Speed, s.Thickness)
	if err != nil {
		return Result{}, err
	}
	res := Result{
		Spec:        s,
		FrameDisp:   s.Speed * s.Dt,
		SubDisp:     s.Speed * s.Dt / float64(s.Substeps),
		MinSubsteps: nMin,
		WindowMS:    window,
	}
	if s.Speed == 0 || res.SubDisp == 0 {
		return res, nil
	}
	w := Wall{Near: 0, Thickness: s.Thickness}
	for i := 0; i < s.Trials; i++ {
		offset := res.SubDisp * (float64(i) + 0.5) / float64(s.Trials)
		out, err := Sweep(w, -offset, s.Speed, s.Dt, s.Substeps, 4)
		if err != nil {
			return Result{}, err
		}
		if out == Tunnel {
			res.Crossings++
		}
		// 采样点间距为 SubDisp；只有间距严格大于墙厚时，
		// 相位 offset < SubDisp-Thickness 的发射才会整段跳过墙体。
		if res.SubDisp > s.Thickness && offset < res.SubDisp-s.Thickness {
			res.Predicted++
		}
	}
	return res, nil
}

// Deviation 汇总实测与解析的偏差。Absolute 是唯一的偏差总数：
// 所有组合的 |实测穿越次数 - 预测穿越次数| 之和。
type Deviation struct {
	Cells      int // 参与核对的组合数
	Absolute   int // 各组合偏差绝对值之和
	Mismatches int // 实测与预测不相等的组合数
}

// MeasureAll 依次测完所有组合并汇总偏差。
func MeasureAll(specs []Spec) ([]Result, Deviation, error) {
	results := make([]Result, 0, len(specs))
	var dev Deviation
	for _, s := range specs {
		r, err := Measure(s)
		if err != nil {
			return nil, dev, err
		}
		results = append(results, r)
		dev.Cells++
		d := r.Crossings - r.Predicted
		if d < 0 {
			d = -d
		}
		dev.Absolute += d
		if d != 0 {
			dev.Mismatches++
		}
	}
	return results, dev, nil
}
