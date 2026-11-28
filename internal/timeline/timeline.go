// Package timeline 把变步长模拟的快照序列重采样到固定帧率的帧网格上，
// 并统计屏幕推进速度。
//
// 一条时间线是若干 (t, x) 快照，t 严格递增但间隔不等（变步长模拟）。
// 帧网格是 t_f = f/fps。重采样有两种做法：
//
//   - Linear：在相邻两个快照之间按时间线性插值；
//   - Nearest：取时间上最近的快照（零阶保持）。
//
// 匀速运动下 Linear 重采样逐点等于真实轨迹，逐帧位移恒为 v/fps，推进速度
// 方差严格为零；Nearest 的位置误差上界是半个步长的位移，逐帧推进速度仍有
// 抖动。详见 experiments/REPORT.md。
package timeline

import (
	"fmt"
	"math"
	"sort"
)

// Sample 是某一时刻的一维位置（格）。
// 只取运动方向上的坐标：研究的是显示节奏，不是物理，匀速直线运动足够。
type Sample struct {
	T float64 // 模拟时刻，秒
	X float64 // 位置，格
}

// Mode 是重采样方式。
type Mode int

const (
	// Linear 在相邻两个快照之间按时间线性插值。
	Linear Mode = iota
	// Nearest 取时间上最近的快照（零阶保持）。
	Nearest
)

func (m Mode) String() string {
	switch m {
	case Linear:
		return "linear"
	case Nearest:
		return "nearest"
	}
	return "unknown"
}

// IndexBefore 返回最后一个满足 samples[i].T <= t 的下标；没有则返回 -1。
func IndexBefore(samples []Sample, t float64) int {
	i := sort.Search(len(samples), func(i int) bool { return samples[i].T > t })
	return i - 1
}

// IndexNearest 返回 T 最接近 t 的下标；距离相等时取较早的一个。
func IndexNearest(samples []Sample, t float64) int {
	if len(samples) == 0 {
		return -1
	}
	j := sort.Search(len(samples), func(i int) bool { return samples[i].T >= t })
	switch {
	case j == 0:
		return 0
	case j >= len(samples):
		return len(samples) - 1
	}
	if t-samples[j-1].T <= samples[j].T-t {
		return j - 1
	}
	return j
}

// Value 在时刻 t 取重采样位置。t 落在时间线闭合区间之外时返回 false。
func Value(samples []Sample, t float64, mode Mode) (float64, bool) {
	n := len(samples)
	if n == 0 {
		return 0, false
	}
	if t < samples[0].T || t > samples[n-1].T {
		return 0, false
	}
	if mode == Nearest {
		return samples[IndexNearest(samples, t)].X, true
	}
	i := IndexBefore(samples, t)
	if i < 0 {
		return samples[0].X, true
	}
	if i >= n-1 {
		return samples[n-1].X, true
	}
	a, b := samples[i], samples[i+1]
	if b.T == a.T {
		return b.X, true
	}
	alpha := (t - a.T) / (b.T - a.T)
	return a.X + alpha*(b.X-a.X), true
}

// Resample 在帧网格 t_f = f/fps（f = 0..frames-1）上重采样。
// 要求时间线覆盖 [0, (frames-1)/fps]；Linear 还要求覆盖到最后一帧之后的
// 第一个快照，否则返回错误。
func Resample(samples []Sample, fps float64, frames int, mode Mode) ([]float64, error) {
	if fps <= 0 || math.IsNaN(fps) || math.IsInf(fps, 0) {
		return nil, fmt.Errorf("timeline: fps=%v", fps)
	}
	if frames <= 0 {
		return nil, fmt.Errorf("timeline: frames=%d", frames)
	}
	if len(samples) == 0 {
		return nil, fmt.Errorf("timeline: 空时间线")
	}
	out := make([]float64, frames)
	for f := 0; f < frames; f++ {
		t := float64(f) / fps
		x, ok := Value(samples, t, mode)
		if !ok {
			return nil, fmt.Errorf("timeline: 帧 %d 时刻 %.9fs 超出快照范围 [%.9f, %.9f]",
				f, t, samples[0].T, samples[len(samples)-1].T)
		}
		out[f] = x
	}
	return out, nil
}

// Speeds 返回相邻帧之间的推进速度 (pos[f]-pos[f-1])*fps，单位格/秒。
// 返回长度 frames-1。
func Speeds(pos []float64, fps float64) []float64 {
	if len(pos) < 2 {
		return nil
	}
	out := make([]float64, len(pos)-1)
	for f := 1; f < len(pos); f++ {
		out[f-1] = (pos[f] - pos[f-1]) * fps
	}
	return out
}

// Stats 是一组推进速度的统计，单位格/秒。
type Stats struct {
	N    int     // 样本数
	Mean float64 // 平均推进速度
	Std  float64 // 相对均值的总体标准差，即"推进速度抖动"
	RMS  float64 // 相对参考速度的均方根偏差
	Peak float64 // 相对参考速度的最大绝对偏差
}

// Summarize 统计 speeds，ref 为物理上的真实速度。
// Std 衡量抖动（不含系统性偏快/偏慢），Peak/RMS 衡量对真实速度的偏离。
func Summarize(speeds []float64, ref float64) Stats {
	st := Stats{N: len(speeds)}
	if len(speeds) == 0 {
		return st
	}
	sum := 0.0
	for _, u := range speeds {
		sum += u
	}
	st.Mean = sum / float64(len(speeds))
	var q, r, peak float64
	for _, u := range speeds {
		d := u - st.Mean
		q += d * d
		e := u - ref
		r += e * e
		if a := math.Abs(e); a > peak {
			peak = a
		}
	}
	st.Std = math.Sqrt(q / float64(len(speeds)))
	st.RMS = math.Sqrt(r / float64(len(speeds)))
	st.Peak = peak
	return st
}

// MaxAbsDev 返回 pos[f] 与理想位置 ideal(f) 的最大绝对偏差。
func MaxAbsDev(pos []float64, ideal func(f int) float64) float64 {
	worst := 0.0
	for f := range pos {
		if d := math.Abs(pos[f] - ideal(f)); d > worst {
			worst = d
		}
	}
	return worst
}
