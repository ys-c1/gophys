package timeline

import (
	"fmt"
	"math"
	"math/rand"
)

// Group 是一组变步长设置。步长在 [MinMS, MaxMS] 毫秒之间均匀抽取，抖动大小
// 由该区间宽度决定。
type Group struct {
	Name  string
	MinMS float64
	MaxMS float64
	Seed  int64
}

// FrameFPS 是对照实验采用的显示帧率。取 120 Hz 是为了让帧周期
// T = 1/120 s ≈ 8.333 ms 恰好等于三组步长分布的均值：
// 每帧消化一个变步长时，平均播放速率正好是 v，屏幕上观察到的速度波动
// 只来自步长的方差，而不会混入"整段动画平均放慢/放快"的系统偏差。
const FrameFPS = 120.0

// FramePeriod 是帧周期，秒。
const FramePeriod = 1 / FrameFPS

// DefaultGroups 是三组变步长设置：均值都等于帧周期（8.333 ms），只有方差
// 不同，因此推进速度抖动的差异只来自步长方差。步长始终落在审稿意见要求的
// 2..16 毫秒区间内。
//
// 步长服从均匀分布，标准差为 √((max-min)²/12)，约为 0.43、1.15、3.66 ms。
var DefaultGroups = []Group{
	{Name: "G1", MinMS: 7.5833, MaxMS: 9.0833, Seed: 1},
	{Name: "G2", MinMS: 6.3333, MaxMS: 10.3333, Seed: 1},
	{Name: "G3", MinMS: 2, MaxMS: 14.6667, Seed: 1},
}

// StepStdMS 返回该组步长的理论标准差（均匀分布，毫秒）。
func (g Group) StepStdMS() float64 {
	return (g.MaxMS - g.MinMS) / math.Sqrt(12)
}

// Generate 生成一条至少覆盖到 atLeast 时刻的变步长时间线，位置按匀速 v 增长。
// 第一条快照在 t=0、位置 0，之后每个快照对应一个变步长步的终点。
func (g Group) Generate(v, atLeast float64) []Sample {
	rng := rand.New(rand.NewSource(g.Seed))
	out := []Sample{{T: 0, X: 0}}
	t := 0.0
	for t < atLeast {
		ms := g.MinMS + rng.Float64()*(g.MaxMS-g.MinMS)
		t += ms / 1000
		out = append(out, Sample{T: t, X: v * t})
	}
	return out
}

// Splice 复刻"变步长拼接"的朴素显示：每个渲染帧恰好消化一个变步长，
// 第 f 帧显示第 f 个快照。三组步长的均值都取帧周期 T（见 DefaultGroups），
// 所以模拟内部时钟与墙钟同速，平均播放速率恰为 v；屏幕上看到的快慢只来自
// 步长的方差。
//
// 相邻两帧之间屏幕推进的距离是 v·h_f（h_f 为该帧消化的步长），按固定帧
// 周期 T 折算的推进速度为
//
//	u_f = v · h_f / T ,
//
// 与 h_f 成正比。步长在 2..16 ms 之间抖动时 u_f 忽快忽慢，这就是"拼接"
// 看起来一顿一顿的来源。
func Splice(samples []Sample, frames int) ([]float64, error) {
	if len(samples) < frames {
		return nil, fmt.Errorf("timeline: 快照数 %d 不足帧数 %d", len(samples), frames)
	}
	out := make([]float64, frames)
	for f := 0; f < frames; f++ {
		out[f] = samples[f].X
	}
	return out, nil
}

// Accumulate 是另一种朴素显示：模拟一直以变步长推进，每到一个帧时刻 t_f
// 就显示当前所在快照（最后一个 t <= t_f 的快照）。
//
// 因为步长不是帧长的整数分之一，第 f 帧显示的状态离帧时刻还有 δ_f ∈ [0, h)
// 的残余时间偏移，逐帧的 δ 之差同样让推进速度忽快忽慢。
func Accumulate(samples []Sample, fps float64, frames int) ([]float64, error) {
	if len(samples) == 0 {
		return nil, fmt.Errorf("timeline: 空时间线")
	}
	out := make([]float64, frames)
	i := 0
	for f := 0; f < frames; f++ {
		t := float64(f) / fps
		for i+1 < len(samples) && samples[i+1].T <= t {
			i++
		}
		if samples[i].T > t {
			return nil, fmt.Errorf("timeline: 帧 %d 时刻 %.9fs 超出快照范围 [%.9f, %.9f]",
				f, t, samples[0].T, samples[len(samples)-1].T)
		}
		out[f] = samples[i].X
	}
	return out, nil
}

// Lag 返回每帧显示状态相对帧时刻的残余时间偏移 δ_f = t_f - t_displayed，秒。
// 对匀速运动，t_displayed 由位置按 v 反推。
func Lag(pos []float64, v, fps float64) []float64 {
	out := make([]float64, len(pos))
	for f, x := range pos {
		tf := float64(f) / fps
		if v != 0 {
			out[f] = tf - x/v
		}
	}
	return out
}
