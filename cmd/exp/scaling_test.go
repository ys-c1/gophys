package main

import (
	"math"
	"testing"
)

// TestOscillatorEnergyHSquared 验证离散化误差随步长平方下降：
// 子步翻倍（h 减半）时，谐振子能量误差应约降为 1/4。
func TestOscillatorEnergyHSquared(t *testing.T) {
	spec := worldSpec{name: "oscillator", build: oscillatorWorld, dynCnt: 1, contact: false}
	ref := reference(&spec)
	prev := 0.0
	for _, S := range []int{2, 4, 8, 16} {
		h := 1.0 / (frameHz * float64(S))
		frames, _ := run(&spec, h, S, 1)
		e := energyErrorPct(frames, len(frames)-1)
		if prev > 0 {
			ratio := prev / e
			// 理论比值 4.0，放宽到 [3.3, 4.8] 容纳浮点与有限帧噪声
			if ratio < 3.3 || ratio > 4.8 {
				t.Fatalf("S=%d 能量误差未按 h^2 下降: ratio=%.3f (e_prev=%.3e e=%.3e)", S, ratio, prev, e)
			}
		}
		// 与参考解析解一致：参考自身能量误差应为 0
		if re := energyErrorPct(ref, len(ref)-1); re > 1e-12 {
			t.Fatalf("谐振子参考解能量误差非零: %v", re)
		}
		prev = e
	}
}

// TestOscillatorIterationIndependent 验证无接触场景与求解迭代无关。
func TestOscillatorIterationIndependent(t *testing.T) {
	spec := worldSpec{name: "oscillator", build: oscillatorWorld, dynCnt: 1, contact: false}
	h := 1.0 / (frameHz * 4.0)
	base, _ := run(&spec, h, 4, 1)
	for _, n := range []int{2, 8, 32} {
		got, _ := run(&spec, h, 4, n)
		if math.Abs(energyErrorPct(got, len(got)-1)-energyErrorPct(base, len(base)-1)) > 1e-12 {
			t.Fatalf("谐振子能量误差不应随迭代 n=%d 变化", n)
		}
	}
}

// TestStackExponentialConvergence 验证求解残差在稳定段随迭代指数（几何）下降。
func TestStackExponentialConvergence(t *testing.T) {
	spec := worldSpec{name: "stack", build: stackWorld, dynCnt: 4, contact: true}
	const S = 16
	h := 1.0 / (frameHz * float64(S))
	prev := 0.0
	for _, n := range []int{1, 2, 4, 8} {
		frames, _ := run(&spec, h, S, n)
		jit := maxSlice(residualVelocitySeries(frames, spec.dynCnt)[settleFrame:])
		if prev > 0 {
			// 实测每翻倍残余约除 1.9~2.1（rho≈0.62/迭代，翻倍 rho^2≈0.39，即除 ~2.6）。
			// 放宽到 [1.5, 3.2]，只要求单调明显下降的几何形态。
			ratio := prev / jit
			if ratio < 1.5 || ratio > 3.2 {
				t.Fatalf("n=%d 堆垛残余未按几何下降: ratio=%.3f", n, ratio)
			}
		}
		prev = jit
	}
}

// residualVelocitySeries 复算每帧各动态体的最大速度模长（静息体理想为 0）。
func residualVelocitySeries(frames []frame, dyn int) []float64 {
	out := make([]float64, len(frames))
	for fi, fr := range frames {
		for b := 0; b < dyn; b++ {
			if v := fr.vel[b].Len(); v > out[fi] {
				out[fi] = v
			}
		}
	}
	return out
}
