// Package main 是误差预算实验台：在谐振子（离散化主导）与堆垛（求解主导）
// 两个场景上扫描步长 h 与求解迭代 n，输出逐运行聚合瑕疵指标与相对误差。
package main

import (
	"encoding/csv"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strconv"

	"gophys/internal/model"
	"gophys/internal/solver"
)

const (
	restitution = 0.0
	friction    = 0.3
	frameHz     = 60.0
	duration    = 2.0 // 秒，共 120 个 60Hz 帧
	radius      = 1.0
	settleFrame = 60  // 静置/稳态判定起点（1.0s 后）
	omega       = 4.0 // 谐振子角频率
)

// frame 存一个 60Hz 帧上全部动态体的状态。
type frame struct {
	pos []model.Vec2
	vel []model.Vec2
}

// worldSpec 描述一个场景。
type worldSpec struct {
	name   string
	build  func() *model.World
	dynCnt int
	// contact 为 true 表示含接触（堆垛），false 表示无接触（谐振子）
	contact bool
}

// oscillatorWorld：无接触谐振子，x”=-omega^2 x，解析解 x=cos(omega t)。
// 半径取很小，单球无其它体，永不接触，纯考验积分器（离散化）。
func oscillatorWorld() *model.World {
	w := &model.World{
		AccelFn: func(_ int, p model.Vec2) model.Vec2 {
			return model.Vec2{X: -omega * omega * p.X}
		},
	}
	w.Bodies = append(w.Bodies, model.Body{
		Pos: model.Vec2{X: 1.0}, Mass: 1.0, InvMass: 1.0, Radius: 0.01,
	})
	return w
}

// oscillatorExact 返回 t 时刻谐振子的精确位置/速度。
func oscillatorExact(t float64) (x, vx float64) {
	return math.Cos(omega * t), -omega * math.Sin(omega*t)
}

// stackWorld：四球预接触错位柱 + 大半径地面，纯考验多接触求解器。
func stackWorld() *model.World {
	w := &model.World{Gravity: model.Vec2{Y: -9.8}}
	const n = 4
	for i := 0; i < n; i++ {
		x := 0.05 * float64(i%2)
		y := radius + float64(i)*2.0*radius
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: x, Y: y}, Mass: 1.0, InvMass: 1.0, Radius: radius,
		})
	}
	w.Bodies = append(w.Bodies, model.Body{
		Pos: model.Vec2{X: 0.0, Y: -100.0}, Radius: 100.0, Static: true,
	})
	return w
}

// run 以给定 h、substeps（每 60Hz 帧内子步数）、iters 推进整段仿真。
func run(spec *worldSpec, h float64, substeps, iters int) ([]frame, []float64) {
	w := spec.build()
	frames := int(duration * frameHz)
	if math.Abs(h-1.0/(frameHz*float64(substeps))) > 1e-12 {
		panic("h 必须整除 60Hz 帧")
	}
	out := make([]frame, 0, frames)
	maxPen := make([]float64, 0, frames)
	for f := 0; f < frames; f++ {
		for s := 0; s < substeps; s++ {
			solver.Step(w, h, iters, restitution, friction)
		}
		fr := frame{pos: make([]model.Vec2, spec.dynCnt), vel: make([]model.Vec2, spec.dynCnt)}
		for i := 0; i < spec.dynCnt; i++ {
			fr.pos[i] = w.Bodies[i].Pos
			fr.vel[i] = w.Bodies[i].Vel
		}
		pen := 0.0
		for i := 0; i < len(w.Bodies); i++ {
			for j := i + 1; j < len(w.Bodies); j++ {
				a, b := &w.Bodies[i], &w.Bodies[j]
				d := b.Pos.Sub(a.Pos).Len()
				if p := a.Radius + b.Radius - d; p > pen {
					pen = p
				}
			}
		}
		out = append(out, fr)
		maxPen = append(maxPen, pen)
	}
	return out, maxPen
}

// reference 生成参考轨迹。谐振子直接用解析解；堆垛用极细步长 + 高迭代数值解。
func reference(spec *worldSpec) []frame {
	frames := int(duration * frameHz)
	out := make([]frame, frames)
	if !spec.contact {
		for f := 0; f < frames; f++ {
			// run() 的帧 f 是完成第 f+1 个画面帧后的状态，对应 t=(f+1)/60
			t := float64(f+1) / frameHz
			x, vx := oscillatorExact(t)
			out[f] = frame{
				pos: []model.Vec2{{X: x}},
				vel: []model.Vec2{{X: vx}},
			}
		}
		return out
	}
	refH := 1.0 / (frameHz * 32.0)
	tr, _ := run(spec, refH, 32, 32)
	return tr
}

// relPosError 在指定帧上计算相对位置误差（%）。
// 接触场景按参照帧位置模长归一；谐振子按初始振幅（恒为 1）归一，避免过零点分母趋零。
func relPosError(spec *worldSpec, test, ref []frame, dyn, at int) float64 {
	var dp, rp float64
	for i := 0; i < dyn; i++ {
		d := test[at].pos[i].Sub(ref[at].pos[i])
		dp += d.Dot(d)
		if spec.contact {
			rr := ref[at].pos[i]
			rp += rr.Dot(rr)
		} else {
			rr := ref[0].pos[i] // 初始振幅
			rp += rr.Dot(rr)
		}
	}
	return 100.0 * math.Sqrt(dp) / math.Max(math.Sqrt(rp), 1e-9)
}

// energyErrorPct 计算谐振子在指定帧的总机械能相对误差（%）。
// E=0.5(v^2+omega^2 x^2)，初值 E0=0.5*omega^2（x0=1,v0=0）。
// 速度 Verlet 对该守恒量的误差为 O(h^2)，是比瞬时位置更稳健的二阶指标。
func energyErrorPct(frames []frame, at int) float64 {
	const e0 = 0.5 * omega * omega
	fr := frames[at]
	E := 0.5 * (fr.vel[0].Dot(fr.vel[0]) + omega*omega*fr.pos[0].Dot(fr.pos[0]))
	return 100.0 * math.Abs(E-e0) / e0
}

// energySeries 返回谐振子逐帧能量误差（%）。
func energySeries(frames []frame) []float64 {
	out := make([]float64, len(frames))
	for i := range frames {
		out[i] = energyErrorPct(frames, i)
	}
	return out
}

// lastExceed 返回静置段（帧 >=from）内指标最后一次超过阈值的帧号；该段未超过返回 -1。
func lastExceed(vals []float64, thresh float64, from int) int {
	last := -1
	for i := from; i < len(vals); i++ {
		if vals[i] > thresh {
			last = i
		}
	}
	return last
}

// writeFrames 把参考轨迹写成 CSV。
func writeFrames(path string, spec *worldSpec, frames []frame) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	cw := csv.NewWriter(f)
	defer cw.Flush()
	if err := cw.Write([]string{"frame", "body", "px", "py", "vx", "vy"}); err != nil {
		return err
	}
	for fi, fr := range frames {
		for b := 0; b < spec.dynCnt; b++ {
			row := []string{
				strconv.Itoa(fi), strconv.Itoa(b),
				strconv.FormatFloat(fr.pos[b].X, 'g', 10, 64),
				strconv.FormatFloat(fr.pos[b].Y, 'g', 10, 64),
				strconv.FormatFloat(fr.vel[b].X, 'g', 10, 64),
				strconv.FormatFloat(fr.vel[b].Y, 'g', 10, 64),
			}
			if err := cw.Write(row); err != nil {
				return err
			}
		}
	}
	return nil
}

func main() {
	outDir := filepath.Join("artifacts", "data")
	if err := os.MkdirAll(outDir, 0o755); err != nil {
		panic(err)
	}
	specs := []worldSpec{
		{name: "oscillator", build: oscillatorWorld, dynCnt: 1, contact: false},
		{name: "stack", build: stackWorld, dynCnt: 4, contact: true},
	}

	substeps := []int{1, 2, 4, 8, 16, 32}
	itersList := []int{1, 2, 4, 8, 16, 32}

	errFrame := 30

	for si := range specs {
		spec := &specs[si]
		refFrames := reference(spec)
		if err := writeFrames(filepath.Join(outDir, spec.name+"_reference.csv"), spec, refFrames); err != nil {
			panic(err)
		}
		// 三类可见瑕疵阈值，按场景语义取值：
		// 堆垛：穿透(R) / 漂移(R) / 静置残余速度(m/s)
		// 谐振子：能量失真(%) / 相位漂移(偏差占振幅) / 速度跟踪误差(m/s)
		var penThresh, driftThresh, jitThresh []float64
		if spec.contact {
			// 堆垛：穿透(R) / 位置漂移(R) / 静置残余速度(m/s)
			penThresh = []float64{0.01, 0.02, 0.05}
			driftThresh = []float64{0.01, 0.02, 0.05}
			jitThresh = []float64{0.02, 0.05, 0.10}
		} else {
			// 谐振子：能量失真(%) / 相位漂移(偏差占振幅) / 速度跟踪误差(m/s)。
			// 阈值按 h^2 小量的实测量级标定，使三档各对应不同的子步门槛。
			penThresh = []float64{0.002, 0.01, 0.05}
			driftThresh = []float64{0.0002, 0.001, 0.005}
			jitThresh = []float64{0.0002, 0.001, 0.005}
		}
		csvPath := filepath.Join(outDir, "metrics_"+spec.name+".csv")
		mf, err := os.Create(csvPath)
		if err != nil {
			panic(err)
		}
		mw := csv.NewWriter(mf)
		header := []string{"scenario", "substeps", "iters", "budget_Sn", "h",
			"pos_err_early_pct", "pos_err_late_pct",
			"pen_peak", "pen_final", "drift_peak", "drift_final",
			"jitter_peak", "jitter_settled"}
		for _, t := range penThresh {
			header = append(header, "pen_last_"+threshName(t))
		}
		for _, t := range driftThresh {
			header = append(header, "drift_last_"+threshName(t))
		}
		for _, t := range jitThresh {
			header = append(header, "jit_last_"+threshName(t))
		}
		mw.Write(header)
		for _, sp := range substeps {
			h := 1.0 / (frameHz * float64(sp))
			for _, it := range itersList {
				frames, pens := run(spec, h, sp, it)
				var earlyErr, lateErr float64
				if spec.contact {
					// 堆垛：相对高精度数值参考解的位置误差
					earlyErr = relPosError(spec, frames, refFrames, spec.dynCnt, errFrame)
					lateErr = relPosError(spec, frames, refFrames, spec.dynCnt, len(frames)-1)
				} else {
					// 谐振子：机械能守恒误差（O(h^2)），early/late 取两个时刻
					earlyErr = energyErrorPct(frames, errFrame)
					lateErr = energyErrorPct(frames, len(frames)-1)
				}

				// 三类逐帧指标。penSeries：堆垛=穿透深度，谐振子=能量误差%。
				penSeries := pens
				if !spec.contact {
					penSeries = energySeries(frames)
				}
				jitters := make([]float64, len(frames))
				drifts := make([]float64, len(frames))
				for fi, fr := range frames {
					for b := 0; b < spec.dynCnt; b++ {
						// 漂移：与参考轨迹的位置偏差
						d := fr.pos[b].Sub(refFrames[fi].pos[b])
						if d.Len() > drifts[fi] {
							drifts[fi] = d.Len()
						}
						var j float64
						if spec.contact {
							j = fr.vel[b].Len() // 静息体理想速度 0
						} else {
							rv := fr.vel[b].Sub(refFrames[fi].vel[b])
							j = rv.Len() // 谐振子看速度跟踪误差
						}
						if j > jitters[fi] {
							jitters[fi] = j
						}
					}
				}
				jitSettled := maxSlice(jitters[settleFrame:])
				lastF := len(frames) - 1
				row := []string{
					spec.name, strconv.Itoa(sp), strconv.Itoa(it), strconv.Itoa(sp * it),
					strconv.FormatFloat(h, 'g', 8, 64),
					strconv.FormatFloat(earlyErr, 'g', 10, 64),
					strconv.FormatFloat(lateErr, 'g', 10, 64),
					strconv.FormatFloat(maxSlice(penSeries), 'g', 8, 64),
					strconv.FormatFloat(penSeries[lastF], 'g', 8, 64),
					strconv.FormatFloat(maxSlice(drifts), 'g', 8, 64),
					strconv.FormatFloat(drifts[lastF], 'g', 8, 64),
					strconv.FormatFloat(maxSlice(jitters), 'g', 8, 64),
					strconv.FormatFloat(jitSettled, 'g', 8, 64),
				}
				for _, t := range penThresh {
					row = append(row, strconv.Itoa(lastExceed(penSeries, t, settleFrame)))
				}
				for _, t := range driftThresh {
					row = append(row, strconv.Itoa(lastExceed(drifts, t, settleFrame)))
				}
				for _, t := range jitThresh {
					row = append(row, strconv.Itoa(lastExceed(jitters, t, settleFrame)))
				}
				mw.Write(row)
			}
		}
		mw.Flush()
		if err := mw.Error(); err != nil {
			panic(err)
		}
		mf.Close()
		fmt.Printf("%s done\n", spec.name)
	}
}

func maxSlice(v []float64) float64 {
	m := 0.0
	for _, x := range v {
		if x > m {
			m = x
		}
	}
	return m
}

// threshName 用最短小数表示阈值，避免 0.002 被 %.2f 截成 0.00 而撞名。
func threshName(t float64) string {
	return strconv.FormatFloat(t, 'f', -1, 64)
}
