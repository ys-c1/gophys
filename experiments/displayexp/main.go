package main

// Command displayexp 跑"变步长拼接 → 固定帧率显示"的对照实验。
//
//	go run ./experiments/displayexp --out experiments/out
//
// 场景是匀速直线运动（v=10 格/秒，帧率 60），运动本身没有任何抖动，
// 屏幕上看到的所有推进速度抖动都只可能来自步长与帧网格的不匹配。三组
// 步长均值相同、方差不同。每组比较三种显示：
//
//	朴素拼接    每帧消化一个变步长（内部时间线快照逐帧直接上屏）；
//	线性插值    在快照间按时间线性插值，重采样到帧网格；
//	最近采样点  取时间上最近的快照。
//
// 详见 experiments/REPORT.md。

import (
	"encoding/json"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"

	"gophys/internal/timeline"
)

const (
	fps    = timeline.FrameFPS
	vel    = 10.0 // 格/秒
	frames = 3600 // 120 Hz 下 30 秒
	dt     = timeline.FramePeriod
)

type result struct {
	Group        string  `json:"group"`
	StepMinMS    float64 `json:"stepMinMs"`
	StepMaxMS    float64 `json:"stepMaxMs"`
	StepStdMS    float64 `json:"stepStdMs"`
	NaiveJitter  float64 `json:"naiveJitter"`
	NaiveMean    float64 `json:"naiveMean"`
	NaivePeak    float64 `json:"naivePeak"`
	LinearJitter float64 `json:"linearJitter"`
	LinearResid  float64 `json:"linearResidualCells"`
	NearJitter   float64 `json:"nearestJitter"`
	NearResid    float64 `json:"nearestResidualCells"`
	NearOffMaxMS float64 `json:"nearestMaxOffsetMs"`
	NearOffRMSMS float64 `json:"nearestRmsOffsetMs"`
}

func main() {
	out := flag.String("out", "experiments/out", "输出目录")
	flag.Parse()
	if err := os.MkdirAll(*out, 0o755); err != nil {
		fail(err)
	}
	need := frames*dt + 1

	var results []result
	csv, err := os.Create(filepath.Join(*out, "summary.csv"))
	if err != nil {
		fail(err)
	}
	defer csv.Close()
	fmt.Fprintln(csv, "group,step_min_ms,step_max_ms,step_std_ms,naive_jitter,linear_jitter,linear_residual,nearest_jitter,nearest_residual,nearest_offset_max_ms,nearest_offset_rms_ms")

	for _, g := range timeline.DefaultGroups {
		samples := g.Generate(vel, need)
		naive, err := timeline.Splice(samples, frames)
		check(err)
		lin, err := timeline.Resample(samples, fps, frames, timeline.Linear)
		check(err)
		near, err := timeline.Resample(samples, fps, frames, timeline.Nearest)
		check(err)

		ns := timeline.Summarize(timeline.Speeds(naive, fps), vel)
		ls := timeline.Summarize(timeline.Speeds(lin, fps), vel)
		rs := timeline.Summarize(timeline.Speeds(near, fps), vel)

		ideal := func(f int) float64 { return vel * float64(f) / fps }
		lres := timeline.MaxAbsDev(lin, ideal)
		nres := timeline.MaxAbsDev(near, ideal)

		// 最近采样的时间偏移：δ = f*T - 取到的快照时刻，位置按 v 反推。
		var offMax, offSq float64
		for f, x := range near {
			d := math.Abs(float64(f)*dt - x/vel)
			if d > offMax {
				offMax = d
			}
			offSq += d * d
		}
		offRMS := math.Sqrt(offSq / float64(len(near)))

		results = append(results, result{
			Group: g.Name, StepMinMS: g.MinMS, StepMaxMS: g.MaxMS, StepStdMS: g.StepStdMS(),
			NaiveJitter: ns.Std, NaiveMean: ns.Mean, NaivePeak: ns.Peak,
			LinearJitter: ls.Std, LinearResid: lres,
			NearJitter: rs.Std, NearResid: nres,
			NearOffMaxMS: offMax * 1e3, NearOffRMSMS: offRMS * 1e3,
		})

		fmt.Fprintf(csv, "%s,%.4f,%.4f,%.4f,%.6f,%.3e,%.3e,%.6f,%.6f,%.4f,%.4f\n",
			g.Name, g.MinMS, g.MaxMS, g.StepStdMS(),
			ns.Std, ls.Std, lres, rs.Std, nres, offMax*1e3, offRMS*1e3)

		fmt.Printf("%s 步长 %.2f..%.2f ms（σ=%.3f ms，均值 %.2f）\n",
			g.Name, g.MinMS, g.MaxMS, g.StepStdMS(), (g.MinMS+g.MaxMS)/2)
		fmt.Printf("  朴素拼接    抖动 %.4f 格/秒  均值 %.4f  峰值 %.4f\n",
			ns.Std, ns.Mean, ns.Peak)
		fmt.Printf("  线性插值    抖动 %.2e 格/秒  位置残差 %.2e 格\n", ls.Std, lres)
		fmt.Printf("  最近采样点  抖动 %.4f 格/秒  位置残差 %.4f 格  偏移 max %.3f / rms %.3f ms\n",
			rs.Std, nres, offMax*1e3, offRMS*1e3)
	}

	raw, _ := json.MarshalIndent(results, "", "  ")
	check(os.WriteFile(filepath.Join(*out, "summary.json"), raw, 0o644))
	fmt.Printf("\n结果写入 %s/summary.{json,csv}\n", *out)
}

func check(err error) {
	if err != nil {
		fail(err)
	}
}

func fail(err error) {
	fmt.Fprintln(os.Stderr, err)
	os.Exit(1)
}
