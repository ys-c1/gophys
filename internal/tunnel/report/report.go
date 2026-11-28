// Package report 为穿越复盘生成表格与偏差汇总。
package report

import (
	"fmt"
	"io"
	"strconv"
	"strings"

	"gophys/internal/tunnel"
)

// FourSpeeds 是复盘中使用的四组球速（世界单位/秒）。
var FourSpeeds = []float64{100, 200, 400, 800}

// Thicknesses 是两种墙厚：半格与一格。
var Thicknesses = []float64{0.5 * tunnel.Cell, 1.0 * tunnel.Cell}

// SubstepsOptions 是复盘中采用的细分步数。
var SubstepsOptions = []int{2, 4, 8}

// Dt 是一帧时长：60 帧每秒。
const Dt = 1.0 / 60

// Trials 是每个组合的发射相位个数，取得足够密以覆盖子步间距。
const Trials = 32

// Radii 是复核半径无关性时使用的三档半径。
var Radii = []float64{0, 0.5, 1}

// Specs 生成四组速度 × 两种墙厚 × 三种细分步数的全部组合。
func Specs() []tunnel.Spec {
	specs := make([]tunnel.Spec, 0, len(FourSpeeds)*len(Thicknesses)*len(SubstepsOptions))
	for _, v := range FourSpeeds {
		for _, t := range Thicknesses {
			for _, n := range SubstepsOptions {
				specs = append(specs, tunnel.Spec{
					Speed: v, Thickness: t, Substeps: n, Dt: Dt, Trials: Trials,
				})
			}
		}
	}
	return specs
}

// RadiusCheck 用三档半径重跑全部组合，报告结果是否完全一致；
// 若一致，说明穿越次数与球半径无关。返回每个组合的穿越次数快照供核对。
func RadiusCheck() (map[float64][]int, bool, error) {
	snaps := make(map[float64][]int, len(Radii))
	var baseline []int
	var first bool
	for _, rad := range Radii {
		var snap []int
		for _, s := range Specs() {
			s.Radius = rad
			r, err := tunnel.Measure(s)
			if err != nil {
				return nil, false, err
			}
			snap = append(snap, r.Crossings)
		}
		snaps[rad] = snap
		if !first {
			baseline, first = snap, true
			continue
		}
		for i := range snap {
			if snap[i] != baseline[i] {
				return snaps, false, nil
			}
		}
	}
	return snaps, true, nil
}

func runeWidth(r rune) int {
	// 中文与全角符号占两列。
	if r >= 0x1100 && (r <= 0x115f || r == 0x2329 || r == 0x232a ||
		(0x2e80 <= r && r <= 0xa4cf) || (0xac00 <= r && r <= 0xd7a3) ||
		(0xf900 <= r && r <= 0xfaff) || (0xfe30 <= r && r <= 0xfe6f) ||
		(0xff00 <= r && r <= 0xff60) || (0xffe0 <= r && r <= 0xffe6) ||
		(0x20000 <= r && r <= 0x3fffd)) {
		return 2
	}
	return 1
}

func displayWidth(s string) int {
	n := 0
	for _, r := range s {
		n += runeWidth(r)
	}
	return n
}

// table 按显示宽度对齐（tabwriter 按 rune 计数，中文会挤在一起）。
type table struct {
	rows [][]string
}

func (t *table) add(cells ...string) { t.rows = append(t.rows, cells) }

func (t *table) write(w io.Writer) {
	if len(t.rows) == 0 {
		return
	}
	cols := 0
	for _, row := range t.rows {
		if len(row) > cols {
			cols = len(row)
		}
	}
	widths := make([]int, cols)
	numeric := make([]bool, cols)
	for c := 0; c < cols; c++ {
		numeric[c] = true
	}
	for ri, row := range t.rows {
		for c, cell := range row {
			if d := displayWidth(cell); d > widths[c] {
				widths[c] = d
			}
			if ri > 0 {
				if _, err := strconv.ParseFloat(cell, 64); err != nil {
					numeric[c] = false
				}
			}
		}
	}
	var b strings.Builder
	for _, row := range t.rows {
		for c := 0; c < cols; c++ {
			cell := ""
			if c < len(row) {
				cell = row[c]
			}
			pad := widths[c] - displayWidth(cell)
			if c > 0 {
				b.WriteString("  ")
			}
			if numeric[c] {
				b.WriteString(strings.Repeat(" ", pad))
				b.WriteString(cell)
				continue
			}
			b.WriteString(cell)
			if c < cols-1 {
				b.WriteString(strings.Repeat(" ", pad))
			}
		}
		b.WriteByte('\n')
	}
	io.WriteString(w, b.String())
}

// Write 打印解析表、实测表和偏差。
func Write(w io.Writer, results []tunnel.Result, dev tunnel.Deviation) error {
	fmt.Fprintf(w, "帧长 dt = %.4f s（%.0f Hz，每帧 %.3f ms）；墙厚取半格 %.1f 与一格 %.1f；球按点语义（半径不参与判定）\n\n",
		Dt, 1/Dt, 1000*Dt, 0.5*tunnel.Cell, tunnel.Cell)

	type key struct {
		speed, thick float64
	}
	byKey := make(map[key]map[int]tunnel.Result)
	var keyOrder []key
	for _, r := range results {
		k := key{r.Spec.Speed, r.Spec.Thickness}
		if byKey[k] == nil {
			byKey[k] = make(map[int]tunnel.Result)
			keyOrder = append(keyOrder, k)
		}
		byKey[k][r.Spec.Substeps] = r
	}

	// 表一：穿越条件与所需细分步数。
	fmt.Fprintln(w, "表一 穿越条件与下界（位移按点语义计算，与半径无关）")
	t1 := &table{}
	t1.add("速度", "墙厚", "每帧位移 v·dt", "跨过整面墙?", "下界 n_min", "安全窗口 t/v (ms)")
	for _, k := range keyOrder {
		sample, ok := byKey[k][SubstepsOptions[0]]
		if !ok {
			continue
		}
		cross := "否"
		if sample.FrameDisp > k.thick {
			cross = "是"
		}
		t1.add(fmt.Sprintf("%.0f", k.speed), fmt.Sprintf("%.1f", k.thick),
			fmt.Sprintf("%.4f", sample.FrameDisp), cross,
			fmt.Sprintf("%d", sample.MinSubsteps), fmt.Sprintf("%.4f", sample.WindowMS))
	}
	t1.write(w)

	fmt.Fprintln(w)
	fmt.Fprintln(w, "表二 各细分步数下的实测穿越次数（每格 32 个发射相位；子步位移 v·dt/n 超过墙厚即穿墙，n 越大位移越小）")
	t2 := &table{}
	t2.add("速度", "墙厚", "子步位移(n=2)", "n=2 穿越", "n=4 穿越", "n=8 穿越", "实测合计", "预测合计", "偏差")
	grandMeasured, grandPredicted := 0, 0
	for _, k := range keyOrder {
		rs := byKey[k]
		sample, ok := rs[SubstepsOptions[0]]
		if !ok {
			continue
		}
		total, predicted, diff := 0, 0, 0
		cell := func(n int) string {
			r, ok := rs[n]
			if !ok {
				return "-"
			}
			total += r.Crossings
			predicted += r.Predicted
			d := r.Crossings - r.Predicted
			if d < 0 {
				d = -d
			}
			diff += d
			return fmt.Sprintf("%d", r.Crossings)
		}
		c2, c4, c8 := cell(2), cell(4), cell(8)
		grandMeasured += total
		grandPredicted += predicted
		t2.add(fmt.Sprintf("%.0f", k.speed), fmt.Sprintf("%.1f", k.thick),
			fmt.Sprintf("%.4f", sample.SubDisp), c2, c4, c8,
			fmt.Sprintf("%d", total), fmt.Sprintf("%d", predicted), fmt.Sprintf("%d", diff))
	}
	t2.write(w)

	fmt.Fprintf(w, "\n全部组合实测穿越合计 %d 次，解析预测合计 %d 次。\n", grandMeasured, grandPredicted)
	fmt.Fprintf(w, "偏差总数 = %d（每个组合 |实测穿越次数 − 解析预测| 求和；共 %d 个组合，偏差非零的组合 %d 个）\n",
		dev.Absolute, dev.Cells, dev.Mismatches)

	_, same, err := RadiusCheck()
	if err != nil {
		return err
	}
	if same {
		fmt.Fprintf(w, "半径复核：以半径 0、0.5、1 三档重跑全部 %d 个组合，穿越次数逐格相同——穿越只由 v·dt 与墙厚决定，与球半径无关。\n", len(results))
	} else {
		fmt.Fprintln(w, "半径复核：存在差异，穿越次数与半径有关（不应发生）。")
	}
	return nil
}
