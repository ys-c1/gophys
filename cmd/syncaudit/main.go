// Package main 评估碰撞音效的声画不同步：把总不同步拆成
// 帧内偏移 x1、缓冲延迟 x2、取整残差 x3 三份，对照预算 B 做可行性分析。
package main

import (
	"fmt"
	"math"
	"os"
	"text/tabwriter"

	"gophys/api"
)

const (
	fps  = 60.0
	frame = 1000.0 / fps // 帧长 ms
)

// 三处来源的份额约束：x1 + x2 + x3 <= B，xi >= 0。
// x2 = L 由硬件固定，可行区域退化为 (x1, x3) 平面上的三角形
// x1 >= 0, x3 >= 0, x1 + x3 <= B - L；L > B 时区域为空。

// measureOffset 以入射速度 v 跑仿真，返回首次接触的帧内偏移 x1（ms）
// 与接触步号。无重力、无摩擦，接触前匀速，故偏移由上一帧间隙精确推出。
func measureOffset(v float64) (x1 float64, step int) {
	opt := api.DefaultOptions()
	opt.Friction = 0
	opt.Restitution = 0
	w, err := api.NewWorld(opt)
	if err != nil {
		panic(err)
	}
	a := w.AddBody(api.Vec2{X: 0, Y: 2.55}, 0.5, 1) // 入射圆
	w.AddBody(api.Vec2{X: 0, Y: 0}, 0.5, -1)        // 静止靶
	w.Bodies[a].Vel = api.Vec2{X: 0, Y: -v}
	dt := 1.0 / fps
	lastGap := math.Inf(1)
	for i := 0; i < 10000; i++ {
		d := w.Bodies[0].Pos.Sub(w.Bodies[1].Pos).Len()
		gap := d - 1.0 // 半径和
		n, err := api.Step(w, opt, dt)
		if err != nil {
			panic(err)
		}
		if n > 0 {
			// 接触发生在上一步积分内：tau = lastGap/v 为帧内已走过的时间
			tauMs := lastGap / v * 1000.0
			return frame - tauMs, i
		}
		lastGap = gap
	}
	panic("no contact")
}

func main() {
	vels := []float64{2, 5, 12}     // 三组入射速度 m/s
	lats := []float64{10, 20, 40}   // 缓冲延迟 L ms
	budgets := []float64{8, 16}     // 总预算 B ms

	fmt.Printf("帧长 F = %.4f ms (%v fps)\n\n", frame, int(fps))

	// 可行区域汇总
	fmt.Println("== 可行区域（x2=L 固定后：(x1,x3) 三角形 x1+x3 <= B-L）==")
	for _, b := range budgets {
		for _, l := range lats {
			if l > b {
				fmt.Printf("B=%5.1f L=%5.1f: 空（L>B，缓冲延迟单独已超预算 %.1f ms）\n", b, l, l-b)
			} else {
				fmt.Printf("B=%5.1f L=%5.1f: 非空，顶点 (0,0) (%.3f,0) (0,%.3f)，x1+x3 <= %.3f\n",
					b, l, b-l, b-l, b-l)
			}
		}
	}
	fmt.Println()

	// 实测
	type row struct {
		v, x1 float64
		step  int
	}
	var rows []row
	fmt.Println("== 三组入射速度的实测帧内偏移 ==")
	for _, v := range vels {
		x1, st := measureOffset(v)
		rows = append(rows, row{v, x1, st})
		fmt.Printf("v=%5.1f m/s: 第 %d 步检出接触，帧内偏移 x1 = %.4f ms\n", v, st, x1)
	}
	fmt.Println()

	// 份额分配对照实测
	w := tabwriter.NewWriter(os.Stdout, 0, 0, 2, ' ', 0)
	fmt.Fprintln(w, "== 份额分配与实测不同步（x3 = (x1+L) mod F，T = x1+x2+x3）==")
	fmt.Fprintln(w, "v(m/s)\tx1(ms)\tL(ms)\tx3(ms)\tT(ms)\tB=8\tB=16")
	for _, r := range rows {
		for _, l := range lats {
			x3 := math.Mod(r.x1+l, frame)
			T := r.x1 + l + x3
			fmt.Fprintf(w, "%.1f\t%.4f\t%.0f\t%.4f\t%.4f\t%s\t%s\n",
				r.v, r.x1, l, x3, T, verdict(T, 8, l), verdict(T, 16, l))
		}
	}
	w.Flush()
	fmt.Println()

	// 区域为空档的最小可达不同步量
	fmt.Println("== 区域为空档的最小可达不同步量 ==")
	for _, b := range budgets {
		for _, l := range lats {
			if l <= b {
				continue
			}
			best := math.Inf(1)
			for _, r := range rows {
				x3 := math.Mod(r.x1+l, frame)
				if t := r.x1 + l + x3; t < best {
					best = t
				}
			}
			fmt.Printf("B=%5.1f L=%5.1f: 理论下限 %.1f ms（x1,x3→0），实测最小 %.4f ms，超预算 %.4f ms\n",
				b, l, l, best, best-b)
		}
	}
}

func verdict(T, B, L float64) string {
	if L > B {
		return "区域为空"
	}
	if T <= B {
		return "可行"
	}
	return "超预算"
}
