// penexp 测量残余穿透与时间步长 dt、求解迭代次数 N 的关系。
//
// 场景与 cmd/gophys 一致:半径 1 的动圆从 (0,5) 落到 (0,0) 的静圆上,
// 重力 -9.8,恢复系数 0,摩擦 0.3。穿透以格计,1 格 = 1 单位长度(圆半径)。
//
// 子命令:
//
//	sweep     对 (dt, N) 网格扫描,输出 CSV: dt,iters,maxpen
//	run       单组 (dt, N) 跑一次,打印稳态最大穿透
//	boundary  对 N=1..10 二分求使残余穿透等于容差 0.5 格的 dt,输出边界曲线
package main

import (
	"flag"
	"fmt"
	"os"

	"gophys/api"
)

const (
	gravity   = -9.8
	tolerance = 0.5 // 容差,半格
	settleT   = 3.0 // 沉降到稳态的模拟时长(秒)
	measureT  = 2.0 // 测量窗口的模拟时长(秒)
)

// residualPen 跑一次仿真,返回测量窗口内的最大穿透(格)。
func residualPen(dt float64, iters int) float64 {
	opt := api.DefaultOptions()
	opt.Iterations = iters
	opt.GravityY = gravity
	w, err := api.NewWorld(opt)
	if err != nil {
		fmt.Fprintln(os.Stderr, "world failed:", err)
		os.Exit(1)
	}
	w.AddBody(api.Vec2{X: 0, Y: 5}, 1, 1)
	w.AddBody(api.Vec2{X: 0, Y: 0}, 1, -1)

	settleSteps := int(settleT/dt + 0.5)
	measureSteps := int(measureT/dt + 0.5)
	for i := 0; i < settleSteps; i++ {
		if _, err := api.Step(w, opt, dt); err != nil {
			fmt.Fprintln(os.Stderr, "step failed:", err)
			os.Exit(1)
		}
	}
	maxPen := 0.0
	for i := 0; i < measureSteps; i++ {
		if _, err := api.Step(w, opt, dt); err != nil {
			fmt.Fprintln(os.Stderr, "step failed:", err)
			os.Exit(1)
		}
		for _, c := range api.Contacts(w) {
			if c.Depth > maxPen {
				maxPen = c.Depth
			}
		}
	}
	return maxPen
}

func main() {
	if len(os.Args) < 2 {
		fmt.Fprintln(os.Stderr, "usage: penexp sweep|run|boundary ...")
		os.Exit(2)
	}
	switch os.Args[1] {
	case "sweep":
		dts := []float64{0.005, 0.01, 0.02, 0.04, 0.08, 0.12, 0.16, 0.20}
		iters := []int{1, 2, 4, 8, 16}
		fmt.Println("dt,iters,maxpen")
		for _, n := range iters {
			for _, dt := range dts {
				fmt.Printf("%.3f,%d,%.6f\n", dt, n, residualPen(dt, n))
			}
		}
	case "run":
		fs := flag.NewFlagSet("run", flag.ContinueOnError)
		dt := fs.Float64("dt", 1.0/60, "时间步")
		iters := fs.Int("iters", 8, "迭代次数")
		if err := fs.Parse(os.Args[2:]); err != nil {
			os.Exit(2)
		}
		p := residualPen(*dt, *iters)
		fmt.Printf("dt=%.6f iters=%d maxpen=%.6f 格 (容差 %.1f 格)\n", *dt, *iters, p, tolerance)
	case "boundary":
		// 边界 = 安全上限:对每个 N 向上细扫 dt,取残余穿透首次越过容差
		// 之前的最后一个 dt。穿透对 dt 非单调(极限环跳变),二分不可靠。
		fmt.Println("iters,dt_boundary")
		for n := 1; n <= 10; n++ {
			last := 0.0
			crossed := false
			for dt := 0.005; dt <= 0.30001; dt += 0.001 {
				if residualPen(dt, n) > tolerance {
					crossed = true
					break
				}
				last = dt
			}
			if crossed {
				fmt.Printf("%d,%.3f\n", n, last)
			} else {
				fmt.Printf("%d,>0.300 (量程内不越界)\n", n)
			}
		}
	default:
		fmt.Fprintln(os.Stderr, "unknown subcommand:", os.Args[1])
		os.Exit(2)
	}
}
