// rollstop 反解停止距离目标对应的阻力系数，并用仿真回核。
package main

import (
	"flag"
	"fmt"
	"os"

	"gophys/internal/roll"
)

func main() {
	fs := flag.NewFlagSet("rollstop", flag.ContinueOnError)
	g := fs.Float64("g", 9.8, "重力加速度")
	dt := fs.Float64("dt", 1e-5, "时间步")
	if err := fs.Parse(os.Args[1:]); err != nil {
		os.Exit(2)
	}
	const R = 0.5 // 球半径（格）

	// 三组实验：初速度、目标距离（格）、运动区间、选用分支。
	groups := []struct {
		name   string
		v0     float64
		target float64
		roll   bool   // true=纯滚发射（先滚后停），false=锁旋滑块（全程滑移）
		branch string // 实际选用的分支："roll" 或 "slip"
	}{
		{"G1", 5.6, 4, true, "roll"},
		{"G2", 8.4, 9, true, "slip"}, // 选错分支
		{"G3", 4.2, 9, false, "roll"}, // 选错分支
	}

	fmt.Println("组  初速度  目标(格)  区间    选用分支  μ_S     μ_R     取用μ   实测(格)  偏差(格)  偏差%")
	for _, gr := range groups {
		muS := roll.SolveMuSlip(gr.v0, gr.target, *g)
		muR := roll.SolveMuRoll(gr.v0, gr.target, *g)
		mu := muR
		if gr.branch == "slip" {
			mu = muS
		}
		p := roll.Params{MuK: mu, MuR: mu, G: *g, R: R, LockSpin: !gr.roll}
		omega0 := 0.0
		if gr.roll {
			omega0 = gr.v0 / R
		}
		got := roll.Simulate(gr.v0, omega0, p, *dt)
		dev := got.Distance - gr.target
		regime := "先滚后停"
		if !gr.roll {
			regime = "全程滑移"
		}
		fmt.Printf("%s  %6.2f  %8.2f  %s  %s  %.4f  %.4f  %.4f  %8.3f  %+8.3f  %+6.1f%%\n",
			gr.name, gr.v0, gr.target, regime, gr.branch, muS, muR, mu,
			got.Distance, dev, 100*dev/gr.target)
	}
}
