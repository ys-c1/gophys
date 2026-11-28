// friction 实验：速度相关摩擦（负斜率段）诱发的自激振荡（颤振）。
//
// 场景：一个受弹簧 k 与线性阻尼 c 约束的圆，压在以恒速 vb 运动的静态大圆盘
// （充当传送带，法向由重力维持 N=mg）上。摩擦系数在相对速度零点附近按
// 负斜率 α 线性下降，离开线性段后封底为 muK：
//
//	mu(u) = max(muK, mu0 - alpha*|u|),  u = v - vb
//
// 每帧把弹簧力与阻尼力作为外力加到世界内刚体的速度上，再交给顺序冲量求解器。
// 注意：刚体必须通过 w.Bodies 下标访问，append 得到的是结构体副本。
package main

import (
	"encoding/csv"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strconv"

	"gophys/internal/model"
	"gophys/internal/solver"
)

func main() {
	fs := flag.NewFlagSet("friction", flag.ContinueOnError)
	alpha := fs.Float64("alpha", 0, "摩擦系数负斜率（s/格），mu=mu0-alpha*|u|")
	mu0 := fs.Float64("mu0", 0.3, "零相对速度处摩擦系数")
	muK := fs.Float64("muk", 0.1, "线性段外封底摩擦系数")
	vb := fs.Float64("vb", 0.1, "传送带速度（格/秒）")
	k := fs.Float64("k", 144, "弹簧刚度（N/m，按格单位）")
	c := fs.Float64("c", 0.4, "线性阻尼系数")
	mass := fs.Float64("mass", 1.0, "质量块质量")
	grav := fs.Float64("gravity", 2.0, "重力（格/秒^2），法向力 N=m*g")
	dt := fs.Float64("dt", 1.0/60, "帧步长（秒）")
	steps := fs.Int("steps", 600, "跑多少帧")
	iters := fs.Int("iters", 8, "顺序冲量迭代次数")
	v0 := fs.Float64("v0", -0.05, "质量块初始速度扰动（格/秒），|v0-vb| 大于粘滞死区以激发模态")
	out := fs.String("out", "", "CSV 轨迹输出路径，留空只打印摘要")
	if err := fs.Parse(os.Args[1:]); err != nil {
		os.Exit(2)
	}

	// 大圆盘圆心在质量块正下方 r+R 处，接触法线近似竖直。
	const r, R = 0.5, 2000.0
	w := &model.World{Gravity: model.Vec2{Y: -*grav}}
	w.Bodies = append(w.Bodies,
		model.Body{Pos: model.Vec2{X: 0, Y: r}, Vel: model.Vec2{X: *v0}, Mass: *mass, InvMass: 1 / *mass, Radius: r},
		// 静态传送带：Static=true 使其不被冲量推动，速度字段保留为 vb，参与相对速度。
		model.Body{Pos: model.Vec2{X: 0, Y: r - (r + R)}, Vel: model.Vec2{X: *vb}, Static: true, Radius: R},
	)
	const ib, ibelt = 0, 1
	block := func() *model.Body { return &w.Bodies[ib] }

	mu := func(u float64) float64 {
		return math.Max(*muK, *mu0-*alpha*math.Abs(u))
	}
	// 库仑钳位死区：|u| <= mu*N*dt/m 时该帧会被钳到 u≈0（粘滞）。
	stickThreshold := *mu0 * (*mass * *grav) * *dt / *mass

	rows := [][]string{{"frame", "x", "v", "u", "mu", "stick"}}
	record := func(n int) {
		b := block()
		u := b.Vel.X - w.Bodies[ibelt].Vel.X
		stick := 0.0
		if math.Abs(u) <= stickThreshold {
			stick = 1
		}
		rows = append(rows, []string{
			strconv.Itoa(n),
			strconv.FormatFloat(b.Pos.X, 'f', 9, 64),
			strconv.FormatFloat(b.Vel.X, 'f', 9, 64),
			strconv.FormatFloat(u, 'f', 9, 64),
			strconv.FormatFloat(mu(u), 'f', 9, 64),
			strconv.FormatFloat(stick, 'f', 1, 64),
		})
	}

	for n := 1; n <= *steps; n++ {
		// 外力：弹簧拉回原点、线性阻尼，先于冲量求解器积分。
		b := block()
		f := -(*k)*b.Pos.X - (*c)*b.Vel.X
		b.Vel.X += f / *mass * *dt
		solver.StepCurve(w, *dt, *iters, 0, *mu0, mu)
		record(n)
	}

	if *out != "" {
		if err := os.MkdirAll(filepath.Dir(*out), 0o755); err != nil {
			fmt.Fprintln(os.Stderr, "mkdir:", err)
			os.Exit(1)
		}
		f, err := os.Create(*out)
		if err != nil {
			fmt.Fprintln(os.Stderr, "create:", err)
			os.Exit(1)
		}
		cw := csv.NewWriter(f)
		_ = cw.WriteAll(rows)
		cw.Flush()
		f.Close()
		fmt.Printf("alpha=%v steps=%d -> %s\n", *alpha, *steps, *out)
	} else {
		b := block()
		fmt.Printf("alpha=%v final x=%.6f v=%.6f\n", *alpha, b.Pos.X, b.Vel.X)
	}
}
