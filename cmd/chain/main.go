// chain 模拟三球一维连锁对撞，核对末球动能占比的解析公式。
//
// 初始状态：球1以速度 v0 运动，球2、球3静止，三球沿 X 轴排列并留小间隙，
// 保证每次只有一对接触（顺序二次碰撞）。无重力、无摩擦。
package main

import (
	"fmt"
	"math"
	"os"

	"gophys/api"
)

type config struct {
	name    string
	masses  [3]float64
	note    string
}

var configs = []config{
	{"边界解 1:r:r (r=3-2√2)", [3]float64{1, 3 - 2*math.Sqrt2, 3 - 2*math.Sqrt2}, "e=1 判别式零点，恰取一半动能"},
	{"区域内 1:1:1", [3]float64{1, 1, 1}, "等质量牛顿摆"},
	{"区域外 1:10:100", [3]float64{1, 10, 100}, "质量比落在可行域外"},
}

// g(z)=z/(1+z)^2，单次二元碰撞传递函数。
func g(z float64) float64 { return z / (1 + z) / (1 + z) }

// analyticR 返回末球动能 / 初始总动能的解析值。
func analyticR(m [3]float64, e float64) float64 {
	a := m[1] / m[0]
	b := m[2] / m[1]
	return math.Pow(1+e, 4) * g(a) * g(b)
}

func run(c config, e float64, dt float64, steps int) (vels [3]float64, ke [3]float64, events int, rMeasured float64) {
	opt := api.Options{Iterations: 8, Restitution: e, Friction: 0, GravityY: 0}
	w, err := api.NewWorld(opt)
	if err != nil {
		panic(err)
	}
	const gap = 0.02
	const r = 1.0
	for i, mass := range c.masses {
		x := float64(i) * (2*r + gap)
		w.AddBody(api.Vec2{X: x, Y: 0}, r, mass)
	}
	w.Bodies[0].Vel = api.Vec2{X: 1, Y: 0}
	ke0 := 0.5 * c.masses[0] // 初始动能 0.5*m1*v0^2，v0=1

	// 统计碰撞“事件”：每对球从无接触变为有接触记一次。
	inContact := map[[2]int]bool{}
	for n := 0; n < steps; n++ {
		api.Step(w, opt, dt)
		contacts := api.Contacts(w)
		touching := map[[2]int]bool{}
		for _, ct := range contacts {
			key := [2]int{ct.A, ct.B}
			touching[key] = true
			if !inContact[key] {
				events++
			}
		}
		inContact = touching
	}
	for i := range c.masses {
		b := w.Bodies[i]
		vels[i] = b.Vel.X
		ke[i] = 0.5 * b.Mass * b.Vel.Dot(b.Vel)
	}
	rMeasured = ke[2] / ke0
	return
}

func main() {
	const dt = 1e-3
	const steps = 2000
	fmt.Printf("dt=%v steps=%d (模拟时长 %.2fs)，间隙 0.02，v0=1，无摩擦无重力\n\n", dt, steps, dt*steps)
	fmt.Printf("%-22s e    解析R      仿真R      偏差        碰撞  末球实测占比  判定\n", "配置")
	fail := false
	for _, c := range configs {
		for _, e := range []float64{1.0, 0.5} {
			vels, ke, events, rM := run(c, e, dt, steps)
			rA := analyticR(c.masses, e)
			verdict := "可达一半"
			if rA < 0.5 {
				verdict = fmt.Sprintf("域外，实际 %.4f%%", 100*rM)
			} else if math.Abs(rA-0.5) < 1e-9 {
				verdict = "边界，恰 50%"
			}
			ok := math.Abs(rM-rA) < 1e-6
			if !ok {
				fail = true
			}
			fmt.Printf("%-22s %.1f  %.8f  %.8f  %.2e  %d     %8.4f%%  %s\n",
				c.name, e, rA, rM, math.Abs(rM-rA), events, 100*rM, verdict)
			if !ok {
				fmt.Printf("  !! 解析与仿真不一致: vels=%v ke=%v\n", vels, ke)
			}
		}
	}
	fmt.Printf("\n临界恢复系数 e_c=2^(3/4)-1=%.9f；e=0.5 时 Rmax=k/16=%.9f < 0.5，可行域为空\n",
		math.Pow(2, 0.75)-1, math.Pow(1.5, 4)/16)
	if fail {
		os.Exit(1)
	}
}
