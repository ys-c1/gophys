// 球落可动平台：验证反弹速度关于质量比的单调函数与二次弹起阈值。
//
// 理论（一维对心碰撞，平台初始静止，碰前球速 v，恢复系数 e，质量比 r = M/m）：
//
//	v_ball' = v·(e·r − 1)/(r + 1)   —— 关于 r 单调递增（导数 v(1+e)/(r+1)² > 0）
//	阈值 r* = 1/e：r < r* 球不离地（贴着平台走），r > r* 二次弹起
//	弹起高度 h = v_ball'²/(2g)
//
// 实验设计：碰撞前不开重力（等价于平台由地面支撑、球以速度 v0 撞上的标准理想化），
// 碰撞发生的下一步起开重力，测球相对接触点的最大上升高度。
package main

import (
	"flag"
	"fmt"
	"math"

	"gophys/api"
)

type result struct {
	ratio   float64
	impact  float64 // 实测碰前球速（向下取正）
	rebMeas float64 // 实测碰后球速（向上为正）
	rebPred float64 // 理论碰后球速
	hMeas   float64 // 实测二次弹起高度（格）
	hPred   float64 // 理论弹起高度（格）
}

func run(ratio, e, g, v0, dt float64, maxSteps int) result {
	opt := api.DefaultOptions()
	opt.Restitution = e
	opt.Friction = 0
	opt.GravityY = 0 // 碰撞前无重力：平台静止、球匀速
	w, err := api.NewWorld(opt)
	if err != nil {
		panic(err)
	}
	w.AddBody(api.Vec2{X: 0, Y: 0}, 5, ratio) // 平台：半径 5，质量 M = ratio
	w.AddBody(api.Vec2{X: 0, Y: 6}, 1, 1)     // 球：半径 1，质量 m = 1，与平台相切
	w.Bodies[1].Vel = api.Vec2{X: 0, Y: -v0}

	res := result{ratio: ratio}
	contacted := false
	contactY := 0.0
	maxY := 0.0
	for i := 0; i < maxSteps; i++ {
		n, err := api.Step(w, opt, dt)
		if err != nil {
			panic(err)
		}
		ball := w.Bodies[1]
		if !contacted {
			if n > 0 {
				contacted = true
				contactY = ball.Pos.Y
				maxY = ball.Pos.Y
				res.impact = v0 // 无重力段速度不变，碰前速度即 v0
				res.rebMeas = ball.Vel.Y
				// 碰撞后开重力（重力存在 World 上，需直接改世界），球做抛体运动
				w.Gravity = api.Vec2{X: 0, Y: -g}
			}
		} else {
			if ball.Pos.Y > maxY {
				maxY = ball.Pos.Y
			}
			// 球已回落到接触点以下，弹起过程结束
			if ball.Pos.Y < contactY-0.5 {
				break
			}
		}
	}
	res.rebPred = (e*ratio - 1) / (ratio + 1) * res.impact
	res.hMeas = maxY - contactY
	if res.rebPred > 0 {
		res.hPred = res.rebPred * res.rebPred / (2 * g)
	}
	return res
}

func main() {
	e := flag.Float64("e", 0.6, "恢复系数")
	g := flag.Float64("g", 9.8, "重力加速度（格/秒²）")
	v0 := flag.Float64("v0", 20, "球撞平台速度（格/秒）")
	dt := flag.Float64("dt", 1.0/240, "时间步（秒）")
	flag.Parse()

	threshold := 1 / *e
	fmt.Printf("恢复系数 e=%.2f  反弹速度 v'(r)=v·(e·r−1)/(r+1)（单调递增）  阈值 r*=1/e=%.6f\n", *e, threshold)

	// 单调性扫描：反弹速度随质量比递增，且在 r* 处过零
	fmt.Println("单调性扫描（理论值）:")
	prev := math.Inf(-1)
	mono := true
	for r := 0.5; r <= 4.01; r += 0.5 {
		v := (*e*r - 1) / (r + 1) * *v0
		if v < prev {
			mono = false
		}
		prev = v
		fmt.Printf("  r=%4.1f  v'=%+8.4f 格/秒\n", r, v)
	}
	fmt.Printf("单调递增: %v\n\n", mono)

	ratios := []float64{1.5, 2.5, 10}
	fmt.Printf("%6s | %8s | %10s %10s | %10s %10s | %s\n",
		"r=M/m", "碰前速度", "反弹速实测", "反弹速理论", "高度实测", "高度理论", "判定")
	maxErr := 0.0
	for _, r := range ratios {
		res := run(r, *e, *g, *v0, *dt, 20000)
		errH := math.Abs(res.hMeas - res.hPred)
		if errH > maxErr {
			maxErr = errH
		}
		verdict := "贴平台一起走（阈值下，不弹起）"
		if r > threshold {
			verdict = "二次弹起（阈值上）"
		}
		fmt.Printf("%6.2f | %8.4f | %10.4f %10.4f | %10.4f %10.4f | %s\n",
			r, res.impact, res.rebMeas, res.rebPred, res.hMeas, res.hPred, verdict)
	}
	fmt.Printf("高度最大绝对误差（三组归一为单个数）: %.6f 格\n", maxErr)
}
