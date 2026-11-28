// 生产默认参数下五球摆的逐帧定位：修复（深度优先）前后，
// 虚假速度出现在第几帧、第几个球。直接调用生产 solver.Step。
package main

import (
	"fmt"

	"gophys/internal/model"
	"gophys/internal/solver"
)

const balls = 5

func makeWorld(v0 float64) *model.World {
	w := &model.World{}
	// 均匀重叠 0.1 格，第一帧即四接触同时存在。
	for i := 0; i < balls; i++ {
		v := 0.0
		if i == 0 {
			v = v0
		}
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: float64(i) * 1.9}, Vel: model.Vec2{X: v},
			Mass: 1, InvMass: 1, Radius: 1,
		})
	}
	return w
}

func main() {
	// 生产默认：e=0，friction=0.3（一维无切向贡献），8 迭代，带位置修正。
	for _, v0 := range []float64{1, 2, 3} {
		fmt.Printf("########## 初速度 v0=%.0f 格/秒（生产默认 e=0, 8 迭代, 深度优先修复后）##########\n", v0)
		w := makeWorld(v0)
		for f := 1; f <= 6; f++ {
			n := solver.Step(w, 1.0/60, 8, 0, 0.3)
			fmt.Printf("帧 %d 接触数=%d 速度=[", f, n)
			for i, b := range w.Bodies {
				if i > 0 {
					fmt.Print(" ")
				}
				fmt.Printf("%+.6f", b.Vel.X)
			}
			fmt.Print("]\n")
			// 标注非零（超过 1e-9）的中间球。
			var moving []int
			for i := 1; i <= 3; i++ {
				if a := w.Bodies[i].Vel.X; a > 1e-9 || a < -1e-9 {
					moving = append(moving, i)
				}
			}
			if len(moving) > 0 {
				fmt.Printf("        中间仍有速度的球编号=%v\n", moving)
			} else {
				fmt.Printf("        中间三球速度均为 0\n")
			}
		}
		fmt.Println()
	}
}
