// audit 复现多层球叠放场景，按接触逐次记录位置修正位移，
// 并以 W = 修正位移 × 法向力 计算位置修正对静止接触注入的功。
package main

import (
	"flag"
	"fmt"
	"math"
	"os"

	"gophys/internal/model"
	"gophys/internal/solver"
)

type contactKey struct{ a, b int }

type stepRecord struct {
	displacement map[contactKey]float64 // 沿法向的累计相对分离位移 Δ
	impulse      map[contactKey]float64 // 沿法向的累计冲量 Jn
	depth0       map[contactKey]float64 // 该步首次接触时的穿透深度
	firedIters   map[contactKey]int
}

func kinetic(w *model.World) float64 {
	sum := 0.0
	for _, b := range w.Bodies {
		if b.Static {
			continue
		}
		sum += 0.5 * b.Mass * b.Vel.Dot(b.Vel)
	}
	return sum
}

// stackWorld 构建 N 层球：0 号为静态地面，1..N 为动态球，1 在最下。
func stackWorld(n int, g float64) *model.World {
	w := &model.World{Gravity: model.Vec2{Y: -g}}
	// 半径 100 的静态圆，顶面位于 y=0
	w.Bodies = append(w.Bodies, model.Body{
		Pos: model.Vec2{Y: -100}, Radius: 100, Static: true,
	})
	for i := 1; i <= n; i++ {
		w.Bodies = append(w.Bodies, model.Body{
			Pos:     model.Vec2{Y: float64(2*i - 1)}, // 半径 1，恰好相切
			Vel:     model.Vec2{},
			Mass:    1,
			InvMass: 1,
			Radius:  1,
		})
	}
	return w
}

func main() {
	layers := flag.Int("layers", 10, "球的层数")
	steps := flag.Int("steps", 600, "仿真步数")
	grav := flag.Float64("gravity", 9.8, "重力加速度大小")
	dt := flag.Float64("dt", 1.0/60, "时间步")
	iters := flag.Int("iters", 8, "求解迭代次数")
	flag.Parse()

	n := *layers
	w := stackWorld(n, *grav)
	m := 1.0

	// 静态承载：接触 (i-1, i)（地面编号 0，球 i 在第 i 层），法向力 = 上方球重。
	staticLoad := func(k contactKey) float64 {
		top := k.b // 接触上方物体编号即层号（地面为 0）
		return float64(n-top+1) * m * *grav
	}
	contactName := func(k contactKey) string {
		if k.a == 0 {
			return fmt.Sprintf("L1-ground")
		}
		return fmt.Sprintf("L%d-L%d", k.b, k.a)
	}

	type cum struct {
		disp, imp, wLoad, wImp float64
		persistSteps           int
	}
	total := map[contactKey]*cum{}
	var cumWLoad, cumWImp, cumKE float64
	maxStepW := 0.0
	minEventW := 1.0 // 单次修正事件的最小注入功（应恒 >= 0）
	eventCnt := 0
	var keSeries []float64
	var steadySum float64

	for s := 0; s < *steps; s++ {
		_, events := solver.StepAudited(w, *dt, *iters, 0, 0.3)
		rec := stepRecord{
			displacement: map[contactKey]float64{},
			impulse:      map[contactKey]float64{},
			depth0:       map[contactKey]float64{},
			firedIters:   map[contactKey]int{},
		}
		for _, e := range events {
			k := contactKey{e.A, e.B}
			if _, ok := rec.depth0[k]; !ok {
				rec.depth0[k] = e.Depth
			}
			rec.displacement[k] += e.RelSep
			rec.impulse[k] += e.ImpulseN
			rec.firedIters[k]++
			// 单次事件注入功 = 静载法向力 × 本次相对分离位移，检查符号
			if w := staticLoad(k) * e.RelSep; w < minEventW {
				minEventW = w
			}
			eventCnt++
		}
		stepWLoad, stepWImp := 0.0, 0.0
		for k, disp := range rec.displacement {
			c, ok := total[k]
			if !ok {
				c = &cum{}
				total[k] = c
			}
			fLoad := staticLoad(k)
			fImp := rec.impulse[k] / *dt
			wLoad := fLoad * disp
			wImp := fImp * disp
			c.disp += disp
			c.imp += rec.impulse[k]
			c.wLoad += wLoad
			c.wImp += wImp
			c.persistSteps++
			stepWLoad += wLoad
			stepWImp += wImp
			if s >= *steps/2 {
				steadySum += wLoad
			}
		}
		cumWLoad += stepWLoad
		cumWImp += stepWImp
		ke := kinetic(w)
		cumKE += ke
		if stepWLoad > maxStepW {
			maxStepW = stepWLoad
		}
		if s%60 == 0 || s == *steps-1 {
			keSeries = append(keSeries, ke)
		}
	}
	steadySteps := *steps - *steps/2

	fmt.Printf("=== 叠球审计: layers=%d steps=%d dt=%.6f g=%.2f iters=%d ===\n", n, *steps, *dt, *grav, *iters)
	fmt.Println("--- 动能轨迹（每 60 步采样，单位 J）---")
	for i, ke := range keSeries {
		at := i * 60
		if i == len(keSeries)-1 {
			at = *steps - 1
		}
		fmt.Printf("  step=%4d  KE=%.6e\n", at, ke)
	}

	fmt.Println("--- 逐接触累计（按层自下而上）---")
	fmt.Printf("  %-10s %8s %14s %14s %14s %14s %10s\n",
		"contact", "active%", "sumDisp(m)", "F_load(N)", "W_load(J)", "W_imp(J)", "sumJn")
	// 按层号排序输出
	for layer := 1; layer <= n; layer++ {
		var k contactKey
		if layer == 1 {
			k = contactKey{0, 1}
		} else {
			k = contactKey{layer - 1, layer}
		}
		c := total[k]
		if c == nil {
			fmt.Printf("  %-10s  无接触记录\n", contactName(k))
			continue
		}
		fmt.Printf("  %-10s %7.1f%% %14.6e %14.6e %14.6e %14.6e %10.4f\n",
			contactName(k),
			100*float64(c.persistSteps)/float64(*steps),
			c.disp, staticLoad(k), c.wLoad, c.wImp, c.imp)
	}

	fmt.Println("--- 汇总 ---")
	fmt.Printf("  修正事件总数                      = %d，单次事件最小注入功 = %.3e J（恒非负即证 W>=0）\n", eventCnt, minEventW)
	fmt.Printf("  累计注入 W_load（静载法向力口径） = %.6e J\n", cumWLoad)
	fmt.Printf("  累计注入 W_imp （冲量法向力口径） = %.6e J\n", cumWImp)
	fmt.Printf("  单步最大注入（静载口径）          = %.6e J\n", maxStepW)
	fmt.Printf("  步均注入（静载口径）              = %.6e J/step\n", cumWLoad/float64(*steps))
	fmt.Printf("  步均动能                          = %.6e J\n", cumKE/float64(*steps))
	fmt.Printf("  末态动能                          = %.6e J\n", kinetic(w))

	fmt.Printf("  稳态步均注入（后 %d 步，静载口径）= %.6e J/step\n", steadySteps, steadySum/float64(steadySteps))

	// 末态位置：肉眼确认球叠基本停在原地（仅抖动）
	fmt.Println("--- 末态位置/速度 ---")
	for i, b := range w.Bodies {
		fmt.Printf("  body=%d pos=(%.6f,%.6f) vel=(%.6f,%.6f)\n", i, b.Pos.X, b.Pos.Y, b.Vel.X, b.Vel.Y)
	}
	if math.IsNaN(cumWLoad) {
		os.Exit(1)
	}
}
