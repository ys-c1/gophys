// drift 实验：测量静止球堆在穿透位置修正下的质心漂移。
//
// 对 全量修正(beta=1) 与 半量修正(beta=0.5) 两种修正方式、三组迭代次数：
//   - 质心净漂移速度（格/步），并分解为 修正累加项 + 速度积分项
//   - 修正量均值 与 k·穿透深度均值 的对照（k = iters*beta），验证恒等式
//   - 与阈值 1e-4 格/步 比较，超阈值报数
//
// 质心曲线写 CSV 供监控面板绘图。
package main

import (
	"flag"
	"fmt"
	"os"
	"strconv"
	"strings"

	"gophys/internal/model"
	"gophys/internal/solver"
)

const threshold = 1e-4 // 漂移阈值，格/步

type config struct {
	iters int
	beta  float64
}

func (c config) name() string {
	if c.beta == 1 {
		return fmt.Sprintf("full-iters%d", c.iters)
	}
	return fmt.Sprintf("half-iters%d", c.iters)
}

// buildPile 搭一个静止球堆：一排静态圆做平坦地面，上面码金字塔。
func buildPile() *model.World {
	w := &model.World{Gravity: model.Vec2{Y: -9.8}}
	// 地面：半径 1 的静态圆排成一行，顶点在 y=1，足够宽防止滚散。
	for x := -20.0; x <= 20.0; x += 2 {
		w.Bodies = append(w.Bodies, model.Body{Pos: model.Vec2{X: x, Y: 0}, Radius: 1, Static: true})
	}
	const r = 0.5
	rows := []int{5, 4, 3}
	y := 1.0 + r
	for _, n := range rows {
		x0 := -float64(n-1) * r // 相邻球心距 2r，居中
		for i := 0; i < n; i++ {
			w.Bodies = append(w.Bodies, model.Body{
				Pos:     model.Vec2{X: x0 + float64(i)*2*r, Y: y},
				Radius:  r,
				Mass:    1,
				InvMass: 1,
			})
		}
		y += 2 * r * 0.8660254
	}
	return w
}

func dynMass(w *model.World) float64 {
	m := 0.0
	for _, b := range w.Bodies {
		if !b.Static {
			m += b.Mass
		}
	}
	return m
}

func cmY(w *model.World) float64 {
	sum, m := 0.0, 0.0
	for _, b := range w.Bodies {
		if b.Static {
			continue
		}
		sum += b.Mass * b.Pos.Y
		m += b.Mass
	}
	return sum / m
}

func cmVelY(w *model.World) float64 {
	sum, m := 0.0, 0.0
	for _, b := range w.Bodies {
		if b.Static {
			continue
		}
		sum += b.Mass * b.Vel.Y
		m += b.Mass
	}
	return sum / m
}

// bounds 返回动态球的最低 y 与最远 |x|，用于检测沉底/滚散。
func bounds(w *model.World) (minY, maxAbsX float64) {
	minY = 1e9
	for _, b := range w.Bodies {
		if b.Static {
			continue
		}
		if b.Pos.Y < minY {
			minY = b.Pos.Y
		}
		if x := b.Pos.X; x < -maxAbsX {
			maxAbsX = -x
		} else if x > maxAbsX {
			maxAbsX = x
		}
	}
	return minY, maxAbsX
}

// slope 对 ys 做最小二乘拟合，返回斜率（每步）。
func slope(ys []float64) float64 {
	n := float64(len(ys))
	var sx, sy, sxx, sxy float64
	for i, y := range ys {
		x := float64(i)
		sx += x
		sy += y
		sxx += x * x
		sxy += x * y
	}
	return (n*sxy - sx*sy) / (n*sxx - sx*sx)
}

func run(cfg config, steps, settle int, dt float64, csv *os.File) {
	w := buildPile()
	M := dynMass(w)
	cm0 := cmY(w)

	var cmSeries, corrSeries []float64
	corrAcc, velAcc := 0.0, 0.0
	var corrCMsum, velSum, depthSum, corrRawSum float64
	var fires, nSteps int

	for s := 0; s < steps; s++ {
		st := solver.StepCorr(w, dt, cfg.iters, 0, 0.3, cfg.beta)
		cStep := st.CorrCM.Y / M // 本步质心修正位移（格）
		vStep := cmVelY(w) * dt  // 本步速度积分位移（格）
		corrAcc += cStep
		velAcc += vStep
		if s >= settle {
			cmSeries = append(cmSeries, cmY(w)-cm0)
			corrSeries = append(corrSeries, corrAcc)
			corrCMsum += cStep
			velSum += vStep
			depthSum += st.DepthSum
			corrRawSum += st.CorrRaw
			fires += st.Fires
			nSteps++
		}
		if csv != nil && s%10 == 0 {
			fmt.Fprintf(csv, "%s,%d,%.9f,%.9f,%.9f\n", cfg.name(), s, cmY(w)-cm0, corrAcc, velAcc)
		}
	}

	driftNet := slope(cmSeries)    // 净漂移速度
	driftCorr := slope(corrSeries) // 修正累加的漂移速度
	meanCorr := corrCMsum / float64(nSteps)
	meanVel := velSum / float64(nSteps)
	meanDepth := depthSum / float64(nSteps) // 每步深度和（对所有接触）
	meanRaw := corrRawSum / float64(nSteps) // 每步修正量和（未对消）
	k := float64(cfg.iters) * cfg.beta
	fireFrac := float64(fires) / float64(nSteps*cfg.iters*stContacts(w))
	minY, maxX := bounds(w)

	verdict := "达标"
	if driftCorr > threshold {
		verdict = "超阈值"
	}
	fmt.Printf("%-13s k=%4.1f | 漂移(修正累加)=%+.3e 净漂移=%+.3e 速度积分=%+.3e | 深度和均值=%.3e 修正和/(k·深度和)=%.4f 触发率=%.3f | minY=%.3f max|x|=%.2f | %s\n",
		cfg.name(), k, driftCorr, driftNet, meanVel,
		meanDepth, meanRaw/(k*meanDepth), fireFrac, minY, maxX, verdict)
	_ = meanCorr
}

// stContacts 返回当前接触数（用于触发率分母）。
func stContacts(w *model.World) int {
	n := 0
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			d := w.Bodies[j].Pos.Sub(w.Bodies[i].Pos)
			if d.Len() < w.Bodies[i].Radius+w.Bodies[j].Radius {
				n++
			}
		}
	}
	return n
}

func main() {
	steps := flag.Int("steps", 4000, "总步数")
	settle := flag.Int("settle", 1000, "前多少步不计入统计")
	dt := flag.Float64("dt", 1.0/60, "时间步")
	csvPath := flag.String("csv", "", "曲线 CSV 输出路径")
	itersList := flag.String("iters", "2,4,8", "迭代次数组，逗号分隔")
	flag.Parse()

	var groups []int
	for _, s := range strings.Split(*itersList, ",") {
		n, err := strconv.Atoi(strings.TrimSpace(s))
		if err != nil || n <= 0 {
			fmt.Fprintln(os.Stderr, "非法迭代次数:", s)
			os.Exit(2)
		}
		groups = append(groups, n)
	}

	var csv *os.File
	if *csvPath != "" {
		f, err := os.Create(*csvPath)
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
		defer f.Close()
		fmt.Fprintln(f, "config,step,cm_y,corr_acc,vel_acc")
		csv = f
	}

	fmt.Printf("阈值=%.0e 格/步, 步数=%d (前 %d 步为稳定段), dt=%.5f\n", threshold, *steps, *settle, *dt)
	for _, beta := range []float64{1.0, 0.5} {
		for _, iters := range groups {
			run(config{iters: iters, beta: beta}, *steps, *settle, *dt, csv)
		}
	}
}
