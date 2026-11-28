package solver

import (
	"fmt"
	"math"
	"testing"

	"gophys/internal/collide"
	"gophys/internal/model"
)

// 数值实验：N 层球堆的接触点速度残差随迭代次数的衰减。
// 残差定义为当前步所有接触的法向相对速度绝对值的最大值，单位 格/秒。
//
// 注意：本求解器在每次迭代内都做位置修正（0.5*深度），迭代数 ≥2 时
// 每步等效 Baumgarte 系数 >1，长时间运行会把堆叠推散。因此时间推进
// 用 1 次迭代（等效系数 0.5，稳定），最后一步再扩展迭代次数测残差曲线。

const (
	expDt          = 1.0 / 60
	expGravity     = -10.0
	expRestitution = 0.0
	expFriction    = 0.3
	expSettle      = 240 // 总步数，最后一步做仪表化测量
	expSettleIters = 1   // 推进阶段的迭代次数（稳定）
	expMeasureIter = 128 // 测量步的迭代上限
	expDefaultIter = 8   // 求解器默认迭代次数
	expThreshold   = 0.01
)

func expWorld(n int) *model.World {
	w := &model.World{Gravity: model.Vec2{Y: expGravity}}
	// 地面：半径 50 的静态大圆，顶点在 y=0
	w.Bodies = append(w.Bodies, model.Body{
		Pos: model.Vec2{X: 0, Y: -50}, Radius: 50, Static: true,
	})
	for i := 0; i < n; i++ {
		// 微小间隙，自由落体后进入接触
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: 0, Y: 1 + float64(i)*2.002},
			Radius: 1, Mass: 1, InvMass: 1,
		})
	}
	return w
}

func expContacts(w *model.World) []model.Contact {
	cs := make([]model.Contact, 0, 16)
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			if c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j); ok {
				cs = append(cs, c)
			}
		}
	}
	return cs
}

// expResidual 接触点速度残差：所有接触法向相对速度绝对值的最大值。
func expResidual(w *model.World, cs []model.Contact) float64 {
	m := 0.0
	for _, c := range cs {
		vn := w.Bodies[c.B].Vel.Sub(w.Bodies[c.A].Vel).Dot(c.Normal)
		if vn < 0 {
			vn = -vn
		}
		if vn > m {
			m = vn
		}
	}
	return m
}

// expStep 与 Step 同流程，但逐次迭代记录残差，返回 res[k]（k=0 为未迭代）。
func expStep(w *model.World, dt float64, iters int, restitution, friction float64) []float64 {
	for i := range w.Bodies {
		if !w.Bodies[i].Static {
			w.Bodies[i].Vel = w.Bodies[i].Vel.Add(w.Gravity.Scale(dt))
		}
	}
	cs := expContacts(w)
	res := make([]float64, 0, iters+1)
	res = append(res, expResidual(w, cs))
	for it := 0; it < iters; it++ {
		for _, c := range cs {
			resolve(w, c, restitution, friction)
		}
		res = append(res, expResidual(w, cs))
	}
	for i := range w.Bodies {
		if !w.Bodies[i].Static {
			w.Bodies[i].Pos = w.Bodies[i].Pos.Add(w.Bodies[i].Vel.Scale(dt))
		}
	}
	return res
}

// expFit 在 [lo,hi] 上拟合 log(res[k]) = a + b*k，返回公比 q=e^b 与 R²。
func expFit(res []float64, lo, hi int) (q, r2 float64) {
	var sx, sy, sxx, sxy, cnt float64
	for k := lo; k <= hi; k++ {
		y := math.Log(res[k])
		sx += float64(k)
		sy += y
		sxx += float64(k * k)
		sxy += float64(k) * y
		cnt++
	}
	b := (cnt*sxy - sx*sy) / (cnt*sxx - sx*sx)
	a := (sy - b*sx) / cnt
	mean := sy / cnt
	var ssTot, ssRes float64
	for k := lo; k <= hi; k++ {
		y := math.Log(res[k])
		f := a + b*float64(k)
		ssTot += (y - mean) * (y - mean)
		ssRes += (y - f) * (y - f)
	}
	return math.Exp(b), 1 - ssRes/ssTot
}

func TestResidualExperiment(t *testing.T) {
	layers := []int{3, 5, 8}
	kreq := make(map[int]int)
	resAtDefault := make(map[int]float64)
	bottomJit := make(map[int]float64)

	for _, n := range layers {
		w := expWorld(n)
		// 推进 239 步（1 次迭代/步，稳定），最后一步仪表化测量
		for s := 0; s < expSettle-1; s++ {
			Step(w, expDt, expSettleIters, expRestitution, expFriction)
		}
		bottomJit[n] = w.Bodies[1].Vel.Len()
		res := expStep(w, expDt, expMeasureIter, expRestitution, expFriction)

		fmt.Printf("\n=== N=%d 层，最后一步残差曲线（格/秒）===\n", n)
		for k, r := range res {
			if k > 16 && k%4 != 0 {
				continue // 中段抽稀打印
			}
			ratio := math.NaN()
			if k > 0 && res[k-1] > 0 {
				ratio = r / res[k-1]
			}
			fmt.Printf("k=%2d  res=%.6e  ratio=%.4f\n", k, r, ratio)
		}

		// 几何级数验证：在 res>1e-12 的尾部拟合
		hi := 0
		for k, r := range res {
			if r > 1e-12 {
				hi = k
			}
		}
		lo := hi / 2
		q, r2 := expFit(res, lo, hi)
		fmt.Printf("N=%d 尾部拟合: q=%.4f, R^2=%.6f (k in [%d,%d])\n", n, q, r2, lo, hi)

		// 阈值所需迭代次数
		k := -1
		for i, r := range res {
			if r < expThreshold {
				k = i
				break
			}
		}
		kreq[n] = k
		resAtDefault[n] = res[expDefaultIter]
		fmt.Printf("N=%d 残差降至 %.2f 以下所需迭代次数 k=%d\n", n, expThreshold, k)
		fmt.Printf("N=%d 默认 %d 次迭代后残差=%.6e\n", n, expDefaultIter, resAtDefault[n])
	}

	fmt.Printf("\n=== 推进阶段（1 次迭代/步）末态底层球抖动速度 ===\n")
	for _, n := range layers {
		fmt.Printf("N=%d  底层球 |v|=%.6e 格/秒\n", n, bottomJit[n])
	}

	fmt.Printf("\n=== 所需迭代次数随层数 ===\n")
	for _, n := range layers {
		fmt.Printf("N=%d  k_req=%d\n", n, kreq[n])
	}
	// 线性拟合 k_req = a + b*N
	var sx, sy, sxx, sxy, cnt float64
	for _, n := range layers {
		sx += float64(n)
		sy += float64(kreq[n])
		sxx += float64(n * n)
		sxy += float64(n * kreq[n])
		cnt++
	}
	b := (cnt*sxy - sx*sy) / (cnt*sxx - sx*sx)
	a := (sy - b*sx) / cnt
	fmt.Printf("线性拟合: k_req = %.3f + %.3f*N\n", a, b)

	fmt.Printf("\n=== 默认 %d 次迭代下最后一步残差 vs 阈值 %.2f 格/秒 ===\n", expDefaultIter, expThreshold)
	for _, n := range layers {
		r := resAtDefault[n]
		if r > expThreshold {
			fmt.Printf("N=%d  res=%.6e  超阈值, 差值=%.6e\n", n, r, r-expThreshold)
		} else {
			fmt.Printf("N=%d  res=%.6e  低于阈值, 余量=%.6e\n", n, r, expThreshold-r)
		}
	}

	fmt.Printf("\n8 层与 3 层所需迭代次数之比: %d/%d = %.3f\n",
		kreq[8], kreq[3], float64(kreq[8])/float64(kreq[3]))
}
