// 独立 ODE 积分交叉验证：用 RK4 数值积分带阻尼的下落/回弹，
// 与 Python 解析顶点模型对拍。不依赖引擎代码，自成一体。
package main

import (
	"fmt"
	"math"
)

const g = 1.0

// 下落段（向下为正）：dy/dt=v, dv/dt=g-lambda*v，返回碰地速度 u。
func fall(H, lambda, dt float64) float64 {
	y, v := 0.0, 0.0
	for y < H {
		// RK4
		f := func(vv float64) float64 { return g - lambda*vv }
		k1v := f(v)
		k2v := f(v + 0.5*dt*k1v)
		k3v := f(v + 0.5*dt*k2v)
		k4v := f(v + dt*k3v)
		vNew := v + dt*(k1v+2*k2v+2*k3v+k4v)/6.0
		yNew := y + 0.5*dt*(v+vNew) // 梯形位移
		if yNew >= H {
			// 线性插值到触地时刻
			frac := (H - y) / (yNew - y)
			return v + frac*(vNew-v)
		}
		y, v = yNew, vNew
	}
	return v
}

// 回弹段（向上为正）：dz/dt=w, dw/dt=-g-lambda*w，返回顶点高度。
func rise(u0, lambda, dt float64) float64 {
	z, w := 0.0, u0
	for w > 0 {
		f := func(ww float64) float64 { return -g - lambda*ww }
		k1w := f(w)
		k2w := f(w + 0.5*dt*k1w)
		k3w := f(w + 0.5*dt*k2w)
		k4w := f(w + dt*k3w)
		wNew := w + dt*(k1w+2*k2w+2*k3w+k4w)/6.0
		zNew := z + 0.5*dt*(w+wNew)
		if wNew <= 0 {
			frac := w / (w - wNew)
			return z + frac*(zNew-z)
		}
		z, w = zNew, wNew
	}
	return z
}

func apex(H, e, d, dt float64) float64 {
	lambda := -math.Log(d)
	u := fall(H, lambda, dt)
	return rise(e*u, lambda, dt)
}

func main() {
	e, d := 0.80, 0.95
	// Python 解析值（model.apex_height）
	py := map[float64]float64{10: 4.926247, 20: 8.897359, 40: 15.479908}
	fmt.Println(" H    Go(RK4)     Python(解析)   相对误差")
	for _, H := range []float64{10, 20, 40} {
		goV := apex(H, e, d, 0.002)
		ref := py[H]
		fmt.Printf("%4.0f  %9.5f  %12.5f  %.2e\n", H, goV, ref,
			math.Abs(goV-ref)/ref)
	}
}
