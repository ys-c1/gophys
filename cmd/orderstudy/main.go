// orderstudy 对照实验：验证接触顺序由刚体编号决定时的可复现性，
// 以及编号排列改变求解顺序后位置差随接触数的增长规律。
//
// 场景：地板与天花板夹紧的竖直压缩柱。两端静态大圆，间距 0.99n，
// 强制总穿透 0.01n > 0，全部 n+1 个接触（地板、天花板、相邻圆）恒闭合，
// 两种编号排列的接触总数必然相等，差异只可能来自求解顺序。
// 重力使冲量求解每步真正工作。
//
// 求解器的位置修正按步首检测的深度每次迭代施加 0.5·depth（深度在迭代间
// 不刷新），iters 次迭代等价每步 0.5·iters 倍穿透修正。链式接触图的
// 拉普拉斯特征值趋近 4，iters>=2 时增益 |1-0.5·iters·λ|>1，位置振荡
// 发散（实测柱体崩塌）；iters=1 且小重力（-0.01）时两档接触数均恒定。
package main

import (
	"fmt"
	"math"
	"os"

	"gophys/api"
)

const (
	steps   = 600
	dt      = 1.0 / 60
	radius  = 0.5
	spacing = 0.99 // 初始每对穿透 0.01
	gravity = -0.01
	iters   = 1
)

// bodySpec 描述一个物理体，label 用于打印求解顺序。
type bodySpec struct {
	pos         api.Vec2
	radius      float64
	mass        float64
	label       string
	dynamic     bool
	identityKey float64 // 动态圆的初始 y，作为物理身份
}

// buildScene 生成 n 个动态圆的竖直压缩柱，地板与天花板为静态大圆。
func buildScene(n int) []bodySpec {
	ceil := 0.99 * float64(n) // 天花板表面 y
	bodies := []bodySpec{
		{pos: api.Vec2{X: 0, Y: -10}, radius: 10, mass: -1, label: "FL"},
	}
	for i := 0; i < n; i++ {
		y := 0.495 + float64(i)*spacing
		bodies = append(bodies, bodySpec{
			pos: api.Vec2{X: 0, Y: y}, radius: radius, mass: 1,
			label: fmt.Sprintf("c%d", i), dynamic: true, identityKey: y,
		})
	}
	bodies = append(bodies, bodySpec{
		pos: api.Vec2{X: 0, Y: ceil + 10}, radius: 10, mass: -1, label: "CE",
	})
	return bodies
}

type runResult struct {
	positions     []api.Vec2 // 动态圆末态位置，按 identityKey 升序
	totalContacts int
	perStep       int  // 每步接触数（要求恒为 n+1）
	perStepStable bool
	solveOrder    []string // 首步接触求解顺序（物理标签）
}

func run(n int, reverse bool) runResult {
	opt := api.DefaultOptions() // 恢复 0，摩擦 0.3
	opt.GravityY = gravity
	opt.Iterations = iters
	w, err := api.NewWorld(opt)
	if err != nil {
		fmt.Fprintln(os.Stderr, "world:", err)
		os.Exit(1)
	}
	bodies := buildScene(n)
	if reverse {
		for i, j := 0, len(bodies)-1; i < j; i, j = i+1, j-1 {
			bodies[i], bodies[j] = bodies[j], bodies[i]
		}
	}
	idLabel := make([]string, 0, len(bodies))
	type dyn struct {
		id  int
		key float64
	}
	var dyns []dyn
	for _, b := range bodies {
		id := w.AddBody(b.pos, b.radius, b.mass)
		idLabel = append(idLabel, b.label)
		if b.dynamic {
			dyns = append(dyns, dyn{id: id, key: b.identityKey})
		}
	}
	// 首步求解顺序：api.Contacts 与 solver 同为 i<j 扫描，顺序一致。
	var order []string
	for _, ct := range api.Contacts(w) {
		order = append(order, fmt.Sprintf("(%s,%s)", idLabel[ct.A], idLabel[ct.B]))
	}
	res := runResult{solveOrder: order, perStepStable: true}
	for s := 0; s < steps; s++ {
		c, err := api.Step(w, opt, dt)
		if err != nil {
			fmt.Fprintln(os.Stderr, "step:", err)
			os.Exit(1)
		}
		if s == 0 {
			res.perStep = c
		} else if c != res.perStep {
			res.perStepStable = false
		}
		res.totalContacts += c
	}
	// 按物理身份（初始 y）升序取末态位置。
	for i := 0; i < len(dyns); i++ {
		for j := i + 1; j < len(dyns); j++ {
			if dyns[j].key < dyns[i].key {
				dyns[i], dyns[j] = dyns[j], dyns[i]
			}
		}
	}
	for _, d := range dyns {
		res.positions = append(res.positions, w.Bodies[d.id].Pos)
	}
	return res
}

// relDiff 返回两组位置的相对差百分比：Σ|Δp| / Σ|pRef| × 100，以及逐体最大相对差。
func relDiff(ref, other []api.Vec2) (agg float64, maxBody float64) {
	var num, den float64
	for i := range ref {
		d := math.Hypot(ref[i].X-other[i].X, ref[i].Y-other[i].Y)
		m := math.Hypot(ref[i].X, ref[i].Y)
		num += d
		den += m
		if m > 0 && d/m > maxBody {
			maxBody = d / m
		}
	}
	return num / den * 100, maxBody * 100
}

func identical(a, b []api.Vec2) bool {
	if len(a) != len(b) {
		return false
	}
	for i := range a {
		if a[i] != b[i] {
			return false
		}
	}
	return true
}

func main() {
	// 动态圆数 -> 每步接触数（n 个圆 + 地板 + 天花板 = n+1 个接触）
	levels := []struct{ n, contacts int }{{3, 4}, {15, 16}}

	fmt.Println("== 实验1：编号顺序固定时结果可复现（同排列跑两次，逐位比较） ==")
	for _, lv := range levels {
		for _, rev := range []bool{false, true} {
			r1 := run(lv.n, rev)
			r2 := run(lv.n, rev)
			name := "正序"
			if rev {
				name = "逆序"
			}
			fmt.Printf("接触档=%d 排列=%s: 两次运行逐位一致=%v (每步接触=%d 稳定=%v 总接触=%d)\n",
				lv.contacts, name, identical(r1.positions, r2.positions), r1.perStep, r1.perStepStable, r1.totalContacts)
		}
	}

	fmt.Println("\n== 实验2：编号排列改变求解顺序（首步接触求解顺序） ==")
	runs := map[int][2]runResult{}
	for _, lv := range levels {
		a := run(lv.n, false)
		b := run(lv.n, true)
		runs[lv.contacts] = [2]runResult{a, b}
		fmt.Printf("接触档=%d 正序求解顺序: %v\n", lv.contacts, a.solveOrder)
		fmt.Printf("接触档=%d 逆序求解顺序: %v\n", lv.contacts, b.solveOrder)
	}

	fmt.Println("\n== 实验3：两排列位置差（相对百分比）与接触总数核对 ==")
	d := map[int]float64{}
	for _, lv := range levels {
		a, b := runs[lv.contacts][0], runs[lv.contacts][1]
		agg, maxBody := relDiff(a.positions, b.positions)
		d[lv.contacts] = agg
		fmt.Printf("接触档=%d: 总接触 正序=%d 逆序=%d 相等=%v | 位置差(聚合)=%.9f%% 逐体最大=%.9f%%\n",
			lv.contacts, a.totalContacts, b.totalContacts,
			a.totalContacts == b.totalContacts, agg, maxBody)
	}

	fmt.Println("\n== 增长阶与交叉核对 ==")
	k := math.Log(d[16]/d[4]) / math.Log(16.0/4.0)
	fmt.Printf("增长阶 k = ln(d16/d4)/ln(16/4) = %.4f\n", k)
	// 线性增长（k=1）预言：d16 = 4 * d4
	pred16 := 4 * d[4]
	dev16 := (d[16] - pred16) / pred16 * 100
	pred4 := d[16] / 4
	dev4 := (d[4] - pred4) / pred4 * 100
	fmt.Printf("线性预言 d16=4*d4=%.9f%%，实测 %.9f%%，偏差=%.4f%%（阈值 0.1%%）\n", pred16, d[16], dev16)
	fmt.Printf("线性预言 d4=d16/4=%.9f%%，实测 %.9f%%，偏差=%.4f%%（阈值 0.1%%）\n", pred4, d[4], dev4)
	fmt.Printf("两组位置差逐一比较：d16 - d4 = %.9f 个百分点\n", d[16]-d[4])
}
