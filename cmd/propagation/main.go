// Command propagation 测量顺序冲量求解中信息沿球链的传播。
//
// 两个模型：
//   - frozen：只做速度冲量、位置冻结，一次 sweep 即一次迭代，冲量方向沿 x。
//   - engine：直接调用 api.Step，保留位置修正与摩擦力，用刚体编号隐式决定接触顺序。
//
// 链的编号约定：tip-first，球 0 是自由末端（被观测响应的一端），球 n-1 是根端
// （冲量输入端）。可选地在根端外再加一个撞球 n（速度 -1 指向根端）。
package main

import (
	"fmt"
	"math"
	"sort"

	"gophys/api"
	"gophys/internal/collide"
	"gophys/internal/model"
)

const spacing = 1.9

func collect(w *model.World) []model.Contact {
	cs := make([]model.Contact, 0, 128)
	for i := 0; i < len(w.Bodies); i++ {
		for j := i + 1; j < len(w.Bodies); j++ {
			if c, ok := collide.Pair(&w.Bodies[i], &w.Bodies[j], i, j); ok {
				cs = append(cs, c)
			}
		}
	}
	return cs
}

func resolveVel(w *model.World, c model.Contact, e float64) {
	a, b := &w.Bodies[c.A], &w.Bodies[c.B]
	vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
	if vn > 0 {
		return
	}
	iv := a.InvMass + b.InvMass
	if iv <= 0 {
		return
	}
	j := -(1 + e) * vn / iv
	imp := c.Normal.Scale(j)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	}
}

type scene struct {
	w    *model.World
	cs   []model.Contact
	n    int // 链长（球数，不含撞球）
	imp  bool
	src  int // 冲量输入端刚体编号
	tip  int // 观测端刚体编号
	vref float64
}

// makeScene 建 n 球链 + 可选撞球，冲量从根端进入。球 k 在 x=k*spacing。
func makeScene(n int, imp bool) *scene {
	w := &model.World{}
	for k := 0; k < n; k++ {
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: float64(k) * spacing}, Radius: 1, Mass: 1, InvMass: 1,
		})
	}
	s := &scene{w: w, n: n, imp: imp, tip: 0, src: n - 1, vref: 1.0 / float64(n)}
	if imp {
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: float64(n) * spacing}, Radius: 1, Mass: 1, InvMass: 1,
		})
		w.Bodies[n].Vel = model.Vec2{X: -1}
		s.src = n
		s.vref = 1.0 / float64(n+1)
	} else {
		w.Bodies[n-1].Vel = model.Vec2{X: -1}
	}
	s.cs = collect(w)
	return s
}

func (s *scene) refresh() { s.cs = collect(s.w) }

// ---- 两种顺序 ----

// indexAsc：按接触列表原序（= 按刚体编号升序），即引擎现状（tip→root→imp）。
func indexAsc(cs []model.Contact) []model.Contact {
	out := make([]model.Contact, len(cs))
	copy(out, cs)
	return out
}

// hopsFromSource：从冲量输入端做 BFS，按到源的最小跳数升序排列接触。
// 链上这等价于 root→tip；分叉结构上则是按传播层数从内到外。
func hopsFromSource(cs []model.Contact, nBodies, src int) []model.Contact {
	adj := make([][]int, nBodies) // 每个刚体挂接触下标
	for k, c := range cs {
		adj[c.A] = append(adj[c.A], k)
		adj[c.B] = append(adj[c.B], k)
	}
	dist := make([]int, nBodies)
	for i := range dist {
		dist[i] = -1
	}
	dist[src] = 0
	queue := []int{src}
	for len(queue) > 0 {
		v := queue[0]
		queue = queue[1:]
		for _, k := range adj[v] {
			c := cs[k]
			other := c.A
			if other == v {
				other = c.B
			}
			if dist[other] == -1 {
				dist[other] = dist[v] + 1
				queue = append(queue, other)
			}
		}
	}
	out := make([]model.Contact, len(cs))
	copy(out, cs)
	sort.SliceStable(out, func(i, j int) bool {
		ki := minInt(dist[out[i].A], dist[out[i].B])
		kj := minInt(dist[out[j].A], dist[out[j].B])
		return ki < kj
	})
	return out
}

func minInt(a, b int) int {
	if a < b {
		return a
	}
	return b
}

// autoFromImpactW 带世界的版本。
func autoFromImpactW(w *model.World) func([]model.Contact, int, int) []model.Contact {
	return func(cs []model.Contact, nBodies, _ int) []model.Contact {
		best := -1
		bestVn := 0.0
		for k, c := range cs {
			vn := w.Bodies[c.B].Vel.Sub(w.Bodies[c.A].Vel).Dot(c.Normal)
			if vn < bestVn {
				bestVn = vn
				best = k
			}
		}
		// 源 = 该接触中沿法向朝对方运动更快的那个刚体（速度在 n 上为正的 A 或为负的 B）。
		seeds := []int{}
		if best >= 0 {
			c := cs[best]
			va := w.Bodies[c.A].Vel.Dot(c.Normal)
			vb := w.Bodies[c.B].Vel.Dot(c.Normal)
			seed := c.B
			if va > -vb {
				seed = c.A
			}
			seeds = append(seeds, seed)
		}
		adj := make([][]int, nBodies)
		for k, c := range cs {
			adj[c.A] = append(adj[c.A], k)
			adj[c.B] = append(adj[c.B], k)
		}
		dist := make([]int, nBodies)
		for i := range dist {
			dist[i] = -1
		}
		q := []int{}
		for _, sd := range seeds {
			if dist[sd] != 0 {
				dist[sd] = 0
				q = append(q, sd)
			}
		}
		for len(q) > 0 {
			v := q[0]
			q = q[1:]
			for _, k := range adj[v] {
				o := cs[k].A
				if o == v {
					o = cs[k].B
				}
				if dist[o] == -1 {
					dist[o] = dist[v] + 1
					q = append(q, o)
				}
			}
		}
		out := make([]model.Contact, len(cs))
		copy(out, cs)
		sort.SliceStable(out, func(i, j int) bool {
			return minInt(dist[out[i].A], dist[out[i].B]) < minInt(dist[out[j].A], dist[out[j].B])
		})
		return out
	}
}

// sweep 用给定顺序做一次 sweep（速度冲量 + 可选位置积分）。
func (s *scene) sweep(order []model.Contact, e, fr float64, integrate bool, dt float64) {
	for _, c := range order {
		resolveVel(s.w, c, e)
	}
	if integrate {
		for i := range s.w.Bodies {
			if s.w.Bodies[i].Static {
				continue
			}
			s.w.Bodies[i].Pos = s.w.Bodies[i].Pos.Add(s.w.Bodies[i].Vel.Scale(dt))
		}
	}
}

// response 返回末端速度序列、首个非零帧 F、首个达到 10% vref 的帧 F10。
func (s *scene) response(orderBuilder func([]model.Contact, int, int) []model.Contact, K, frames int, integrate bool) (vels []float64, F, F10 int) {
	s.refresh()
	order := orderBuilder(s.cs, len(s.w.Bodies), s.src)
	for f := 0; f < frames; f++ {
		if f > 0 && integrate {
			s.refresh()
			order = orderBuilder(s.cs, len(s.w.Bodies), s.src)
		}
		for it := 0; it < K; it++ {
			s.sweep(order, 0, 0.3, integrate, 1.0/60)
		}
		v := math.Abs(s.w.Bodies[s.tip].Vel.X)
		vels = append(vels, v)
		if F == 0 && v > 1e-15 {
			F = f + 1
		}
		if F10 == 0 && v > 0.10*s.vref {
			F10 = f + 1
		}
	}
	return
}

// responseAuto 每帧用 autoFromImpactW 重建顺序（模拟真实引擎每帧重排接触的自由版本）。
func (s *scene) responseAuto(K, frames int, integrate bool) (F int) {
	for f := 0; f < frames; f++ {
		if f > 0 && integrate {
			s.refresh()
		}
		order := autoFromImpactW(s.w)(s.cs, len(s.w.Bodies), s.src)
		for it := 0; it < K; it++ {
			s.sweep(order, 0, 0.3, integrate, 1.0/60)
		}
		if math.Abs(s.w.Bodies[s.tip].Vel.X) > 1e-15 {
			return f + 1
		}
	}
	return 0
}

// makeScrambled 建同样物理布局，但刚体编号按给定的乱序排列（perm[编号]=逻辑位置）。
func makeScrambled(n int, imp bool, perm []int) *scene {
	w := &model.World{}
	for _, logical := range perm {
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: float64(logical) * spacing}, Radius: 1, Mass: 1, InvMass: 1,
		})
	}
	tip, root := 0, 0
	for idx, logical := range perm {
		if logical == 0 {
			tip = idx
		}
		if logical == n-1 {
			root = idx
		}
	}
	if imp {
		w.Bodies = append(w.Bodies, model.Body{
			Pos: model.Vec2{X: float64(n) * spacing}, Radius: 1, Mass: 1, InvMass: 1,
		})
		w.Bodies[len(w.Bodies)-1].Vel = model.Vec2{X: -1}
	} else {
		w.Bodies[root].Vel = model.Vec2{X: -1}
	}
	return &scene{w: w, cs: collect(w), n: n, imp: imp, tip: tip, src: root}
}

func r6(x float64) float64 { return math.Round(x*1e6) / 1e6 }

func roundN(a []float64, m int) []float64 {
	if len(a) < m {
		m = len(a)
	}
	o := make([]float64, m)
	for i := 0; i < m; i++ {
		o[i] = r6(a[i])
	}
	return o
}

// --- 实验 ---

func frontGrowth(n int) {
	fmt.Printf("A. 旧顺序（末端→根端）逐次 sweep 后已被知会的球数（n=%d，纯速度模型，位置冻结）\n", n)
	fmt.Println("   sweep  非零球数  最靠近末端的有速度球  已推进球数")
	s := makeScene(n, false)
	for t := 1; t <= n; t++ {
		s.sweep(indexAsc(s.cs), 0, 0, false, 0)
		cnt, nearest := 0, n
		for i := range s.w.Bodies {
			if math.Abs(s.w.Bodies[i].Vel.X) > 1e-14 {
				cnt++
				if i < nearest {
					nearest = i
				}
			}
		}
		fmt.Printf("   %5d %8d %18d %12d\n", t, cnt, nearest, n-nearest)
	}
}

func latencyTable() {
	fmt.Println("\nB. 末端响应帧（纯速度模型，位置冻结，冲量沿 x，末端判据 = 首个非零速度帧）")
	fmt.Println("   F_old = 末端→根端；F_new = 根端→末端（BFS 跳数序）")
	fmt.Println("   场景          n    K=1 old/new    K=8 old/new")
	for _, imp := range []bool{false, true} {
		name := "纯链"
		if imp {
			name = "含撞球"
		}
		for _, n := range []int{4, 8, 16} {
			var res [4]int
			idx := 0
			for _, K := range []int{1, 8} {
				so := makeScene(n, imp)
				_, res[idx], _ = so.response(func(cs []model.Contact, nb, src int) []model.Contact { return indexAsc(cs) }, K, 40, false)
				idx++
				sn := makeScene(n, imp)
				_, res[idx], _ = sn.response(hopsFromSource, K, 40, false)
				idx++
			}
			fmt.Printf("   %-10s %4d     %d / %d          %d / %d\n", name, n, res[0], res[1], res[2], res[3])
		}
	}
}

func engineLatency() {
	fmt.Println("\nC. 引擎 api.Step 直接验证（只改刚体编号顺序，不改求解器）")
	fmt.Println("   旧编号：末端的球编号 0，接触表中的顺序即末端→根端；新编号：根端为 0")
	fmt.Println("   场景      n   K=1 old/new   K=8 old/new")
	for _, imp := range []bool{false, true} {
		name := "纯链"
		if imp {
			name = "含撞球"
		}
		for _, n := range []int{4, 8, 16} {
			var out [4]int
			i := 0
			for _, K := range []int{1, 8} {
				out[i] = engineRun(n, imp, true, K)  // 旧编号
				i++
				out[i] = engineRun(n, imp, false, K) // 新编号
				i++
			}
			fmt.Printf("   %-8s %4d     %d / %d          %d / %d\n", name, n, out[0], out[1], out[2], out[3])
		}
	}
}

// engineRun 用 api.Step 跑链，只通过刚体编号/坐标改变接触表的自然顺序（不改求解器）。
// 物理布局固定：末端在 x=0，根端在 x=(n-1)*spacing，若有撞球则在 x=n*spacing 向 -x 运动。
// oldIndex=true：末端编号 0 → 接触表升序即末端→根端（旧顺序，慢）。
// oldIndex=false：根端编号 0 → 接触表升序即根端→末端（新顺序，快）。
func engineRun(n int, imp, oldIndex bool, K int) int {
	opt := api.DefaultOptions()
	opt.Iterations = K
	opt.Restitution = 0
	opt.Friction = 0.3
	opt.GravityY = 0
	w, err := api.NewWorld(opt)
	if err != nil {
		panic(err)
	}
	var tip int
	if !imp {
		root := 0
		if oldIndex {
			for k := 0; k < n; k++ { // 编号 0 在末端，根端编号 n-1
				w.AddBody(api.Vec2{X: float64(k) * spacing}, 1, 1)
			}
			tip, root = 0, n-1
		} else {
			for k := 0; k < n; k++ { // 编号 0 在根端，末端编号 n-1
				w.AddBody(api.Vec2{X: float64(n-1-k) * spacing}, 1, 1)
			}
			tip, root = n-1, 0
		}
		w.Bodies[root].Vel = api.Vec2{X: -1}
	} else {
		if oldIndex {
			// 链编号 0..n-1（末端→根端），撞球编号 n
			for k := 0; k < n; k++ {
				w.AddBody(api.Vec2{X: float64(k) * spacing}, 1, 1)
			}
			w.AddBody(api.Vec2{X: float64(n) * spacing}, 1, 1)
			w.Bodies[n].Vel = api.Vec2{X: -1}
			tip = 0
		} else {
			// 撞球编号 0，链编号 1..n（根端→末端）
			w.AddBody(api.Vec2{X: float64(n) * spacing}, 1, 1)
			for k := 0; k < n; k++ {
				w.AddBody(api.Vec2{X: float64(n-1-k) * spacing}, 1, 1)
			}
			w.Bodies[0].Vel = api.Vec2{X: -1}
			tip = n
		}
	}
	for f := 0; f < 40; f++ {
		api.Step(w, opt, 1.0/60)
		if math.Abs(w.Bodies[tip].Vel.X) > 1e-15 {
			return f + 1
		}
	}
	return 0
}

func amplitude() {
	fmt.Println("\nD. 一帧（一次 sweep）后末端速度占收敛值 v* 的比例，以及到 99% v* 所需迭代数")
	fmt.Println("   场景      n   顺序   一帧后 v/v*   迭代到 99%")
	for _, imp := range []bool{false, true} {
		name := "纯链"
		if imp {
			name = "含撞球"
		}
		for _, n := range []int{4, 8, 16} {
			for _, old := range []bool{true, false} {
				oname := "旧"
				builder := func(cs []model.Contact, nb, src int) []model.Contact { return indexAsc(cs) }
				if !old {
					oname = "新"
					builder = hopsFromSource
				}
				s := makeScene(n, imp)
				v1, _, _ := s.response(builder, 1, 1, false)
				ratio := v1[0] / s.vref
				// 迭代到 99%
				s2 := makeScene(n, imp)
				s2.refresh()
				order := builder(s2.cs, len(s2.w.Bodies), s2.src)
				it99 := 0
				for t := 1; t <= 4000; t++ {
					s2.sweep(order, 0, 0, false, 0)
					if math.Abs(s2.w.Bodies[s2.tip].Vel.X) > 0.99*s2.vref {
						it99 = t
						break
					}
				}
				fmt.Printf("   %-8s %4d   %-3s %12.6f %10d\n", name, n, oname, ratio, it99)
			}
		}
	}
}

func errorTable(budget int) {
	fmt.Println("\nE. 固定迭代预算下的末端速度相对误差（纯速度模型，budget =", budget, "iters）")
	fmt.Println("   场景      n   旧顺序误差   新顺序误差   差值(百分点, 正=新顺序更准)")
	sum, cnt := 0.0, 0
	for _, imp := range []bool{false, true} {
		name := "纯链"
		if imp {
			name = "含撞球"
		}
		for _, n := range []int{4, 8, 16} {
			errs := map[bool]float64{}
			for _, old := range []bool{true, false} {
				builder := func(cs []model.Contact, nb, src int) []model.Contact { return indexAsc(cs) }
				if !old {
					builder = hopsFromSource
				}
				s := makeScene(n, imp)
				s.refresh()
				order := builder(s.cs, len(s.w.Bodies), s.src)
				for t := 0; t < budget; t++ {
					s.sweep(order, 0, 0, false, 0)
				}
				v := math.Abs(s.w.Bodies[s.tip].Vel.X)
				errs[old] = math.Abs(v-s.vref) / s.vref
			}
			d := (errs[true] - errs[false]) * 100
			sum += d
			cnt++
			fmt.Printf("   %-8s %4d %11.2f%% %11.2f%% %+18.2f\n", name, n, errs[true]*100, errs[false]*100, d)
		}
	}
	fmt.Printf("   %d 组差值均值 = %+.2f 个百分点\n", cnt, sum/float64(cnt))
}

func autoTable() {
	fmt.Println("\nF. 自动版：不预知根端，按“整帧闭合速度最大”的接触定向做 BFS（autoFromImpactW）")
	fmt.Println("   场景      n    K=1 F    K=8 F")
	for _, imp := range []bool{false, true} {
		name := "纯链"
		if imp {
			name = "含撞球"
		}
		for _, n := range []int{4, 8, 16} {
			fmt.Printf("   %-8s %4d %7d %8d\n", name, n,
				makeScene(n, imp).responseAuto(1, 40, false),
				makeScene(n, imp).responseAuto(8, 40, false))
		}
	}

	fmt.Println("\nG. 乱序编号 + 自动版（证明不依赖编号约定）：perm 把物理位置打乱到任意编号")
	fmt.Println("   场景       n   perm 编号（每项为该编号处的物理位置）   按编号序 F   自动定向 F")
	perms := map[int][]int{
		4:  {0, 3, 1, 2},
		8:  {5, 2, 7, 1, 6, 0, 4, 3},
		16: {9, 3, 14, 6, 1, 11, 4, 15, 8, 0, 12, 5, 10, 2, 13, 7},
	}
	for _, n := range []int{4, 8, 16} {
		perm := perms[n]
		sc := makeScrambled(n, false, perm)
		// 直接按接触表原序（=按编号升序，与物理无关）
		Fraw := 0
		sc.refresh()
		order := indexAsc(sc.cs)
		for f := 0; f < 40 && Fraw == 0; f++ {
			for _, c := range order {
				resolveVel(sc.w, c, 0)
			}
			if math.Abs(sc.w.Bodies[sc.tip].Vel.X) > 1e-15 {
				Fraw = f + 1
			}
		}
		Fauto := makeScrambled(n, false, perm).responseAuto(1, 40, false)
		fmt.Printf("   %-5s n=%2d  perm=%v  Fraw=%2d  Fauto=%2d\n", "纯链", n, perm, Fraw, Fauto)
	}
}

func main() {
	frontGrowth(16)
	latencyTable()
	engineLatency()
	amplitude()
	errorTable(16)
	autoTable()
	finalTable()
}

func finalTable() {
	fmt.Println("\nH. 汇总表（纯速度模型，K=1，位置冻结；lag = F_old - F_new = d-1，d 为源到末端的接触数）")
	fmt.Println("   场景     n   d   F_old  F_new  lag | I=8: 旧误差 新误差 差值 | I=16: 旧误差 新误差 差值")
	groups := 0
	sumDiff := 0.0
	for _, imp := range []bool{false, true} {
		name := "纯链"
		if imp {
			name = "含撞球"
		}
		for _, n := range []int{4, 8, 16, 32} {
			d := n - 1
			if imp {
				d = n
			}
			fo, fn := 0, 0
			for _, old := range []bool{true, false} {
				b := func(cs []model.Contact, nb, src int) []model.Contact { return indexAsc(cs) }
				if !old {
					b = hopsFromSource
				}
				sc := makeScene(n, imp)
				_, F, _ := sc.response(b, 1, 40, false)
				if old {
					fo = F
				} else {
					fn = F
				}
			}
			errs := [2]float64{}
			errs8 := [2]float64{}
			for _, old := range []bool{true, false} {
				b := func(cs []model.Contact, nb, src int) []model.Contact { return indexAsc(cs) }
				if !old {
					b = hopsFromSource
				}
				for _, budget := range []int{8, 16} {
					sc := makeScene(n, imp)
					sc.refresh()
					order := b(sc.cs, len(sc.w.Bodies), sc.src)
					for t := 0; t < budget; t++ {
						sc.sweep(order, 0, 0, false, 0)
					}
					v := math.Abs(sc.w.Bodies[sc.tip].Vel.X)
					e := math.Abs(v-sc.vref) / sc.vref * 100
					if budget == 8 {
						if old { errs8[0] = e } else { errs8[1] = e }
					} else {
						if old { errs[0] = e } else { errs[1] = e }
					}
				}
			}
			sumDiff += errs8[0] - errs8[1]
			groups++
			fmt.Printf("   %-7s %3d %3d %6d %6d %4d %10.2f%% %10.2f%% %8.2f %10.2f%% %10.2f%% %8.2f\n",
				name, n, d, fo, fn, fo-fn, errs8[0], errs8[1], errs8[0]-errs8[1], errs[0], errs[1], errs[0]-errs[1])
		}
	}
	fmt.Printf("   %d 组按 I=8 的误差差值均值 = %.2f 个百分点\n", groups, sumDiff/float64(groups))

	fmt.Println("\nI. 时间平移定理验证：旧顺序末端速度序列 == 新顺序序列整体后移 lag 帧（K=1）")
	for _, imp := range []bool{false, true} {
		for _, n := range []int{4, 8, 16, 32} {
			d := n - 1
			if imp {
				d = n
			}
			lag := d - 1
			oldV := seqTipVel(n, imp, true, 40)
			newV := seqTipVel(n, imp, false, 40)
			maxd := 0.0
			for f := lag; f < 40; f++ {
				if math.Abs(oldV[f]-newV[f-lag]) > maxd {
					maxd = math.Abs(oldV[f] - newV[f-lag])
				}
			}
			fmt.Printf("   imp=%-5v n=%2d lag=%2d max|old[f]-new[f-lag]|=%.3g\n", imp, n, lag, maxd)
		}
	}
}

func seqTipVel(n int, imp, oldOrder bool, frames int) []float64 {
	s := makeScene(n, imp)
	b := func(cs []model.Contact, nb, src int) []model.Contact { return indexAsc(cs) }
	if !oldOrder {
		b = hopsFromSource
	}
	s.refresh()
	order := b(s.cs, len(s.w.Bodies), s.src)
	out := make([]float64, 0, frames)
	for f := 0; f < frames; f++ {
		for _, c := range order {
			resolveVel(s.w, c, 0)
		}
		out = append(out, math.Abs(s.w.Bodies[s.tip].Vel.X))
	}
	return out
}
