// Command contactbench 构造四组球排布并统计接触对数，用于给接触检测定性能上限。
//
// 四组构造：
//
//	eq8  / eq16 / eq32  —— 等径三角格点贪心致密生长
//	mix32              —— 两档混合半径，大圆盘三角格点孔洞内塞小圆盘
//
// 另含 tight4 —— n=4 Descartes 构型，验证 3n-6 上界可达到。
//
// 接触判定与 internal/collide 同口径（O(n^2) 全配对，dist < r_i+r_j），
// 额外给一个 1e-9 容差口径，用来吸收浮点误差、识别"恰好相切"的构造性接触。
package main

import (
	"fmt"
	"math"
	"os"
	"path/filepath"
	"sort"
)

type disk struct {
	x, y, r float64
	kind    string // "L" 大球 / "S" 小球
}

const eps = 1e-9

// ---------- 等径三角格点贪心致密生长 ----------

// axial 是三角格点的轴坐标 (i,j)，直角坐标 x=(i+j/2)*s, y=(sqrt3/2)*j*s。
type axial struct{ i, j int }

func (a axial) xy(s float64) (float64, float64) {
	return float64(a.i)*s + float64(a.j)*s*0.5, float64(a.j) * s * math.Sqrt(3) / 2
}

var nb6 = [6]axial{{1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, -1}, {-1, 1}}

// growLattice 从原点开始，每轮把邻接数最多的格点收入集合，直到拿到 n 个点。
// 并列时按 (i+j, i, j) 字典序，保证构造确定。
func growLattice(n int) []axial {
	in := map[axial]bool{{0, 0}: true}
	set := []axial{{0, 0}}
	for len(set) < n {
		front := map[axial]int{}
		for a := range in {
			for _, d := range nb6 {
				c := axial{a.i + d.i, a.j + d.j}
				if !in[c] {
					front[c]++
				}
			}
		}
		type cand struct {
			a axial
			k int
		}
		var cands []cand
		for a, k := range front {
			cands = append(cands, cand{a, k})
		}
		sort.Slice(cands, func(p, q int) bool {
			if cands[p].k != cands[q].k {
				return cands[p].k > cands[q].k
			}
			// 并列时优先靠近原点的环距，保证长出致密团而非长条；再用字典序兜底确定性。
			ring := func(a axial) int {
				return (int(math.Abs(float64(a.i))) + int(math.Abs(float64(a.j))) +
					int(math.Abs(float64(a.i+a.j)))) / 2
			}
			rp, rq := ring(cands[p].a), ring(cands[q].a)
			if rp != rq {
				return rp < rq
			}
			if cands[p].a.i != cands[q].a.i {
				return cands[p].a.i < cands[q].a.i
			}
			return cands[p].a.j < cands[q].a.j
		})
		pick := cands[0].a
		in[pick] = true
		set = append(set, pick)
	}
	return set
}

func equalDisks(n int) []disk {
	const s = 2.0 // 半径 1，相切时圆心距 2
	out := make([]disk, 0, n)
	for _, a := range growLattice(n) {
		x, y := a.xy(s)
		out = append(out, disk{x, y, 1, "L"})
	}
	return out
}

// ---------- 两档混合半径：大球格点 + 三角孔洞塞小球 ----------

// triangularHoles 返回格点集合中全部"向上/向下"单位三角形孔洞的中心。
func triangularHoles(set []axial) [][2]float64 {
	in := map[axial]bool{}
	for _, a := range set {
		in[a] = true
	}
	centers := map[[2]float64]bool{}
	const s = 2.0
	for _, a := range set {
		// 每个格点参与的两类单位三角：(a, a+(1,0), a+(0,1)) 与 (a, a+(1,0), a+(1,-1))
		t1 := [3]axial{a, {a.i + 1, a.j}, {a.i, a.j + 1}}
		t2 := [3]axial{a, {a.i + 1, a.j}, {a.i + 1, a.j - 1}}
		for _, t := range [2][3]axial{t1, t2} {
			ok := true
			for _, p := range t {
				if !in[p] {
					ok = false
				}
			}
			if !ok {
				continue
			}
			var cx, cy float64
			for _, p := range t {
				x, y := p.xy(s)
				cx += x / 3
				cy += y / 3
			}
			// 用舍入后的 key 去重（同一孔洞会被三个顶点各枚举一次）
			key := [2]float64{math.Round(cx*1e10) / 1e10, math.Round(cy*1e10) / 1e10}
			centers[key] = true
		}
	}
	var out [][2]float64
	for c := range centers {
		out = append(out, c)
	}
	sort.Slice(out, func(i, j int) bool {
		if out[i][1] != out[j][1] {
			return out[i][1] < out[j][1]
		}
		return out[i][0] < out[j][0]
	})
	return out
}

// mixedDisks 取 B 个大球的致密格点，再往孔洞里塞 S 个与三邻球相切的小球。
// 小球半径 r = R(2/sqrt3 - 1) ≈ 0.154700538 R（R=1）。
func mixedDisks(bigN, smallN int) []disk {
	const s = 2.0
	rSmall := 2/math.Sqrt(3) - 1
	lattice := growLattice(bigN)
	out := make([]disk, 0, bigN+smallN)
	for _, a := range lattice {
		x, y := a.xy(s)
		out = append(out, disk{x, y, 1, "L"})
	}
	holes := triangularHoles(lattice)
	if len(holes) < smallN {
		panic(fmt.Sprintf("孔洞不足: 需要 %d，仅有 %d", smallN, len(holes)))
	}
	for k := 0; k < smallN; k++ {
		out = append(out, disk{holes[k][0], holes[k][1], rSmall, "S"})
	}
	return out
}

// ---------- n=4 Descartes 紧构造：三个单位大球两两相切，缝隙内切一个小球 ----------

func tight4() []disk {
	r := 2/math.Sqrt(3) - 1
	// 三个大球球心构成边长 2 的正三角形，小圆圆心在其中心
	p := [3][2]float64{{0, 0}, {2, 0}, {1, math.Sqrt(3)}}
	cx, cy := (p[0][0]+p[1][0]+p[2][0])/3, (p[0][1]+p[1][1]+p[2][1])/3
	return []disk{
		{p[0][0], p[0][1], 1, "L"},
		{p[1][0], p[1][1], 1, "L"},
		{p[2][0], p[2][1], 1, "L"},
		{cx, cy, r, "S"},
	}
}

// ---------- 计数与校验 ----------

type stats struct {
	n           int
	contacts    int // 1e-9 容差口径（构造性相切算接触）
	strict      int // 与 collide.go 完全同口径（dist < sum 才算）
	minGap      float64
	maxOverlap  float64
	combinBound int
	planarBound int
}

func analyze(ds []disk) stats {
	st := stats{n: len(ds), minGap: math.Inf(1), maxOverlap: 0}
	st.combinBound = st.n * (st.n - 1) / 2
	if st.n >= 3 {
		st.planarBound = 3*st.n - 6
	}
	for i := 0; i < len(ds); i++ {
		for j := i + 1; j < len(ds); j++ {
			dx, dy := ds[j].x-ds[i].x, ds[j].y-ds[i].y
			dist := math.Hypot(dx, dy)
			sum := ds[i].r + ds[j].r
			switch {
			case dist < sum-eps:
				// 真穿透（合法构造里应为 0 对），两种口径都计接触，同时记录穿透量。
				st.contacts++
				st.strict++
				st.maxOverlap = math.Max(st.maxOverlap, sum-dist)
			case dist <= sum+eps:
				// 容差带内的构造性相切。
				st.contacts++
				if dist < sum {
					st.strict++
					st.maxOverlap = math.Max(st.maxOverlap, sum-dist)
				}
			default:
				st.minGap = math.Min(st.minGap, dist-sum)
			}
		}
	}
	return st
}

func writeCSV(path string, ds []disk) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	fmt.Fprintln(f, "id,kind,x,y,r")
	for i, d := range ds {
		fmt.Fprintf(f, "%d,%s,%.12f,%.12f,%.12f\n", i, d.kind, d.x, d.y, d.r)
	}
	return nil
}

func main() {
	outDir := filepath.Join("bench", "out")
	if err := os.MkdirAll(outDir, 0o755); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}

	type group struct {
		name string
		desc string
		ds   []disk
	}
	groups := []group{
		{"eq8", "等径 n=8，三角格点贪心致密生长", equalDisks(8)},
		{"eq16", "等径 n=16，三角格点贪心致密生长", equalDisks(16)},
		{"eq32", "等径 n=32，三角格点贪心致密生长", equalDisks(32)},
		{"mix32", "混径 n=32（19 大 + 13 小），大球三角孔洞内切小球", mixedDisks(19, 13)},
		{"tight4", "n=4 Descartes 紧构造（3 大 + 1 小），验证 3n-6 可达", tight4()},
	}

	fmt.Printf("%-7s %3s %8s %8s %8s %8s %8s %10s %10s %s\n",
		"组", "n", "实测C", "C(n,2)", "3n-6", "差距*", "C/(3n-6)", "最小间隙", "最大穿透", "口径差")
	for _, g := range groups {
		st := analyze(g.ds)
		if err := writeCSV(filepath.Join(outDir, g.name+".csv"), g.ds); err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
		gap := st.planarBound - st.contacts
		ratio := float64(st.contacts) / float64(st.planarBound)
		fmt.Printf("%-7s %3d %8d %8d %8d %8d %8.3f %10.2e %10.2e %5d  %s\n",
			g.name, st.n, st.contacts, st.combinBound, st.planarBound, gap,
			ratio, st.minGap, st.maxOverlap, st.contacts-st.strict, g.desc)
	}
	fmt.Println("\n* 差距 = (3n-6) - 实测接触对数；坐标见 bench/out/<组名>.csv")
}
