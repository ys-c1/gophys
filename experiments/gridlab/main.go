// gridlab 是网格宽相技术债的测量程序，不接入生产求解路径。
//
// 被试网格（技术债写法，记为 C+）：
//   - 每个球注册到所有“格心落在自身 AABB 内”的格，并强制注册球心所在格；
//   - 两球仅当共享某个注册格时才被报为候选对。
//
// 几何事实：等半径 r 的两球接触（球心距 s<2r）时，两 AABB 的交叠是边长
// 2r-dx、2r-dy 的方块 Q。Q 内没有格点时这一对漏检；此时必有一条格边横穿 Q，
// 两球分居该边两侧，且两球心到该边距离都小于 r。
//
// 测量量：
//   - 真值接触对：全部 O(n²) 球对中球心距 < 2r 的对；
//   - 漏检对数：真值接触对中网格未报出的对数；
//   - 注册条目 M：所有球注册的 (球,格) 条目总数，作为网格内存指标。
package main

import (
	"encoding/json"
	"flag"
	"fmt"
	"math"
	"math/rand"
	"os"
	"sort"
)

type vec struct {
	X float64 `json:"x"`
	Y float64 `json:"y"`
}

type cell struct{ ix, iy int }

type sweepRow struct {
	N        int     `json:"n"`        // 每轴格数
	H        float64 `json:"h"`        // 格边长（世界单位）
	RadiusC  float64 `json:"rInCells"` // 球半径以格计 r/h
	Entries  int     `json:"entries"`  // 注册条目总数 M（内存指标）
	Found    int     `json:"found"`    // 网格报出的真接触对数
	Contact  int     `json:"contacts"` // 真值接触对数
	Miss     int     `json:"miss"`     // 漏检对数
	MissRate float64 `json:"missRate"` // 漏检率
	EdgeAdj  int     `json:"edgeAdj"`  // 漏检对中“格号差≤1 且贴边”形态的对数
	Gap2     int     `json:"gap2"`     // 漏检对中某轴格号差≥2 的对数
}

type missKind struct {
	edgeAdj bool
	gap2    bool
}

type budgetResult struct {
	B            int     `json:"budget"`
	HminProxy    float64 `json:"hminProxy"`    // 解析下界 2r*sqrt(N/B)
	HminMeasured float64 `json:"hminMeasured"` // 满足 M<=B 的最细格边长
	HmaxMeasured float64 `json:"hmaxMeasured"` // 零漏检的最粗格边长
	Hstar        float64 `json:"hstar"`        // 解析充分上界（最差对透镜边长）
	Empty        bool    `json:"empty"`        // 可行区间是否为空
	ProxyN       int     `json:"proxyN"`       // 按解析下界选定的每轴格数
	ProxyH       float64 `json:"proxyH"`
	ProxyEntries int     `json:"proxyEntries"`
	MissOp       int     `json:"missOp"`       // 解析选点的实测漏检对数
	MissMin      int     `json:"missMin"`      // 可行集内最小可达漏检对数
	RateMin      float64 `json:"rateMin"`      // 最小可达漏检率
	Diff         int     `json:"diff"`         // 实测 - 最小可达
}

type report struct {
	Seed    int64          `json:"seed"`
	NBalls  int            `json:"nBalls"`
	L       float64        `json:"domainL"`
	Radius  float64        `json:"radius"`
	HmaxG   float64        `json:"guaranteedHmax"`
	Pos     []vec          `json:"positions"`
	Rows    []sweepRow     `json:"sweep"`
	Budgets []budgetResult `json:"budgets"`
}

func main() {
	nBalls := flag.Int("balls", 400, "球数")
	L := flag.Float64("L", 100, "方形域边长")
	radius := flag.Float64("r", 1.0, "球半径（世界单位）")
	seed := flag.Int64("seed", 42, "随机种子")
	nMax := flag.Int("nmax", 240, "扫描的最大每轴格数")
	budgets := flag.String("budgets", "", "逗号分隔的三组注册条目预算，留空则自动挑选")
	out := flag.String("out", "", "JSON 结果输出路径")
	flag.Parse()

	pos := make([]vec, *nBalls)
	rng := rand.New(rand.NewSource(*seed))
	for i := range pos {
		pos[i] = vec{rng.Float64() * *L, rng.Float64() * *L}
	}

	contacts := groundTruth(pos, *radius)
	hStar := guaranteedHmax(pos, *radius, contacts)

	rep := report{Seed: *seed, NBalls: *nBalls, L: *L, Radius: *radius, HmaxG: hStar, Pos: pos}
	for n := 1; n <= *nMax; n++ {
		h := *L / float64(n)
		row := measure(pos, *radius, h, contacts)
		row.N = n
		rep.Rows = append(rep.Rows, row)
	}

	bs := parseBudgets(*budgets)
	if bs == nil {
		bs = pickBudgets(rep.Rows)
	}
	for _, B := range bs {
		rep.Budgets = append(rep.Budgets, analyze(rep.Rows, B, *nBalls, *radius, hStar))
	}

	printTable(rep)
	if *out != "" {
		data, err := json.MarshalIndent(rep, "", "  ")
		if err != nil {
			fail(err)
		}
		if err := os.WriteFile(*out, append(data, '\n'), 0o644); err != nil {
			fail(err)
		}
	}
}

func groundTruth(pos []vec, r float64) map[[2]int]struct{} {
	d := 2 * r
	out := make(map[[2]int]struct{})
	for i := 0; i < len(pos); i++ {
		for j := i + 1; j < len(pos); j++ {
			dx := pos[j].X - pos[i].X
			dy := pos[j].Y - pos[i].Y
			if dx*dx+dy*dy < d*d {
				out[[2]int{i, j}] = struct{}{}
			}
		}
	}
	return out
}

// register 返回球 i 在边长 h 的网格中注册的格集合。
// 规则（技术债写法 C）：只注册“格心落在自身 AABB 内”的格，无中心格兜底；
// AABB 内没有格心时该球不进入任何格，这正是漏检来源。
func register(p vec, r, h float64) map[cell]struct{} {
	out := map[cell]struct{}{}
	// 格心 (cx+0.5)h 落在 AABB [p-r,p+r] 内的所有格。
	cx0 := int(math.Ceil((p.X-r)/h - 0.5))
	cx1 := int(math.Floor((p.X+r)/h - 0.5))
	cy0 := int(math.Ceil((p.Y-r)/h - 0.5))
	cy1 := int(math.Floor((p.Y+r)/h - 0.5))
	for cx := cx0; cx <= cx1; cx++ {
		for cy := cy0; cy <= cy1; cy++ {
			out[cell{cx, cy}] = struct{}{}
		}
	}
	return out
}

func measure(pos []vec, r, h float64, contacts map[[2]int]struct{}) sweepRow {
	reg := make([]map[cell]struct{}, len(pos))
	buckets := make(map[cell][]int)
	entries := 0
	for i, p := range pos {
		cells := register(p, r, h)
		reg[i] = cells
		entries += len(cells)
		for c := range cells {
			buckets[c] = append(buckets[c], i)
		}
	}

	found := make(map[[2]int]struct{})
	for i := range pos {
		seen := map[int]struct{}{}
		for c := range reg[i] {
			for _, j := range buckets[c] {
				if j > i {
					seen[j] = struct{}{}
				}
			}
		}
		for j := range seen {
			found[[2]int{i, j}] = struct{}{}
		}
	}

	miss := 0
	edgeAdj, gap2 := 0, 0
	for pair := range contacts {
		if _, ok := found[pair]; !ok {
			miss++
			k := classify(pos[pair[0]], pos[pair[1]], r, h)
			if k.edgeAdj {
				edgeAdj++
			}
			if k.gap2 {
				gap2++
			}
		}
	}
	return sweepRow{
		H:        h,
		RadiusC:  r / h,
		Entries:  entries,
		Found:    len(found),
		Contact:  len(contacts),
		Miss:     miss,
		MissRate: float64(miss) / float64(len(contacts)),
		EdgeAdj:  edgeAdj,
		Gap2:     gap2,
	}
}

// classify 刻画一个漏检对：gap2 表示某轴格号差≥2；edgeAdj 表示格号差每轴≤1
// （相邻/同格）且两球心到共用格边距离均 < 2r。接触对若分居相邻格，两球心
// 到共用格边距离之和等于该轴球心投影差（< 2r），故二者各自 < 2r。
func classify(a, b vec, r, h float64) missKind {
	cax, cay := int(math.Floor(a.X/h)), int(math.Floor(a.Y/h))
	cbx, cby := int(math.Floor(b.X/h)), int(math.Floor(b.Y/h))
	dx, dy := absInt(cbx-cax), absInt(cby-cay)
	if dx >= 2 || dy >= 2 {
		return missKind{gap2: true}
	}
	edgeNear := func(ua, ub, ca, cb float64) bool {
		if int(ca) == int(cb) {
			return true
		}
		line := math.Floor(math.Max(ua, ub)/h) * h
		return math.Abs(ua-line) < 2*r && math.Abs(ub-line) < 2*r
	}
	xOK := edgeNear(a.X, b.X, float64(cax), float64(cbx))
	yOK := edgeNear(a.Y, b.Y, float64(cay), float64(cby))
	return missKind{edgeAdj: xOK && yOK}
}

func absInt(v int) int {
	if v < 0 {
		return -v
	}
	return v
}

// guaranteedHmax 计算解析充分上界：最差接触对的透镜方块最小边长。
// 任一对的透镜边长为 2r-dx、2r-dy；h 严格小于二者即可保证透镜内含格点。
func guaranteedHmax(pos []vec, r float64, contacts map[[2]int]struct{}) float64 {
	best := math.Inf(1)
	for pair := range contacts {
		a, b := pos[pair[0]], pos[pair[1]]
		dx := math.Abs(a.X - b.X)
		dy := math.Abs(a.Y - b.Y)
		s := 2*r - math.Max(dx, dy)
		if s < best {
			best = s
		}
	}
	return best
}

// analyze 计算单组预算下的尺寸区间与实测/最小可达漏检。
func analyze(rows []sweepRow, B, nBalls int, r, hStar float64) budgetResult {
	hProxy := 2 * r * math.Sqrt(float64(nBalls)/float64(B))

	var feasible []sweepRow
	for _, row := range rows {
		if row.Entries <= B {
			feasible = append(feasible, row)
		}
	}
	res := budgetResult{B: B, HminProxy: hProxy, Hstar: hStar}

	// 零漏检经验上界：零漏检出现在细格端，取仍为零漏检的最粗格。
	for _, row := range rows { // rows 按 n 升序即 h 降序
		if row.Miss == 0 {
			res.HmaxMeasured = row.H
			break
		}
	}

	if len(feasible) == 0 {
		res.Empty = true
		res.MissMin, res.RateMin = minMiss(rows)
		res.MissOp = res.MissMin
		return res
	}
	sort.Slice(feasible, func(i, j int) bool { return feasible[i].H < feasible[j].H })
	fine := feasible[0]
	res.HminMeasured = fine.H
	if res.HmaxMeasured == 0 {
		res.Empty = true // 扫描范围内根本没有零漏检点
	} else {
		res.Empty = fine.H > res.HmaxMeasured
	}
	res.MissMin, res.RateMin = minMiss(feasible)

	// 工程选点：按解析下界选最细的可扫描格，再测其真实条目数与漏检。
	idx := sort.Search(len(rows), func(k int) bool { return rows[k].H <= hProxy })
	if idx >= len(rows) {
		idx = len(rows) - 1
	}
	chosen := rows[idx]
	res.ProxyN, res.ProxyH, res.ProxyEntries = chosen.N, chosen.H, chosen.Entries
	res.MissOp = chosen.Miss
	res.Diff = chosen.Miss - res.MissMin
	return res
}

func minMiss(rows []sweepRow) (int, float64) {
	m := math.MaxInt
	rate := 1.0
	for _, row := range rows {
		if row.Miss < m {
			m = row.Miss
			rate = row.MissRate
		}
	}
	return m, rate
}

// pickBudgets 自动挑三档：宽松、临界（条目数约为零漏检门槛）、偏紧（区间为空）。
func pickBudgets(rows []sweepRow) []int {
	var zeroIdx = -1
	for i := range rows {
		if rows[i].Miss == 0 {
			zeroIdx = i
			break // 最粗的零漏检点
		}
	}
	vFine := rows[len(rows)-1].Entries
	if zeroIdx < 0 {
		// 扫描范围内未达到零漏检：以最细点为临界参照。
		return []int{vFine * 2, vFine, vFine * 2 / 3}
	}
	vZero := rows[zeroIdx].Entries
	loose := vZero * 2
	critical := vZero
	tight := (vZero + vFine) / 2
	if tight <= critical {
		tight = critical * 2 / 3
	}
	return []int{loose, critical, tight}
}

func parseBudgets(s string) []int {
	var out []int
	cur := 0
	seen := false
	for _, ch := range s {
		if ch == ',' {
			if seen {
				out = append(out, cur)
			}
			cur, seen = 0, false
			continue
		}
		if ch < '0' || ch > '9' {
			fail(fmt.Errorf("预算只能是非负整数: %q", s))
		}
		cur = cur*10 + int(ch-'0')
		seen = true
	}
	if seen {
		out = append(out, cur)
	}
	return out
}

func printTable(rep report) {
	fmt.Printf("seed=%d balls=%d L=%.0f r=%.2g contacts=%d 解析充分上界 h*=%.4f\n",
		rep.Seed, rep.NBalls, rep.L, rep.Radius, rep.Rows[0].Contact, rep.HmaxG)
	fmt.Println("----- 扫描摘要 -----")
	fmt.Println("   n        h  r/格   条目M  报出  漏检 漏检率 贴边漏 格号差≥2")
	for _, row := range rep.Rows {
		if row.N%10 == 0 || row.N == 1 || row.Miss == 0 {
			fmt.Printf("%4d %8.3f %6.3f %7d %5d %5d %6.2f%% %6d %9d\n",
				row.N, row.H, row.RadiusC, row.Entries, row.Found, row.Miss,
				100*row.MissRate, row.EdgeAdj, row.Gap2)
		}
	}
	fmt.Println("----- 三组预算 -----")
	fmt.Println("  预算B  h下界代理 h下界实测 h上界实测  h*充分  区间空? 选点n 选点h 选点条目 实测漏检 最小可达 最小漏检率 差值")
	for _, b := range rep.Budgets {
		fmt.Printf("%6d %9.3f %9.3f %9.3f %8.4f %7v %6d %7.3f %8d %8d %8d %9.2f%% %5d\n",
			b.B, b.HminProxy, b.HminMeasured, b.HmaxMeasured, b.Hstar, b.Empty,
			b.ProxyN, b.ProxyH, b.ProxyEntries, b.MissOp, b.MissMin, 100*b.RateMin, b.Diff)
	}
}

func fail(err error) {
	fmt.Fprintln(os.Stderr, "gridlab:", err)
	os.Exit(1)
}
