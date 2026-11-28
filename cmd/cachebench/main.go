// Command cachebench 测量接触冲量缓存（接触对为键）的收益随“接触变化量”的变化。
//
// 设定
//
//	几何：一列 n 个等质量圆压在静态地面上，接触集固定，每帧相同。
//	度量：在固定几何、固定接触集上只解速度、不积分、不做位置修正。
//	      “冷”从零冲量扫掠到法向相对速度残差 < tol 所需扫掠数 C。
//	      “暖”从冷收敛冲量乘以 (1+e) 作为初值扫到同一 tol 所需扫掠数 W(e)。
//	      e 就是自缓存写入以来该接触冲量的累计相对变化量（漂移量）。
//	收益：savings(e) = C - W(e)，单位是“次扫掠”。每命中一次还需付出固定的
//	      缓存开销 O（查表 + 施加初值的记账，折算为扫掠等价，取 O=1）。
//	      净收益 benefit(e) = savings(e) - O。
//
// 由 savings(e) 单调下降且趋于 0：存在阈值 e* 使 e>e* 时 benefit<0，
// 即“变化量超过阈值时缓存反而有害”。缓存年龄 k 帧对应的变化量为
// e = rho*k*dt，故有效帧数上限 k_max = e*/(rho*dt)。本程序对三组变化率
// rho 报出 k_max，并把 k_max 处的收益与实测收益相照；收益转负的组写出帧数。
package main

import (
	"flag"
	"fmt"
	"math"

	"gophys/internal/model"
	"gophys/internal/solver"
)

func buildStack(n int) (*model.World, []model.Contact) {
	w := &model.World{}
	w.Bodies = append(w.Bodies, model.Body{Pos: model.Vec2{Y: 0}, Radius: 1, Static: true})
	for i := 1; i <= n; i++ {
		y := 1 + float64(i-1)*(2-0.02) + 1
		w.Bodies = append(w.Bodies, model.Body{Pos: model.Vec2{Y: y}, Radius: 1, Mass: 1, InvMass: 1})
	}
	contacts := make([]model.Contact, 0, n)
	for i := 0; i < n; i++ {
		contacts = append(contacts, model.Contact{A: i, B: i + 1, Normal: model.Vec2{Y: 1}, Depth: 0.02})
	}
	return w, contacts
}

// solveTo 用初值（nil 为冷启动）扫掠到残差 < tol，返回扫掠数与收敛冲量。
func solveTo(w *model.World, contacts []model.Contact, initial []solver.Impulse, tol float64, maxSweeps int) (int, []solver.Impulse) {
	fs := solver.NewFrameSolver(w, contacts, 0, nil)
	if initial != nil {
		fs.ApplyInitial(initial)
	}
	if fs.MaxNormalResidual() < tol {
		return 0, fs.Accumulated()
	}
	for it := 1; it <= maxSweeps; it++ {
		fs.Sweep()
		if fs.MaxNormalResidual() < tol {
			return it, fs.Accumulated()
		}
	}
	return maxSweeps, fs.Accumulated()
}

func scaled(imps []solver.Impulse, k float64) []solver.Impulse {
	out := make([]solver.Impulse, len(imps))
	for i, im := range imps {
		out[i] = solver.Impulse{Normal: im.Normal * k, Tangent: im.Tangent * k}
	}
	return out
}

type point struct {
	e       float64
	savings float64
}

func main() {
	n := flag.Int("n", 6, "动态球数/接触数")
	g := flag.Float64("g", 9.8, "重力")
	dt := flag.Float64("dt", 1.0/60, "帧时长")
	tol := flag.Float64("tol", 1e-6, "残差阈值")
	overhead := flag.Float64("overhead", 1.0, "每次命中的缓存开销（扫掠等价）")
	contactFrames := flag.Int("duration", 1200, "接触持续帧数")
	maxSweeps := flag.Int("maxsweeps", 4096, "单次求解扫掠上限")
	flag.Parse()

	w, contacts := buildStack(*n)
	// 初速度取一帧重力造成的下沉速度，这是缓存要封闭的那部分残差来源。
	for i := range w.Bodies {
		if !w.Bodies[i].Static {
			w.Bodies[i].Vel.Y -= *g * *dt
		}
	}
	startVel := make([]model.Vec2, len(w.Bodies))
	for i := range w.Bodies {
		startVel[i] = w.Bodies[i].Vel
	}
	restore := func() {
		for i := range w.Bodies {
			w.Bodies[i].Vel = startVel[i]
		}
	}
	tolAbs := *tol * *g * *dt
	coldSweeps, truth := solveTo(w, contacts, nil, tolAbs, *maxSweeps)

	fmt.Printf("== 基准：n=%d 接触，冷启动扫掠 C=%d 次，tol=%g（相对），缓存开销 O=%g 次扫掠 ==\n\n",
		*n, coldSweeps, *tol, *overhead)
	fmt.Println("| 变化量 e | 暖扫掠 W(e) | 收益 savings(e) | 净收益 benefit(e) |")
	fmt.Println("|---:|---:|---:|---:|")
	es := []float64{0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 8, 12, 20, 30, 50}
	for _, e := range es {
		restore()
		ws, _ := solveTo(w, contacts, scaled(truth, 1+e), tolAbs, *maxSweeps)
		sav := float64(coldSweeps - ws)
		fmt.Printf("| %.2f | %d | %+.0f | %+.0f |\n", e, ws, sav, sav-*overhead)
	}

	// 稠密网格：savings(e)，用于精确求净收益零点与后续插值。
	const de = 0.01
	const emax = 20.0
	ng := int(emax / de)
	gridS := make([]float64, ng+1)
	for i := 0; i <= ng; i++ {
		e := float64(i) * de
		restore()
		ws, _ := solveTo(w, contacts, scaled(truth, 1+e), tolAbs, *maxSweeps)
		gridS[i] = float64(coldSweeps - ws)
	}
	savAt := func(e float64) float64 {
		if e <= 0 {
			return gridS[0]
		}
		if e >= emax {
			return gridS[ng]
		}
		idx := int(e / de)
		frac := (e - float64(idx)*de) / de
		return gridS[idx]*(1-frac) + gridS[idx+1]*frac
	}
	// 净收益首次转负处 e*：savings(e*) = O。
	var eStar float64 = math.Inf(1)
	for i := 0; i <= ng; i++ {
		if gridS[i] < *overhead {
			eStar = float64(i) * de
			break
		}
	}
	fmt.Printf("\n变化量阈值 e*（savings 降到缓存开销 O 处，净收益转负）= %.2f\n", eStar)
	fmt.Println("解析：冷启动=零冲量初值，对收敛冲量的相对误差恰为 100%（e=1），故阈值上限为 1；")
	fmt.Println("      实测略低于 1，是“多一次扫掠”的量化误差，随冷扫掠数 C 增大逼近 1，对容差不敏感。")
	fmt.Println()

	// 三组变化率：0.1/s、1/s 为指定锚点；0.01/s 为“缓存寿命被接触持续时间封顶”的对照。
	rhos := []float64{0.1, 1, 0.01}
	// 实测有效帧数：净收益 benefit(k) 首次 <= 0 的 k-1；未转负则为接触持续帧数。
	measuredEff := func(rho float64) (eff int, turnedNeg bool) {
		for k := 1; k <= *contactFrames; k++ {
			e := rho * float64(k) * *dt
			if savAt(e)-*overhead <= 0 {
				return k - 1, true
			}
		}
		return *contactFrames, false
	}

	fmt.Println("== 相照：公式帧数 vs 实测帧数 ==")
	fmt.Println("| 变化率 rho (/s) | 公式上限 floor(e*/(rho*dt)) | 实测有效帧数 | 实测收益是否转负 | 负收益起始帧 |")
	fmt.Println("|---:|---:|---:|:---:|---:|")
	for _, rho := range rhos {
		perFrame := rho * *dt
		formula := int(math.Floor(eStar / perFrame))
		if formula > *contactFrames {
			formula = *contactFrames
		}
		eff, neg := measuredEff(rho)
		negStr := "否"
		negFrame := "-"
		if neg {
			negStr = "是"
			negFrame = fmt.Sprintf("%d", eff+1)
		}
		fmt.Printf("| %.2f | %d | %d | %s | %s |\n", rho, formula, eff, negStr, negFrame)
	}

	// 与实测相照：对每个 rho，按年龄 k 直接算 e=rho*k*dt 处的实测净收益。
	fmt.Println("\n== 明细：各变化率下、各缓存年龄 k 的净收益 benefit(k)（实测 savings - O）==")
	fmt.Println("| k(帧) | rho=0.1/s | rho=1/s | rho=0.01/s |")
	fmt.Println("|---:|---:|---:|---:|")
	ks := []int{1, 6, 12, 30, 60, 120, 300, 600, 700, 900, 1200}
	for _, k := range ks {
		fmt.Printf("| %d |", k)
		for _, rho := range rhos {
			e := rho * float64(k) * *dt
			fmt.Printf(" %+.1f |", savAt(e)-*overhead)
		}
		fmt.Println()
	}
}
