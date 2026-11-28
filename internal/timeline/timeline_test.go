package timeline

import (
	"math"
	"testing"
)

const (
	testFPS    = FrameFPS
	testV      = 10.0 // 格/秒
	testFrames = 3600
)

func ideal(f int) float64 { return testV * float64(f) / testFPS }

func stat(pos []float64) Stats { return Summarize(Speeds(pos, testFPS), testV) }

// 三组同时产出：拼接、线性重采样、最近采样。
func runGroup(t *testing.T, g Group) (splice, lin, near []float64) {
	t.Helper()
	samples := g.Generate(testV, float64(testFrames)/testFPS+1)
	var err error
	splice, err = Splice(samples, testFrames)
	if err != nil {
		t.Fatal(err)
	}
	lin, err = Resample(samples, testFPS, testFrames, Linear)
	if err != nil {
		t.Fatal(err)
	}
	near, err = Resample(samples, testFPS, testFrames, Nearest)
	if err != nil {
		t.Fatal(err)
	}
	return splice, lin, near
}

// 拼接模型的核心恒等式：每帧消化一个步长 h_f，屏幕推进速度
// u_f = v·h_f/T，故 std(u) = (v/T)·std(h)。
// 三组步长方差递增，抖动随之递增，且与 (v/T)σ_h 在抽样误差内相符。
func TestSpliceJitterEqualsStepStdOverFrame(t *testing.T) {
	var prev float64
	for i, g := range DefaultGroups {
		splice, _, _ := runGroup(t, g)
		st := stat(splice)
		want := testV / FramePeriod * (g.StepStdMS() / 1000)
		t.Logf("%s σ_h=%.4fms 抖动=%.4f 理论(v/T)σ_h=%.4f 均值=%.4f 峰值=%.4f",
			g.Name, g.StepStdMS(), st.Std, want, st.Mean, st.Peak)
		if math.Abs(st.Mean-testV) > 0.01*testV {
			t.Fatalf("%s: 均值应约为 v，得 %.4f", g.Name, st.Mean)
		}
		if math.Abs(st.Std-want) > 0.03*want {
			t.Fatalf("%s: 抖动 %.4f 偏离 (v/T)σ_h=%.4f 超过 3%%", g.Name, st.Std, want)
		}
		if i > 0 && st.Std <= prev {
			t.Fatalf("%s: 抖动未随步长方差增大", g.Name)
		}
		prev = st.Std
	}
}

// 线性重采样把推进速度方差压到数值零：匀速运动下逐帧位移恒为 v·T。
func TestLinearResamplingZeroVariance(t *testing.T) {
	for _, g := range DefaultGroups {
		_, lin, _ := runGroup(t, g)
		st := stat(lin)
		resid := MaxAbsDev(lin, ideal)
		t.Logf("%s 线性: 抖动=%.3e 峰值=%.3e 位置残差=%.3e 格", g.Name, st.Std, st.Peak, resid)
		if st.Std > 1e-9 || st.Peak > 1e-9 {
			t.Fatalf("%s: 线性重采样后抖动应为零，得 %.3e", g.Name, st.Std)
		}
		if resid > 1e-9 {
			t.Fatalf("%s: 线性重采样位置残差应数值为零，得 %.3e", g.Name, resid)
		}
	}
}

// 最近采样：时间偏移不超过半步（h_max/2），位置残差不超过 v·h_max/2；
// 推进速度仍有抖动（甚至因重复/跳过帧而更大）。
func TestNearestOffsetWithinHalfStep(t *testing.T) {
	for _, g := range DefaultGroups {
		splice, _, near := runGroup(t, g)
		ss, ns := stat(splice), stat(near)
		hMax := g.MaxMS / 1000
		offMax := 0.0
		for f, x := range near {
			if d := math.Abs(float64(f)/testFPS - x/testV); d > offMax {
				offMax = d
			}
		}
		t.Logf("%s 最近: 抖动=%.4f（拼接 %.4f）最大偏移=%.4fms（半步上界 %.4fms）位置残差=%.5f 格",
			g.Name, ns.Std, ss.Std, offMax*1e3, hMax/2*1e3, MaxAbsDev(near, ideal))
		if offMax > hMax/2+1e-9 {
			t.Fatalf("%s: 偏移 %.9fs 超过半步 %.9fs", g.Name, offMax, hMax/2)
		}
		if MaxAbsDev(near, ideal) > testV*hMax/2+1e-9 {
			t.Fatalf("%s: 位置残差超过 v·半步", g.Name)
		}
		if ns.Std < 0.5*ss.Std {
			t.Fatalf("%s: 最近采样的抖动 %.4f 不应远小于拼接 %.4f", g.Name, ns.Std, ss.Std)
		}
	}
}

// 恒等式：拼接模型中 u_f = v·h_f/T，逐帧精确成立。
func TestSpliceSpeedIdentity(t *testing.T) {
	g := DefaultGroups[1]
	samples := g.Generate(testV, float64(testFrames)/testFPS+1)
	pos, err := Splice(samples, testFrames)
	if err != nil {
		t.Fatal(err)
	}
	speeds := Speeds(pos, testFPS)
	worst := 0.0
	for f := 1; f < testFrames; f++ {
		h := samples[f].T - samples[f-1].T
		want := testV * h / FramePeriod
		if d := math.Abs(speeds[f-1] - want); d > worst {
			worst = d
		}
	}
	t.Logf("u_f=v·h_f/T 恒等式最大误差 %.3e 格/秒", worst)
	if worst > 1e-9 {
		t.Fatalf("恒等式误差 %.3e", worst)
	}
}

// 如果每个步长都恰好等于帧周期，拼接本身就没有抖动（δ≡0）。
func TestFixedStepEqualFrameNoJitter(t *testing.T) {
	samples := make([]Sample, 0, testFrames+2)
	for i := 0; i <= testFrames+1; i++ {
		t := float64(i) * FramePeriod
		samples = append(samples, Sample{T: t, X: testV * t})
	}
	pos, err := Splice(samples, testFrames)
	if err != nil {
		t.Fatal(err)
	}
	st := stat(pos)
	t.Logf("固定步长=帧周期: 抖动=%.3e", st.Std)
	if st.Std > 1e-9 {
		t.Fatalf("固定步长应无抖动，得 %.3e", st.Std)
	}
}

// 工程建议：每帧消化的物理时间恰为帧周期时，逐帧一步（h=T）与每帧 n 步
// （h=T/n）都无抖动。后者正是“固定步长取帧周期的整数分之一”的做法。
func TestFixedStepSubmultipleNoJitter(t *testing.T) {
	for _, n := range []int{1, 2, 3, 4} {
		h := FramePeriod / float64(n)
		samples := make([]Sample, 0, testFrames*n+2)
		for i := 0; i <= testFrames*n+1; i++ {
			tt := float64(i) * h
			samples = append(samples, Sample{T: tt, X: testV * tt})
		}
		// 每帧消化 n 步：显示第 f*n 个快照。
		pos := make([]float64, testFrames)
		for f := 0; f < testFrames; f++ {
			pos[f] = samples[f*n].X
		}
		st := stat(pos)
		t.Logf("h=T/%d: 抖动=%.3e", n, st.Std)
		if st.Std > 1e-9 {
			t.Fatalf("h=T/%d 应无抖动，得 %.3e", n, st.Std)
		}
	}
}

// Accumulate 变体：模拟推进到帧时刻再显示，δ 残余仍在 [0, h)。
func TestAccumulateLagWithinStep(t *testing.T) {
	g := DefaultGroups[2]
	samples := g.Generate(testV, float64(testFrames)/testFPS+1)
	pos, err := Accumulate(samples, testFPS, testFrames)
	if err != nil {
		t.Fatal(err)
	}
	lag := Lag(pos, testV, testFPS)
	lo, hi := minSlice(lag), maxSlice(lag)
	t.Logf("Accumulate δ 范围 [%.4f, %.4f] ms（步长上界 %.3f ms）", lo*1e3, hi*1e3, g.MaxMS)
	if lo < -1e-12 || hi > g.MaxMS/1000+1e-12 {
		t.Fatalf("δ 越界 [%g, %g]", lo, hi)
	}
}

func TestIndexAndValue(t *testing.T) {
	s := []Sample{{T: 0, X: 0}, {T: 0.01, X: 1}, {T: 0.02, X: 2}}
	if got := IndexBefore(s, 0.005); got != 0 {
		t.Fatalf("IndexBefore(0.005)=%d", got)
	}
	if got := IndexBefore(s, -1); got != -1 {
		t.Fatalf("IndexBefore(-1)=%d", got)
	}
	if got := IndexNearest(s, 0.0049); got != 0 {
		t.Fatalf("IndexNearest(0.0049)=%d", got)
	}
	if got := IndexNearest(s, 0.0051); got != 1 {
		t.Fatalf("IndexNearest(0.0051)=%d", got)
	}
	if got := IndexNearest(s, 0.005); got != 0 {
		t.Fatalf("等距应取较早，得 %d", got)
	}
	if x, ok := Value(s, 0.005, Linear); !ok || math.Abs(x-0.5) > 1e-12 {
		t.Fatalf("线性插值 Value=%v ok=%v", x, ok)
	}
	if x, ok := Value(s, 0.005, Nearest); !ok || x != 0 {
		t.Fatalf("最近 Value=%v ok=%v", x, ok)
	}
	if _, ok := Value(s, 0.03, Linear); ok {
		t.Fatal("越界应返回 false")
	}
	if _, err := Resample(s, 0, 3, Linear); err == nil {
		t.Fatal("fps=0 应报错")
	}
	if _, err := Resample(s, testFPS, 3, Linear); err != nil {
		// 帧时刻 0、1/120、2/120 中 2/120≈0.0167 > 0.02 不成立，应成功。
		t.Fatalf("短时间线应仍覆盖帧网格，得错误 %v", err)
	}
	if _, err := Resample(s, testFPS, 4, Linear); err == nil {
		t.Fatal("帧时刻 3/120=0.025 超出时间线，应报错")
	}
}

func TestSummarize(t *testing.T) {
	st := Summarize([]float64{9, 10, 11}, 10)
	if st.N != 3 || math.Abs(st.Mean-10) > 1e-12 || math.Abs(st.Std-math.Sqrt(2.0/3)) > 1e-12 || math.Abs(st.Peak-1) > 1e-12 {
		t.Fatalf("Summarize=%+v", st)
	}
	if empty := Summarize(nil, 10); empty.N != 0 {
		t.Fatalf("空样本=%+v", empty)
	}
}

func minSlice(x []float64) float64 {
	m := x[0]
	for _, v := range x {
		if v < m {
			m = v
		}
	}
	return m
}

func maxSlice(x []float64) float64 {
	m := x[0]
	for _, v := range x {
		if v > m {
			m = v
		}
	}
	return m
}
