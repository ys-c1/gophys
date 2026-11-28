package solver

import (
	"testing"

	"gophys/internal/model"
)

func TestKeyIsPairNotBody(t *testing.T) {
	// 同一个球 0 与球 1、球 2 各有一条接触；两者必须是不同的键。
	k01 := MakeKey(0, 1)
	k02 := MakeKey(0, 2)
	if k01 == k02 {
		t.Fatalf("球号做键会导致 (0,1) 与 (0,2) 冲突: %v", k01)
	}
	if MakeKey(2, 0) != k02 {
		t.Fatalf("键未按 A<B 规整: %v", MakeKey(2, 0))
	}
}

func TestExpiredIsNotHit(t *testing.T) {
	c := NewCache(2, 4)
	c.NextFrame() // frame 0
	c.Record(MakeKey(0, 1), Impulse{Normal: 5})

	steps := []struct {
		age  int
		want bool
	}{
		{1, true},
		{2, true},
		{3, false},
	}
	for _, s := range steps {
		for c.frame < s.age {
			c.NextFrame()
		}
		_, hit := c.Probe(MakeKey(0, 1))
		if hit != s.want {
			t.Fatalf("年龄 %d: 命中=%v，期望 %v", s.age, hit, s.want)
		}
	}
}

func TestHitRateWindow(t *testing.T) {
	c := NewCache(2, 2)
	c.NextFrame()
	c.Record(MakeKey(0, 1), Impulse{Normal: 1})
	c.Record(MakeKey(0, 2), Impulse{Normal: 1})

	c.NextFrame() // frame 1: 两个都命中
	c.Probe(MakeKey(0, 1))
	c.Probe(MakeKey(0, 2))
	c.NextFrame() // frame 2: 一个命中、一个未命中
	c.Probe(MakeKey(0, 1))
	c.Probe(MakeKey(9, 8))
	c.NextFrame() // 滚入 frame 2

	rate, hits, lookups := c.WindowHitRate()
	// 窗口 2 帧 = frame1(2/2) + frame2(1/2) = 3/4。
	if hits != 3 || lookups != 4 {
		t.Fatalf("窗口命中 %d/%d，期望 3/4", hits, lookups)
	}
	if rate < 0.74 || rate > 0.76 {
		t.Fatalf("命中率 %.3f，期望 0.75", rate)
	}
}

func TestCachedStepMatchesColdAtRetentionZero(t *testing.T) {
	// Retention=0 时缓存从不命中，StepCached 的速度结果应与无缓存一致。
	w1, _ := twoBallWorld()
	w2, _ := twoBallWorld()
	for i := 0; i < 30; i++ {
		Step(w1, 1.0/60, 8, 0, 0.3)
		StepCached(w2, 1.0/60, 8, 0.3, NewCache(0, 60))
	}
	for i := range w1.Bodies {
		dx := w1.Bodies[i].Pos.Sub(w2.Bodies[i].Pos)
		if dx.Len() > 1e-9 {
			t.Fatalf("体 %d 位置偏离: %v", i, dx)
		}
	}
}

func twoBallWorld() (*model.World, []model.Contact) {
	w := &model.World{}
	w.Bodies = []model.Body{
		{Pos: model.Vec2{Y: 1.5}, Radius: 1, Mass: 1, InvMass: 1},
		{Pos: model.Vec2{Y: 0}, Radius: 1, Static: true},
	}
	return w, nil
}

func TestZeroInitialEquivalentToHundredPercentError(t *testing.T) {
	// 冷启动（零冲量）与“误差 100% 的初值”是同一件事：savings(e=1) 应约等于 0。
	// 这里只校验缓存侧不变量：Retention=0 时任何查询都不命中。
	c := NewCache(0, 8)
	for f := 0; f < 5; f++ {
		c.NextFrame()
		c.Record(MakeKey(0, 1), Impulse{Normal: 1})
		if _, ok := c.Probe(MakeKey(0, 1)); ok {
			t.Fatalf("Retention=0 不应命中")
		}
	}
}

func TestPairKeySeparatesSharedBody(t *testing.T) {
	// 球 1 同时接触球 0 和球 2。两条接触必须产生两次独立查询，
	// 命中率分母按接触对计，而不是按球计。
	c := NewCache(4, 10)
	c.NextFrame()
	c.Record(MakeKey(0, 1), Impulse{Normal: 3})
	c.Record(MakeKey(1, 2), Impulse{Normal: 7})
	c.NextFrame()
	a, okA := c.Probe(MakeKey(0, 1))
	b, okB := c.Probe(MakeKey(1, 2))
	if !okA || !okB {
		t.Fatal("两条接触都应命中")
	}
	// 冲量没有串槽。
	if a.Normal != 3 || b.Normal != 7 {
		t.Fatalf("冲量串槽: (0,1)=%v (1,2)=%v", a.Normal, b.Normal)
	}
	// 当前帧计数在下一次 NextFrame 时滚入窗口。
	c.NextFrame()
	_, hits, lookups := c.WindowHitRate()
	if hits != 2 || lookups != 2 {
		t.Fatalf("共享球的两条接触应各计一次：%d/%d", hits, lookups)
	}
}
