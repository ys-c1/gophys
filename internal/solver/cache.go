package solver

import "gophys/internal/model"

// Key 是接触缓存的键：按刚体编号升序排列的接触对 (A, B)，A < B。
// 缓存以“接触对”为键，而不是以单个球号为键——同一个球一帧内可能同时
// 与上下两个相邻球接触，用球号做键会把两条接触的冲量混在同一个槽里。
type Key struct {
	A, B int
}

// MakeKey 把任意顺序的体编号规整成 A < B 的接触对键。
func MakeKey(i, j int) Key {
	if i > j {
		i, j = j, i
	}
	return Key{A: i, B: j}
}

type cachedImpulse struct {
	Normal  float64 // 累积法向冲量
	Tangent float64 // 累积切向冲量
	Stamp   int     // 最近一次重新写入的帧号
}

type frameStat struct {
	hits, lookups int
}

// Cache 是接触冲量缓存，键为接触对。
//
// 语义：某接触对在帧 f 解算完后写入冲量，之后最多复用到帧 f+Retention，
// 超过 Retention 帧就不再作为暖启动初值，并在下一次解算后重新写入。
// Retention 就是“缓存能留几帧”。
//
// 命中定义与复用条件严格一致：只有“该接触对存在缓存、且年龄不超过
// Retention”才算一次命中；键存在但已过期不算命中。因此命中率统计的
// 分母是接触对查询数，与键的粒度完全对齐。
type Cache struct {
	Retention int

	// Window 是命中率的滑动统计窗口（帧）：最近 Window 帧的命中数/查询数。
	Window int

	entries map[Key]cachedImpulse
	frame   int

	hitsThis, lookupsThis int
	hist                  []frameStat
}

// NewCache 建一个缓存。retention 为允许复用的最大年龄（帧），window 为
// 命中率的滑动统计窗口（帧）。
func NewCache(retention, window int) *Cache {
	if retention < 0 {
		retention = 0
	}
	if window < 1 {
		window = 1
	}
	return &Cache{
		Retention: retention,
		Window:    window,
		entries:   make(map[Key]cachedImpulse),
		frame:     -1,
	}
}

// NextFrame 进入下一帧：把上一帧的命中/查询数滚入滑动窗口。
func (c *Cache) NextFrame() {
	if c.frame >= 0 {
		c.hist = append(c.hist, frameStat{hits: c.hitsThis, lookups: c.lookupsThis})
		if len(c.hist) > c.Window {
			c.hist = c.hist[len(c.hist)-c.Window:]
		}
	}
	c.frame++
	c.hitsThis, c.lookupsThis = 0, 0
}

func (c *Cache) lookup(k Key) (cachedImpulse, bool) {
	c.lookupsThis++
	e, ok := c.entries[k]
	if !ok {
		return cachedImpulse{}, false
	}
	age := c.frame - e.Stamp
	if age < 1 || age > c.Retention {
		return cachedImpulse{}, false
	}
	c.hitsThis++
	return e, true
}

// commit 在当前帧解算后写回。若该键仍在保留期内则保持旧值不刷新，
// 这正是“一条缓存留 Retention 帧”的实现：有效期内反复命中同一份初值，
// 过期后才换成这次解算的结果。
func (c *Cache) commit(k Key, normal, tangent float64) {
	if e, ok := c.entries[k]; ok {
		if c.frame-e.Stamp <= c.Retention {
			return
		}
	}
	c.entries[k] = cachedImpulse{Normal: normal, Tangent: tangent, Stamp: c.frame}
}

// WindowHitRate 返回最近 Window 帧的命中率，以及窗口内的命中数和查询数。
func (c *Cache) WindowHitRate() (rate float64, hits, lookups int) {
	for _, s := range c.hist {
		hits += s.hits
		lookups += s.lookups
	}
	if lookups == 0 {
		return 0, 0, 0
	}
	return float64(hits) / float64(lookups), hits, lookups
}

type accumulated struct {
	Normal, Tangent float64
}

// FrameSolver 在固定几何、固定接触集上做顺序冲量，只解速度、不积分、
// 不做位置修正。它把“暖启动 / 扫掠 / 提交”拆开，便于逐步测量收敛所需的
// 扫掠次数。cache 为 nil 即无缓存基线。
type FrameSolver struct {
	W        *model.World
	Contacts []model.Contact
	Friction float64
	Cache    *Cache

	acc []accumulated
}

// NewFrameSolver 构建一帧求解器。
func NewFrameSolver(w *model.World, contacts []model.Contact, friction float64, cache *Cache) *FrameSolver {
	return &FrameSolver{
		W:        w,
		Contacts: contacts,
		Friction: friction,
		Cache:    cache,
		acc:      make([]accumulated, len(contacts)),
	}
}

// WarmStart 若命中缓存，则把缓存冲量作为累积初值并施加到速度上。
// 返回是否命中。
func (s *FrameSolver) WarmStart() bool {
	if s.Cache == nil {
		return false
	}
	hit := false
	for i := range s.Contacts {
		k := MakeKey(s.Contacts[i].A, s.Contacts[i].B)
		e, ok := s.Cache.lookup(k)
		if !ok {
			continue
		}
		hit = true
		s.acc[i].Normal = e.Normal
		s.acc[i].Tangent = e.Tangent
		applyPair(s.W, s.Contacts[i], s.Contacts[i].Normal, e.Normal)
		applyPair(s.W, s.Contacts[i], tangentOf(s.Contacts[i].Normal), e.Tangent)
	}
	return hit
}

// Sweep 做一遍顺序冲量。
func (s *FrameSolver) Sweep() {
	for i := range s.Contacts {
		resolveAccum(s.W, s.Contacts[i], &s.acc[i], s.Friction)
	}
}

// Commit 把本帧累积冲量写回缓存。
func (s *FrameSolver) Commit() {
	if s.Cache == nil {
		return
	}
	for i := range s.Contacts {
		s.Cache.commit(MakeKey(s.Contacts[i].A, s.Contacts[i].B), s.acc[i].Normal, s.acc[i].Tangent)
	}
}

// Probe 查一次接触对键，供统计与实验使用。命中条件与解算时完全一致。
func (c *Cache) Probe(k Key) (Impulse, bool) {
	e, ok := c.lookup(k)
	if !ok {
		return Impulse{}, false
	}
	return Impulse{Normal: e.Normal, Tangent: e.Tangent}, true
}

// Record 写入一个接触对的累积冲量，保留期语义同解算路径。
func (c *Cache) Record(k Key, imp Impulse) {
	c.commit(k, imp.Normal, imp.Tangent)
}

// Impulse 是一个接触对累积的法向、切向冲量。
type Impulse struct {
	Normal, Tangent float64
}

// Accumulated 返回本帧当前各接触的累积冲量，顺序与 Contacts 一致。
func (s *FrameSolver) Accumulated() []Impulse {
	out := make([]Impulse, len(s.acc))
	for i, a := range s.acc {
		out[i] = Impulse{Normal: a.Normal, Tangent: a.Tangent}
	}
	return out
}

// ApplyInitial 把给定冲量作为累积初值并施加到速度上，用于注入受控漂移。
func (s *FrameSolver) ApplyInitial(imps []Impulse) {
	for i := range s.Contacts {
		if i >= len(imps) {
			break
		}
		s.acc[i].Normal = imps[i].Normal
		s.acc[i].Tangent = imps[i].Tangent
		applyPair(s.W, s.Contacts[i], s.Contacts[i].Normal, imps[i].Normal)
		applyPair(s.W, s.Contacts[i], tangentOf(s.Contacts[i].Normal), imps[i].Tangent)
	}
}

// MaxNormalResidual 返回所有接触法向相对速度的最大值，用于收敛判据。
func (s *FrameSolver) MaxNormalResidual() float64 {
	max := 0.0
	for i := range s.Contacts {
		c := s.Contacts[i]
		a := &s.W.Bodies[c.A]
		b := &s.W.Bodies[c.B]
		vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
		if vn < 0 {
			vn = -vn
		}
		if vn > max {
			max = vn
		}
	}
	return max
}

func tangentOf(n model.Vec2) model.Vec2 { return model.Vec2{X: -n.Y, Y: n.X} }

func applyPair(w *model.World, c model.Contact, dir model.Vec2, mag float64) {
	if mag == 0 {
		return
	}
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	imp := dir.Scale(mag)
	if !a.Static {
		a.Vel = a.Vel.Sub(imp.Scale(a.InvMass))
	}
	if !b.Static {
		b.Vel = b.Vel.Add(imp.Scale(b.InvMass))
	}
}

// resolveAccum 是带累积冲量的顺序冲量一步：法向累积量夹在 [0, +∞)，
// 切向累积量夹在摩擦锥 [-μλn, μλn]。
func resolveAccum(w *model.World, c model.Contact, acc *accumulated, friction float64) {
	a := &w.Bodies[c.A]
	b := &w.Bodies[c.B]
	invSum := a.InvMass + b.InvMass
	if invSum <= 0 {
		return
	}

	vn := b.Vel.Sub(a.Vel).Dot(c.Normal)
	d := -vn / invSum
	oldN := acc.Normal
	newN := oldN + d
	if newN < 0 {
		newN = 0
	}
	applyPair(w, c, c.Normal, newN-oldN)
	acc.Normal = newN

	t := tangentOf(c.Normal)
	vt := b.Vel.Sub(a.Vel).Dot(t)
	d = -vt / invSum
	oldT := acc.Tangent
	newT := oldT + d
	maxF := friction * acc.Normal
	if newT > maxF {
		newT = maxF
	}
	if newT < -maxF {
		newT = -maxF
	}
	applyPair(w, c, t, newT-oldT)
	acc.Tangent = newT
}

// CrossFrameSavings 是每条缓存跨帧省下的扫掠次数上界：冷启动扫掠数
// 减去一次扫掠加一次缓存开销。它是“缓存收益由有效帧数与接触变化量决定”
// 中固定收益项的来源，供文档与基准引用。
func CrossFrameSavings(coldSweeps, overhead int) int {
	return coldSweeps - 1 - overhead
}
