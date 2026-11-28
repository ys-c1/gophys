// Command hitbench 在真实步进中统计接触对缓存的命中率。
//
// 场景：4 个球堆叠在静止地面上并静置，接触持续存在。命中率完全取自
// 求解器路径：StepCached 每帧对当前每个接触对做一次查询（键为接触对），
// 命中 = 该接触对在保留期内存在。命中率 = 窗口内命中数 / 查询数，查询数
// 即当前接触对数，与键的粒度对齐（一个球同时接触上下两个球时产生两条
// 查询，各算各的）。
//
// 注意：StepCached 内部会推进缓存帧号，调用方不要再调 NextFrame。
// 另外仓库自带的 Step 在每次迭代内都按同一深度重复做位置修正，迭代越多
// 越会把球推开，静置堆叠只在 Iterations=1 附近成立；本基准固定为 1。
package main

import (
	"flag"
	"fmt"

	"gophys/api"
	"gophys/internal/solver"
)

func main() {
	frames := flag.Int("frames", 600, "总帧数")
	dt := flag.Float64("dt", 1.0/60, "时间步")
	retention := flag.Int("retention", 6, "缓存保留帧数")
	window := flag.Int("window", 60, "命中率统计窗口（帧），默认 1 秒")
	flag.Parse()

	opt := api.DefaultOptions()
	opt.GravityY = -9.8
	opt.Iterations = 1
	cache := solver.NewCache(*retention, *window)

	// 地面 + 4 个球，初始带 0.01 层间穿透，静置后 4 条接触全部保持。
	world, err := api.NewWorld(opt)
	if err != nil {
		panic(err)
	}
	world.AddBody(api.Vec2{Y: 0}, 1, -1)
	for i := 1; i <= 4; i++ {
		world.AddBody(api.Vec2{Y: 2*float64(i) - 0.01*float64(i)}, 1, 1)
	}

	fmt.Println("| 帧 | 接触对数 | 窗口命中率 | 窗口命中/查询 |")
	fmt.Println("|---:|---:|---:|---:|")
	for f := 0; f < *frames; f++ {
		n, err := api.StepCached(world, opt, *dt, cache)
		if err != nil {
			panic(err)
		}
		if f%60 == 0 || f == *frames-1 {
			rate, h, q := cache.WindowHitRate()
			fmt.Printf("| %d | %d | %.3f | %d/%d |\n", f, n, rate, h, q)
		}
	}
	rate, h, q := cache.WindowHitRate()
	fmt.Printf("\n窗口命中率（最近 %d 帧）：%.3f（%d/%d）\n", *window, rate, h, q)
}
