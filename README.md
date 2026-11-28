# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
```

## 位置修正能量注入审计

`solver.StepAudited` 与 `Step` 数值逐位一致，额外返回每次位置修正事件
（修正位移、法向冲量）。对静止接触，单次修正的注入功为

```
W = Fn · Δ      // Fn：接触法向力；Δ：沿法向的相对分离修正位移
```

- `go run ./cmd/audit --layers 10 --steps 60 --iters 1`：单场景逐接触记账
- `go run ./cmd/sweep --max 10`：N=1..10 扫描，幂律拟合与 1e-3 J/步上限判定

注意：位置修正位于迭代循环内且复用步首穿透深度，`iters>1` 时同一步被
重复修正，叠球会在数十步内失稳炸开；`iters=1` 时接触保持、动能单调缓涨，
对应联调观察到的工况。
