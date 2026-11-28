# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦
- `internal/roll/` 滑移-滚动停止距离实验，含逆问题分支反解
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `cmd/rollstop/` 停止距离目标反解系数并回核，报告见 `docs/rolling-resistance-report.md`

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
go run ./cmd/rollstop
```
