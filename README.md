# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦；`cache.go` 是接触对缓存
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `cmd/cachebench/` 缓存收益与有效帧数上限的基准
- `cmd/hitbench/` 接触对缓存命中率的基准

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
go run ./cmd/cachebench -n 6 -duration 1200
go run ./cmd/hitbench -frames 600 -retention 6
```

接触缓存的结论（能留几帧、变化量阈值、命中率口径）见
[`docs/contact-cache.md`](docs/contact-cache.md)。
