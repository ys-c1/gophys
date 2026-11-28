# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `cmd/tolscan/` 容差扫描实验，画面差-容差分析见 `docs/tolerance-report.md`

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
go run ./cmd/tolscan
```
