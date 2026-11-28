# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦
- `internal/tunnel/` 薄墙穿越的判定、细分步数下界与实测核对，详见 `docs/tunnel.md`
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能，`tunnel` 子命令打印穿越复盘

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
go run ./cmd/gophys tunnel
```
