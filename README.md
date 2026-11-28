# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解（含旋转与切向摩擦）、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向、切向摩擦与角速度
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能，`roll` 子命令复现带旋转的球撞墙

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
go run ./cmd/gophys roll --angle 45 --speed 4 --spin 8
```

`roll` 打印每帧接触点切向相对速度 vt = vx + ωR，直到 |vt| < 0.01 m/s（纯滚），
并输出收敛帧数与末态 vx/ω 比值（纯滚时应为 -R）。

