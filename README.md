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

## 接触对数上界基准

`bench/` 给出 n 个球同时接触对数的上界证明（无约束 $\binom n2$，半径与间距约束下 $3n-6$）、紧性构造（Descartes 构型与圆填充定理）和四组实测对照（n=8/16/32 等径、n=32 两档混径），详见 [`bench/CONTACT_BOUNDS.md`](bench/CONTACT_BOUNDS.md)。

```
go run ./bench/contactbench   # 生成排布坐标 bench/out/*.csv 并打印接触数对照
go test ./bench/contacttest/  # 走引擎 collide.Pair 复核接触计数与零穿透
```
