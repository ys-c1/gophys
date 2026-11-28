# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦；接触按穿透深度从深到浅结算，等深按编号兜底
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `hack/newton/` 五球牛顿摆的求解顺序实验（排列枚举、三种次序对比、逐帧定位、残差核对）

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
```
