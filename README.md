# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `cmd/warmscan/` 热启动实验：四组接触变化量的残差下降曲线与有害界限
- `cmd/warmplot/` 读实验数据，光栅化残差曲线图（PNG）
- `docs/warmstart-report.md` 分析报告：残差起点、δ=1 界限与四/十六轮之争

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8
go run ./cmd/warmscan   # 数据落 artifacts/warmscan.json
go run ./cmd/warmplot   # 曲线图落 artifacts/warmscan.png
```
