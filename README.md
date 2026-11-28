# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 顺序冲量求解，含法向与切向摩擦
- `internal/timeline/` 变步长快照 → 固定帧率显示的重采样与推进速度统计
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `experiments/` 显示节奏实验与报告（`REPORT.md`）

```
make test
make displayexp                        # 三组步长方差 × 拼接/线性/最近
go run ./cmd/gophys sim --steps 200 --gravity -9.8
```
