# gophys

二维刚体物理，圆与圆的接触、顺序冲量求解、动能统计。

- `api/` 对外入口，`Options` 是参数声明处
- `internal/model/` 刚体与接触定义，各层共用；`World.AccelFn` 支持位置相关力（如弹簧）
- `internal/collide/` 圆与圆的接触检测
- `internal/solver/` 速度 Verlet 积分 + 顺序冲量求解（法向与切向摩擦），位置修正每步一次
- `cmd/gophys/` 命令行，`sim` 子命令打印末态与动能
- `cmd/exp/` 误差预算实验台：扫描子步 `S` 与迭代 `n`，验证离散化 O(h²) 与求解指数收敛
- `docs/step-vs-iterations.md` 培训材料：固定误差预算下该多给步长还是多给迭代

```
make test
go run ./cmd/gophys sim --steps 200 --gravity -9.8

# 误差预算实验：扫描网格 -> CSV，再拟合/作图
go run ./cmd/exp
(cd artifacts/analysis && python3 analyze.py)
```

## 积分与求解结构

- 积分：速度 Verlet（kick-drift-kick），对位置相关力二阶，自由飞行/谐振子位置误差 O(h²)。
- 求解：迭代循环只做速度冲量，约束残差随迭代次数指数下降；位置修正（50% 限位 Baumgarte）
  在迭代外每步只施加一次，避免多接触链在高迭代下过修正发散。
- 静置接触存在积分地板 `g·h/2`：求解残差降到该值后，加迭代无效，只能减小步长。

