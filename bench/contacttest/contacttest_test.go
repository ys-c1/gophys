// Package contacttest 是接触上限基准测试。
//
// 坐标由 `go run ./bench/contactbench` 生成到 bench/out/*.csv；
// 测试直接调用 internal/collide.Pair（引擎真实判定路径），
// 对"恰好相切"按 1e-9 容差补计数，并独立校验零穿透。
package contacttest

import (
	"encoding/csv"
	"math"
	"os"
	"path/filepath"
	"strconv"
	"testing"

	"gophys/internal/collide"
	"gophys/internal/model"
)

type row struct {
	kind       string
	x, y, r    float64
}

func loadCSV(t *testing.T, path string) []row {
	t.Helper()
	f, err := os.Open(path)
	if err != nil {
		t.Fatalf("缺少坐标文件 %s，请先运行 `go run ./bench/contactbench`: %v", path, err)
	}
	defer f.Close()
	rec, err := csv.NewReader(f).ReadAll()
	if err != nil {
		t.Fatal(err)
	}
	var out []row
	for i, line := range rec[1:] {
		x, _ := strconv.ParseFloat(line[2], 64)
		y, _ := strconv.ParseFloat(line[3], 64)
		r, _ := strconv.ParseFloat(line[4], 64)
		if r <= 0 {
			t.Fatalf("%s 第 %d 行半径非正", path, i)
		}
		out = append(out, row{line[1], x, y, r})
	}
	return out
}

// countViaEngine 用引擎的 collide.Pair 严格口径计数，同时返回容差口径接触数与最大穿透。
func countViaEngine(t *testing.T, rows []row) (strict, tolerant int, maxOverlap, minGap float64) {
	t.Helper()
	bodies := make([]model.Body, len(rows))
	for i, r := range rows {
		bodies[i] = model.Body{Pos: model.Vec2{X: r.x, Y: r.y}, Radius: r.r, Mass: 1, InvMass: 1}
	}
	minGap = math.Inf(1)
	for i := range bodies {
		for j := i + 1; j < len(bodies); j++ {
			d := bodies[j].Pos.Sub(bodies[i].Pos).Len()
			sum := bodies[i].Radius + bodies[j].Radius
			if _, ok := collide.Pair(&bodies[i], &bodies[j], i, j); ok {
				strict++
				maxOverlap = math.Max(maxOverlap, sum-d)
			}
			switch {
			case d <= sum+1e-9:
				tolerant++
				if d < sum {
					maxOverlap = math.Max(maxOverlap, sum-d)
				}
			default:
				minGap = math.Min(minGap, d-sum)
			}
		}
	}
	return strict, tolerant, maxOverlap, minGap
}

// 期望接触数（容差口径）与 3n-6 平面上界，数值由 bench/contactbench 构造产生。
var wantContacts = map[string]struct{ n, contacts, bound int }{
	"eq8":    {8, 14, 18},
	"eq16":   {16, 34, 42},
	"eq32":   {32, 76, 90},
	"mix32":  {32, 81, 90},
	"tight4": {4, 6, 6},
}

func TestContactBounds(t *testing.T) {
	for name, w := range wantContacts {
		t.Run(name, func(t *testing.T) {
			rows := loadCSV(t, filepath.Join("..", "out", name+".csv"))
			if len(rows) != w.n {
				t.Fatalf("球数 = %d，期望 %d", len(rows), w.n)
			}
			strict, contacts, maxOverlap, minGap := countViaEngine(t, rows)
			if contacts != w.contacts {
				t.Fatalf("容差接触数 = %d，期望 %d", contacts, w.contacts)
			}
			if contacts > w.bound {
				t.Fatalf("接触数 %d 超过平面上界 %d", contacts, w.bound)
			}
			if maxOverlap > 1e-9 {
				t.Fatalf("存在实质穿透 %.3e，构造不合法", maxOverlap)
			}
			if math.IsInf(minGap, 1) {
				minGap = 0 // 全部配对都在容差带内（tight4）
			}
			t.Logf("%s: n=%d 引擎严格口径=%d 容差口径=%d 上界=%d 差距=%d 最大穿透=%.2e 非接触最小间隙=%.4f",
				name, w.n, strict, contacts, w.bound, w.bound-contacts, maxOverlap, minGap)
		})
	}
}
