// 枚举五球四接触在所有求解排列下的单次扫掠结果（等质量、e=1 弹性），
// 建立「求解顺序 -> 逐球速度」的完整映射，并标注哪些排列让中间三球严格为零。
package main

import (
	"fmt"
)

const n = 5

func solve(perm []int, v0, e float64) []float64 {
	// 接触 k 连接球 k 与 k+1，法线 +x。
	v := make([]float64, n)
	v[0] = v0
	for _, k := range perm {
		rv := v[k+1] - v[k]
		if rv > 0 {
			continue
		}
		j := -(1 + e) * rv / 2.0 // 等质量 invSum=2
		v[k] -= j
		v[k+1] += j
	}
	return v
}

func perms(a []int) [][]int {
	var out [][]int
	var rec func(int)
	rec = func(k int) {
		if k == len(a) {
			out = append(out, append([]int(nil), a...))
			return
		}
		for i := k; i < len(a); i++ {
			a[k], a[i] = a[i], a[k]
			rec(k + 1)
			a[k], a[i] = a[i], a[k]
		}
	}
	rec(0)
	return out
}

func midSum(v []float64) float64 {
	return v[1] + v[2] + v[3]
}

func main() {
	base := []int{0, 1, 2, 3}
	fmt.Println("e=1 弹性，v0=2，全部 24 种求解排列（接触编号 0..3 对应球对 01/12/23/34）：")
	fmt.Printf("%-14s | %-34s | %-10s | %s\n", "求解排列", "v0 v1 v2 v3 v4", "中间三球和", "中间严格为零?")
	good := 0
	for _, p := range perms(base) {
		v := solve(p, 2, 1)
		strict := true
		for i := 1; i <= 3; i++ {
			if v[i] != 0 {
				strict = false
			}
		}
		if strict {
			good++
		}
		tag := ""
		if strict {
			tag = "是 ✓"
		}
		fmt.Printf("%-14v | %+6.2f %+6.2f %+6.2f %+6.2f %+6.2f | %+10.2f | %s\n",
			p, v[0], v[1], v[2], v[3], v[4], midSum(v), tag)
	}
	fmt.Printf("\n让中间三球严格为零的排列数：%d / 24\n\n", good)

	fmt.Println("e=0 完全非弹性，v0=2，同样 24 种排列：")
	fmt.Printf("%-14s | %-34s | %s\n", "求解排列", "v0 v1 v2 v3 v4", "中间三球速度和(虚假速度)")
	for _, p := range perms(base) {
		v := solve(p, 2, 0)
		fmt.Printf("%-14v | %+6.3f %+6.3f %+6.3f %+6.3f %+6.3f | %.3f\n",
			p, v[0], v[1], v[2], v[3], v[4], midSum(v))
	}

	fmt.Println("\n三种初速度下，编号顺序 [0 1 2 3] 的解析公式核对（e=0，等质量）：")
	for _, v0 := range []float64{1, 2, 3} {
		v := solve([]int{0, 1, 2, 3}, v0, 0)
		// 解析：v_k = v0/2^(k+1) (k<4)，v4 = v0/16
		ana := []float64{v0 / 2, v0 / 4, v0 / 8, v0 / 16, v0 / 16}
		fmt.Printf("v0=%.0f 数值=%v 解析=%v\n", v0,
			fmt.Sprintf("%.4f %.4f %.4f %.4f %.4f", v[0], v[1], v[2], v[3], v[4]),
			fmt.Sprintf("%.4f %.4f %.4f %.4f %.4f", ana[0], ana[1], ana[2], ana[3], ana[4]))
	}
}
