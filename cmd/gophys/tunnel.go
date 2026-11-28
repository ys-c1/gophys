package main

import (
	"fmt"
	"os"

	"gophys/internal/tunnel"
	"gophys/internal/tunnel/report"
)

// runTunnel 打印穿越复盘的解析表、实测表与偏差。
func runTunnel() int {
	specs := report.Specs()
	results, dev, err := tunnel.MeasureAll(specs)
	if err != nil {
		fmt.Fprintln(os.Stderr, "tunnel failed:", err)
		return 1
	}
	if err := report.Write(os.Stdout, results, dev); err != nil {
		fmt.Fprintln(os.Stderr, "report failed:", err)
		return 1
	}
	return 0
}
