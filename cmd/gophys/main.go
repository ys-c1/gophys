package main

import (
	"flag"
	"fmt"
	"os"

	"gophys/api"
)

func main() {
	if len(os.Args) < 2 {
		fmt.Fprintln(os.Stderr, "usage: gophys sim --steps 100 --gravity -9.8 | gophys tunnel")
		os.Exit(2)
	}
	if os.Args[1] == "tunnel" {
		os.Exit(runTunnel())
	}
	if os.Args[1] != "sim" {
		fmt.Fprintln(os.Stderr, "usage: gophys sim --steps 100 --gravity -9.8 | gophys tunnel")
		os.Exit(2)
	}
	fs := flag.NewFlagSet("sim", flag.ContinueOnError)
	steps := fs.Int("steps", 100, "步数")
	grav := fs.Float64("gravity", 0, "重力")
	dt := fs.Float64("dt", 1.0/60, "时间步")
	if err := fs.Parse(os.Args[2:]); err != nil {
		os.Exit(2)
	}
	opt := api.DefaultOptions()
	opt.GravityY = *grav
	w, err := api.NewWorld(opt)
	if err != nil {
		fmt.Fprintln(os.Stderr, "world failed:", err)
		os.Exit(1)
	}
	w.AddBody(api.Vec2{X: 0, Y: 5}, 1, 1)
	w.AddBody(api.Vec2{X: 0, Y: 0}, 1, -1)
	for i := 0; i < *steps; i++ {
		if _, err := api.Step(w, opt, *dt); err != nil {
			fmt.Fprintln(os.Stderr, "step failed:", err)
			os.Exit(1)
		}
	}
	fmt.Printf("bodies=%d kinetic=%.9f\n", len(w.Bodies), api.Kinetic(w))
	for i, b := range w.Bodies {
		fmt.Printf("body=%d pos=(%.6f,%.6f) vel=(%.6f,%.6f)\n", i, b.Pos.X, b.Pos.Y, b.Vel.X, b.Vel.Y)
	}
}
