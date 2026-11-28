package main

import (
	"flag"
	"fmt"
	"math"
	"os"

	"gophys/api"
)

func main() {
	if len(os.Args) < 2 {
		usage()
	}
	switch os.Args[1] {
	case "sim":
		runSim(os.Args[2:])
	case "roll":
		runRoll(os.Args[2:])
	default:
		usage()
	}
}

func usage() {
	fmt.Fprintln(os.Stderr, "usage: gophys sim --steps 100 --gravity -9.8")
	fmt.Fprintln(os.Stderr, "       gophys roll --angle 45 --speed 4 --spin 8")
	os.Exit(2)
}

func runSim(args []string) {
	fs := flag.NewFlagSet("sim", flag.ContinueOnError)
	steps := fs.Int("steps", 100, "步数")
	grav := fs.Float64("gravity", 0, "重力")
	dt := fs.Float64("dt", 1.0/60, "时间步")
	if err := fs.Parse(args); err != nil {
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
		fmt.Printf("body=%d pos=(%.6f,%.6f) vel=(%.6f,%.6f) omega=%.6f\n",
			i, b.Pos.X, b.Pos.Y, b.Vel.X, b.Vel.Y, b.AngVel)
	}
}

// runRoll 复现带旋转的球撞墙：球以给定入射角与自旋撞向静态墙（大圆），
// 打印每帧接触点切向相对速度，直到进入纯滚。
func runRoll(args []string) {
	fs := flag.NewFlagSet("roll", flag.ContinueOnError)
	angle := fs.Float64("angle", 45, "入射角（度，相对墙面）")
	speed := fs.Float64("speed", 4, "入射速率 m/s")
	spin := fs.Float64("spin", 8, "初始角速度 rad/s")
	radius := fs.Float64("radius", 1, "球半径 m")
	steps := fs.Int("steps", 200, "步数")
	dt := fs.Float64("dt", 1.0/60, "时间步")
	grav := fs.Float64("gravity", -9.8, "重力")
	fric := fs.Float64("friction", 0.3, "摩擦系数")
	eps := fs.Float64("eps", 0.01, "纯滚判据：切向相对速度阈值 m/s")
	if err := fs.Parse(args); err != nil {
		os.Exit(2)
	}
	opt := api.DefaultOptions()
	opt.GravityY = *grav
	opt.Friction = *fric
	w, err := api.NewWorld(opt)
	if err != nil {
		fmt.Fprintln(os.Stderr, "world failed:", err)
		os.Exit(1)
	}
	// 墙：半径 1e6 的静态圆，顶面在 y=-1，曲率可忽略，近似平面。
	// 球初始与墙穿透 1e-6（小于 slop，不触发位置修正）。
	w.AddBody(api.Vec2{X: 0, Y: -1000001}, 1000000, -1)
	ball := w.AddBody(api.Vec2{X: 0, Y: -1e-6}, *radius, 1)
	rad := *angle * math.Pi / 180
	w.Bodies[ball].Vel = api.Vec2{X: *speed * math.Cos(rad), Y: -*speed * math.Sin(rad)}
	w.Bodies[ball].AngVel = *spin

	firstContact := -1
	converged := -1
	for i := 1; i <= *steps; i++ {
		n, err := api.Step(w, opt, *dt)
		if err != nil {
			fmt.Fprintln(os.Stderr, "step failed:", err)
			os.Exit(1)
		}
		if n == 0 {
			continue
		}
		if firstContact < 0 {
			firstContact = i
		}
		b := w.Bodies[ball]
		vt := b.Vel.X + b.AngVel**radius // 接触点切向相对速度（墙静止）
		frames := i - firstContact + 1
		fmt.Printf("frame=%d contact_frames=%d vt=%.6f vx=%.6f omega=%.6f\n",
			i, frames, vt, b.Vel.X, b.AngVel)
		if math.Abs(vt) < *eps {
			converged = frames
			break
		}
	}
	b := w.Bodies[ball]
	fmt.Printf("first_contact_frame=%d pure_roll_frames=%d\n", firstContact, converged)
	fmt.Printf("final_vx=%.6f final_omega=%.6f R=%.6f vx/omega=%.6f omega/vx=%.6f\n",
		b.Vel.X, b.AngVel, *radius, b.Vel.X/b.AngVel, b.AngVel/b.Vel.X)
}
