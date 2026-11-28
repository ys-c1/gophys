// warmplot 读 artifacts/warmscan.json，把四组变化量与冷启动的残差下降
// 曲线光栅化成 PNG（对数纵轴，单位 格/秒）。字体用 Noto Sans CJK SC，
// 经 golang.org/x/image/font 渲染。
package main

import (
	"encoding/json"
	"image"
	"image/color"
	"image/png"
	"math"
	"os"
	"path/filepath"
	"strconv"
	"strings"

	"golang.org/x/image/font"
	"golang.org/x/image/font/opentype"
	"golang.org/x/image/math/fixed"
)

// dataviz 分类槽 1..5（已过 validate_palette.js，light 模式）。
var seriesColors = []color.RGBA{
	{0x2a, 0x78, 0xd6, 0xff}, // 蓝：冷启动基准
	{0xeb, 0x68, 0x34, 0xff}, // 橙：δ=0.1
	{0x1b, 0xaf, 0x7a, 0xff}, // 青：δ=0.3
	{0xed, 0xa1, 0x00, 0xff}, // 黄：δ=0.9
	{0xe8, 0x7b, 0xa4, 0xff}, // 品红：δ=1.5（越界）
}

const (
	W, H   = 1180, 720
	ml, mr = 104, 330 // 左、右边距（右侧放图例与起点数值）
	mt, mb = 110, 84
)

var (
	cInk      = color.RGBA{0x0b, 0x0b, 0x0b, 0xff}
	cInkSec   = color.RGBA{0x52, 0x51, 0x4e, 0xff}
	cMuted    = color.RGBA{0x89, 0x87, 0x81, 0xff}
	cGrid     = color.RGBA{0xe1, 0xe0, 0xd9, 0xff}
	cSurface  = color.RGBA{0xfc, 0xfc, 0xfb, 0xff}
	cBaseline = color.RGBA{0xc3, 0xc2, 0xb7, 0xff}
)

type groupResult struct {
	Name          string    `json:"name"`
	Delta         float64   `json:"delta"`
	ColdStart     bool      `json:"coldStart"`
	StartResidual float64   `json:"startResidual"`
	Residuals     []float64 `json:"residuals"`
	CrossesBand   bool      `json:"crossesBand"`
}

type scanData struct {
	ResidualUnit string        `json:"residualUnit"`
	ColdStartR0  float64       `json:"coldStartR0"`
	BandRatio    float64       `json:"bandRatio"`
	Groups       []groupResult `json:"groups"`
}

// plotter 持有字体与画布。
type plotter struct {
	img       *image.RGBA
	faceTitle font.Face
	face      font.Face
	faceSmall font.Face
}

func main() {
	raw, err := os.ReadFile(filepath.Join("artifacts", "warmscan.json"))
	must(err)
	var d scanData
	must(json.Unmarshal(raw, &d))

	ttfPath := filepath.Join(os.Getenv("HOME"), ".local", "share", "fonts", "NotoSansCJKsc-Regular.ttf")
	ttf, err := os.ReadFile(ttfPath)
	must(err)
	fnt, err := opentype.Parse(ttf)
	must(err)
	mkFace := func(size float64) font.Face {
		face, err := opentype.NewFace(fnt, &opentype.FaceOptions{
			Size:    size,
			DPI:     96,
			Hinting: font.HintingFull,
		})
		must(err)
		return face
	}
	p := &plotter{
		img:       image.NewRGBA(image.Rect(0, 0, W, H)),
		faceTitle: mkFace(22),
		face:      mkFace(15),
		faceSmall: mkFace(12.5),
	}
	fill(p.img, cSurface)

	plotL, plotR := ml, W-mr
	plotT, plotB := mt, H-mb
	plotW, plotH := plotR-plotL, plotB-plotT

	yMin, yMax := math.Inf(1), 0.0
	nMax := 0
	for _, g := range d.Groups {
		for _, v := range g.Residuals {
			if v > 0 && v < yMin {
				yMin = v
			}
			if v > yMax {
				yMax = v
			}
		}
		if len(g.Residuals)-1 > nMax {
			nMax = len(g.Residuals) - 1
		}
	}
	lyMin := math.Floor(math.Log10(yMin)) - 1
	lyMax := math.Ceil(math.Log10(yMax))
	xMax := float64(nMax)
	xPix := func(x float64) int { return plotL + int(x/xMax*float64(plotW)) }
	yPix := func(v float64) int {
		ly := math.Log10(v)
		return plotB - int((ly-lyMin)/(lyMax-lyMin)*float64(plotH))
	}

	// 网格 + 对数刻度。
	for e := int(lyMin); e <= int(lyMax); e++ {
		val := math.Pow10(e)
		y := yPix(val)
		hline(p.img, plotL, plotR, y, cGrid)
		p.text(plotL-10, y, rightAlign, vCenter, pow10Label(e), cMuted, p.faceSmall)
	}
	for x := 0; x <= nMax; x += 4 {
		xx := xPix(float64(x))
		vline(p.img, xx, plotT, plotB, cGrid)
		p.text(xx, plotB+10, centerAlign, top, itoa(x), cMuted, p.faceSmall)
	}
	hline(p.img, plotL, plotR, plotB, cBaseline)
	vline(p.img, plotL, plotT, plotB, cBaseline)

	// 标题与轴名。
	p.text(plotL, 24, leftAlign, top, "顺序冲量残差下降曲线：热启动初值与接触变化量", cInk, p.faceTitle)
	p.text(plotL, 60, leftAlign, top,
		"四球直叠 · 残差=接触速度违反量最大范数（格/秒）· 纵轴对数 · 同一 r≈0.655，曲线只差纵向缩放", cInkSec, p.faceSmall)
	p.text(plotL+plotW/2, H-30, centerAlign, top, "迭代轮数 n", cInkSec, p.face)
	p.textV(28, plotT+plotH/2, "残差 R(n)，格/秒", cInkSec, p.face)

	// 五条曲线（图上只画线与端点，名称与起点数值集中在右侧图例，避免压字）。
	for gi, g := range d.Groups {
		col := seriesColors[gi%len(seriesColors)]
		var pts [][2]int
		for n, v := range g.Residuals {
			if v <= 0 {
				break
			}
			pts = append(pts, [2]int{xPix(float64(n)), yPix(v)})
		}
		for i := 1; i < len(pts); i++ {
			line(p.img, pts[i-1][0], pts[i-1][1], pts[i][0], pts[i][1], col)
		}
		disc(p.img, pts[len(pts)-1][0], pts[len(pts)-1][1], 4, col)
	}

	// 右侧图例：线段样例 + 名称 + 起点残差，逐行等距，彻底避让曲线末端。
	legX := plotR + 18
	legY := plotT + 6
	rowH := 34
	p.text(legX, legY, leftAlign, top, "曲线（起点残差，格/秒）", cInk, p.face)
	legY += 30
	for gi, g := range d.Groups {
		col := seriesColors[gi%len(seriesColors)]
		hline(p.img, legX, legX+26, legY+8, col)
		disc(p.img, legX+26, legY+8, 3, col)
		tag := g.Name
		if g.CrossesBand {
			tag += "（越界）"
		}
		p.text(legX+36, legY, leftAlign, top, tag, col, p.faceSmall)
		p.text(legX+36, legY+17, leftAlign, top,
			"R0 = "+trimFloat(g.StartResidual), cInkSec, p.faceSmall)
		legY += rowH
	}

	// 界限图注（图例下方，留足宽度不溢出）。
	legY += 10
	p.text(legX, legY, leftAlign, top, "界限 δ = ‖Δλ‖/‖λ*‖ = 1", cInk, p.faceSmall)
	legY += 22
	p.text(legX, legY, leftAlign, top, "δ<1：R0 低于冷启动，热启动有益", cInkSec, p.faceSmall)
	legY += 20
	p.text(legX, legY, leftAlign, top, "δ>1：R0 高于冷启动，热启动有害", cInkSec, p.faceSmall)
	legY += 20
	p.text(legX, legY, leftAlign, top, "δ=1.5 实测 R0=0.98 > 冷启动 0.6533", color.RGBA{0xe8, 0x7b, 0xa4, 0xff}, p.faceSmall)

	out := filepath.Join("artifacts", "warmscan.png")
	f, err := os.Create(out)
	must(err)
	must(png.Encode(f, p.img))
	must(f.Close())
	println("wrote", out)
}

// ---------- 文字渲染 ----------

const (
	leftAlign = iota
	centerAlign
	rightAlign
)
const (
	top = iota
	vCenter
	bottom
)

func (p *plotter) text(x, y, hAlign, vAlign int, s string, c color.Color, face font.Face) {
	d := &font.Drawer{
		Dst:  p.img,
		Src:  image.NewUniform(c),
		Face: face,
	}
	adv := font.MeasureString(face, s)
	switch hAlign {
	case centerAlign:
		d.Dot.X = fixed.I(x) - adv/2
	case rightAlign:
		d.Dot.X = fixed.I(x) - adv
	default:
		d.Dot.X = fixed.I(x)
	}
	// Dot.Y 是基线位置。
	ascent := face.Metrics().Ascent.Ceil()
	descent := face.Metrics().Descent.Ceil()
	switch vAlign {
	case top:
		d.Dot.Y = fixed.I(y + ascent)
	case vCenter:
		d.Dot.Y = fixed.I(y + (ascent-descent)/2)
	default: // bottom
		d.Dot.Y = fixed.I(y - descent)
	}
	d.DrawString(s)
}

// textV 竖排文字（逐字换行），用于纵轴名。
func (p *plotter) textV(x, cy int, s string, c color.Color, face font.Face) {
	runes := []rune(s)
	step := face.Metrics().Height.Ceil()
	y := cy - step*len(runes)/2
	for _, ch := range runes {
		p.text(x, y, centerAlign, top, string(ch), c, face)
		y += step
	}
}

// ---------- 光栅化辅助 ----------

func must(err error) {
	if err != nil {
		panic(err)
	}
}

func fill(img *image.RGBA, c color.RGBA) {
	b := img.Bounds()
	for y := b.Min.Y; y < b.Max.Y; y++ {
		for x := b.Min.X; x < b.Max.X; x++ {
			img.SetRGBA(x, y, c)
		}
	}
}

func hline(img *image.RGBA, x0, x1, y int, c color.RGBA) {
	for x := x0; x <= x1; x++ {
		img.SetRGBA(x, y, c)
	}
}

func vline(img *image.RGBA, x, y0, y1 int, c color.RGBA) {
	for y := y0; y <= y1; y++ {
		img.SetRGBA(x, y, c)
	}
}

// line 画 2px 粗线（Bresenham + 横向补点）。
func line(img *image.RGBA, x0, y0, x1, y1 int, c color.RGBA) {
	dx := abs(x1 - x0)
	dy := -abs(y1 - y0)
	sx := 1
	if x0 > x1 {
		sx = -1
	}
	sy := 1
	if y0 > y1 {
		sy = -1
	}
	err := dx + dy
	for {
		plot2px(img, x0, y0, c)
		if x0 == x1 && y0 == y1 {
			break
		}
		e2 := 2 * err
		if e2 >= dy {
			err += dy
			x0 += sx
		}
		if e2 <= dx {
			err += dx
			y0 += sy
		}
	}
}

func plot2px(img *image.RGBA, x, y int, c color.RGBA) {
	img.SetRGBA(x, y, c)
	if x+1 < W {
		img.SetRGBA(x+1, y, c)
	}
}

func disc(img *image.RGBA, cx, cy, r int, c color.RGBA) {
	for dy := -r; dy <= r; dy++ {
		for dx := -r; dx <= r; dx++ {
			if dx*dx+dy*dy <= r*r {
				img.SetRGBA(cx+dx, cy+dy, c)
			}
		}
	}
}

func abs(x int) int {
	if x < 0 {
		return -x
	}
	return x
}

func itoa(n int) string {
	if n == 0 {
		return "0"
	}
	neg := n < 0
	if neg {
		n = -n
	}
	var b [16]byte
	i := len(b)
	for n > 0 {
		i--
		b[i] = byte('0' + n%10)
		n /= 10
	}
	if neg {
		i--
		b[i] = '-'
	}
	return string(b[i:])
}

func pow10Label(e int) string {
	if e == 0 {
		return "1"
	}
	return "1e" + itoa(e)
}

func trimFloat(v float64) string {
	s := strconv.FormatFloat(v, 'f', 4, 64)
	s = strings.TrimRight(strings.TrimRight(s, "0"), ".")
	return s
}
