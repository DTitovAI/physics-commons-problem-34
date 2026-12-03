"""Plot the eight matched classes on a common normalized scale (ReportLab)."""
import cmath
from itertools import combinations
import json
from math import cos, pi, sin
from pathlib import Path

from reportlab.graphics import renderSVG
from reportlab.graphics.shapes import Circle, Drawing, Line, Rect, String
from reportlab.lib.colors import HexColor

here = Path(__file__).resolve().parent
boxes = json.loads((here.parent/"submission"/"ccs.json").read_text())["ccs"]
width, height = 760, 356
plot = Drawing(width, height)
ink = HexColor("#172f40")
axis_ink = HexColor("#99a5ae")
dot = HexColor("#006e7a")
plot.add(Rect(0, 0, width, height, fillColor=HexColor("#ffffff"), strokeColor=None))
for panel, number in enumerate((1, 2, 4, 11, 14, 18, 19, 20)):
    points = [complex((a+b)/2,(c+d)/2) for (a,b),(c,d) in boxes[number-1]]
    anchor = points[0]
    angles = []
    for target in points:
        if abs(abs(anchor)-abs(target)) > 1e-6:
            continue
        angle = cmath.phase(anchor*target)/2
        if all(min(abs(z.conjugate()*cmath.exp(2j*angle)-w) for w in points) < 1e-6 for z in points):
            angles.append(angle)
    assert len(angles) >= 2
    first,second = max(combinations(angles,2), key=lambda pair: abs(sin(pair[0]-pair[1])))
    centre_x = 95 + 190*(panel%4)
    centre_y = 262 - 176*(panel//4)
    for angle in (0, second-first):
        dx,dy = 73*cos(angle),73*sin(angle)
        plot.add(Line(centre_x-dx, centre_y-dy, centre_x+dx, centre_y+dy,
                      strokeColor=axis_ink,strokeWidth=0.8,strokeDashArray=[3,3]))
    for z in points:
        w = z*cmath.exp(-1j*first)
        plot.add(Circle(centre_x+29*w.real,centre_y+29*w.imag,3.5,
                        fillColor=dot,strokeColor=ink,strokeWidth=.45))
    plot.add(String(centre_x,centre_y+73,f"#{number}",fontName="Helvetica-Bold",
                    fontSize=12,textAnchor="middle",fillColor=ink))
svg = renderSVG.drawToString(plot)
svg = svg.replace("<title>...</title>", "<title>Eight central configurations with two reflection axes</title>")
svg = svg.replace("<desc>...</desc>", "<desc>Eight points in each panel represent equal masses. Dashed lines show two reflection axes. All panels have the same scale.</desc>")
(here/"eight-classes.svg").write_text(svg, encoding="utf-8")
