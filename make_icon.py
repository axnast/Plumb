"""Generate the Plumb CAD connector icon: 512x512 PNG.

A simple, honest mark: a wireframe cube on a dark ground, drawn with PIL so the
result is deterministic and dependency-free at build time.
"""

from PIL import Image, ImageDraw

S = 512
BG = (14, 17, 22)
EDGE = (232, 238, 246)
ACCENT = (86, 182, 255)

img = Image.new("RGB", (S, S), BG)
d = ImageDraw.Draw(img)

# Isometric cube vertices.
cx, cy = S / 2, S / 2
r = 150
import math

def v(angle_deg, radius):
    a = math.radians(angle_deg)
    return (cx + radius * math.cos(a), cy + radius * math.sin(a))

# Top face (rhombus) and body, classic iso projection.
top = [(cx, cy - r), (cx + r * 0.866, cy - r * 0.5), (cx, cy), (cx - r * 0.866, cy - r * 0.5)]
left = [(cx - r * 0.866, cy - r * 0.5), (cx, cy), (cx, cy + r), (cx - r * 0.866, cy + r * 0.5)]
right = [(cx + r * 0.866, cy - r * 0.5), (cx, cy), (cx, cy + r), (cx + r * 0.866, cy + r * 0.5)]

# Subtle fills so the solid reads at small sizes.
d.polygon(top, fill=(30, 38, 50))
d.polygon(left, fill=(20, 26, 35))
d.polygon(right, fill=(24, 31, 41))

w = 9
for face in (top, left, right):
    d.line(face + [face[0]], fill=EDGE, width=w, joint="curve")

# Accent: the vertical centre edge.
d.line([(cx, cy), (cx, cy + r)], fill=ACCENT, width=w)

img.save(r"D:\audit-runner\plumb\icon-512.png", "PNG", optimize=True)
print("wrote icon-512.png", img.size)
