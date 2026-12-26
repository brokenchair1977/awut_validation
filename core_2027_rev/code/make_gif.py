"""docs/contact.gif: two contacts with the same shares and different relative phase (closed equations, g = 3)."""
import os, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from awut import engine as e
NAVY, BLUE, RED, TIME, SLATE, GRID = '#18324A', '#1F5A8E', '#B83D45', '#B47824', '#647589', '#E3E8ED'
K = 2; W, HT = 720*K, 300*K; T, n = 16., 72
def font(s):
    for p in ('/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-regular.otf', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'):
        if os.path.exists(p): return ImageFont.truetype(p, s*K)
    return ImageFont.load_default()
def run(phi, r0=.9):                                                     # identical shares, relative amplitude phase phi
    x, y = np.sqrt(r0), np.sqrt(1-r0)*np.exp(1j*phi)
    t, s = e.run_closed([x, 0, y.real, y.imag, 0., 1.], 3., 0., 2., T, n=481); return t, s[0]**2+s[1]**2
A, B = run(0.), run(1.2); f12, f14 = font(12), font(15)
X = lambda t: (250+t/T*440)*K; Y = lambda r: (252-r*190)*K
frames = []
for i in range(n+10):
    m = min(i, n)*480//n; im = Image.new('RGB', (W, HT), 'white'); d = ImageDraw.Draw(im)
    for r in (0, .5, 1): d.line([X(0), Y(r), X(T), Y(r)], fill=GRID, width=K); d.text((X(0)-28*K, Y(r)-8*K), f'{r:g}', font=f12, fill=SLATE)
    d.text((X(0), 18*K), 'Pending share of the contact', font=f14, fill=NAVY); d.text((X(T)-80*K, 266*K), 'time, a t', font=f12, fill=SLATE)
    for (t, r), c, cx, lab in ((A, BLUE, 62, 'aligned'), (B, RED, 158, 'with circulation')):
        d.line([(X(a), Y(b)) for a, b in zip(t[:m+1], r[:m+1])], fill=c, width=3*K) if m else None
        d.ellipse([X(t[m])-5*K, Y(r[m])-5*K, X(t[m])+5*K, Y(r[m])+5*K], fill=c)
        d.rectangle([(cx-24)*K, Y(1), (cx+24)*K, Y(0)], outline=c, width=2*K); d.rectangle([(cx-24)*K, Y(r[m]), (cx+24)*K, Y(0)], fill=c)
        d.text((cx*K, 266*K), lab, font=f12, fill=c, anchor='ma')
    frames.append(im.resize((720, 300), Image.LANCZOS))
pal = frames[30].quantize(48, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE); q = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
out = os.path.join(H, '..', 'docs', 'contact.gif'); q[0].save(out, save_all=True, append_images=q[1:], duration=70, loop=0, optimize=True); print(os.path.getsize(out)//1024, 'kB', 'min', A[1].min(), B[1].min())
